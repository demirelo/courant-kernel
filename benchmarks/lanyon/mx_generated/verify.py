#!/usr/bin/env python3
"""Compare the generated Maxwell operator with the original C and Lean Float."""

import argparse
import ctypes as ct
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SOLVER = ROOT / "solver"
HEADER = SOLVER / "mx_generated.h"
TRACE = HERE.parent / "maxwell_trace"
sys.path.insert(0, str(TRACE))
sys.path.insert(0, str(ROOT / "tools"))

import fixtures
import physics
import run as original
import trace


class Schedule(ct.Structure):
    _fields_ = [("n", ct.c_size_t), ("steps", ct.c_size_t), ("dt", ct.c_double), ("cfl", ct.c_double)]


class Capture(ct.Structure):
    _fields_ = [("schedule", Schedule), ("scale", ct.c_double), ("frames", ct.c_size_t),
                ("euler_calls", ct.c_size_t), ("dispatch_matches", ct.c_int), ("final_matches_plain", ct.c_int)]


def checked_command(command):
    result = subprocess.run(command, cwd=ROOT, text=True, capture_output=True)
    if result.returncode:
        raise ValueError(f"Command exited {result.returncode}: {command}\n{result.stdout}{result.stderr}")
    return result.stdout


def build_c(folder, cc, header=HEADER, wrong_dispatch=False):
    library = folder / "maxwell-capture.so"
    command = [cc, *original.C_FLAGS, "-fPIC", "-shared", "-I", str(SOLVER),
               f'-DCK_MX_GENERATED_HEADER="{header}"']
    if wrong_dispatch:
        command.append("-DCK_MX_WRONG_DISPATCH=1")
    command += [str(HERE / "capture.c"), str(SOLVER / "mx2.c"), "-lm", "-o", str(library)]
    version = original.version(cc)
    trace.require("clang version" in version.lower(), "Use Clang for the checked native compile")
    actions = original.compiler_actions(command)
    checked_command(command)
    binary = ct.CDLL(str(library))
    binary.mx_capture.argtypes = [ct.c_size_t, ct.c_double, ct.c_double, ct.c_int, ct.c_void_p,
                                  ct.c_void_p, ct.c_size_t, ct.POINTER(Capture)]
    binary.mx_capture.restype = ct.c_int
    record = {"version": version, "command": command, "actions": actions,
              "header_sha256": trace.file_digest(header), "library_sha256": trace.file_digest(library)}
    return binary, record


def build_lean(folder, lean, leanc):
    binary = folder / "maxwell-trace"
    source = folder / "MaxwellTrace.c"
    lean_command = [lean, *original.LEAN_FLAGS, "-c", str(source), str(original.LEAN_SOURCE)]
    cc_command = [leanc, *original.FP_FLAGS, str(source), "-o", str(binary)]
    compiler_version = original.version(leanc)
    trace.require("clang version" in compiler_version.lower(), "Use the Clang Lean C backend")
    checked_command(lean_command)
    actions = original.compiler_actions(cc_command)
    checked_command(cc_command)
    return binary, {"lean_version": original.version(lean), "c_version": compiler_version,
                    "toolchain": (ROOT / "lean-toolchain").read_text().strip(), "generation_command": lean_command,
                    "command": cc_command, "actions": actions, "c_source_sha256": trace.file_digest(source),
                    "binary_sha256": trace.file_digest(binary)}


def fingerprint():
    pinned = original.fingerprint()
    sources = (ROOT / "docs/MAXWELL-SYNTHESIS-PRD.md", HERE / "capture.c", Path(__file__).resolve(),
               ROOT / "tools/mx_synthesis.py", ROOT / "tools/mx_emit_c.py", HEADER)
    return {**pinned, **{str(path.relative_to(ROOT)): trace.file_digest(path) for path in sources}}


def capture(binary, initial, generated):
    n = initial.shape[0]
    trace.require(initial.shape == (n, n, len(fixtures.COMPONENTS)) and initial.dtype == np.float64
                  and initial.flags.c_contiguous, "Capture needs contiguous binary64 fields in y,x,component order")
    time, cfl = fixtures.TIME, fixtures.CFL
    steps = math.ceil(2 * n * Fraction(str(time)) / Fraction(str(cfl)))
    fields = np.empty((3 * steps + 1, *initial.shape), dtype=np.float64)
    initial_sha = trace.digest(trace.field_bytes(initial))
    result = Capture()
    status = binary.mx_capture(n, time, cfl, int(generated), initial.ctypes.data, fields.ctypes.data,
                               len(fields), ct.byref(result))
    report = {"n": result.schedule.n, "steps": result.schedule.steps, "observer_frames": steps + 1,
              "dt_bits": f"{trace.bits(result.schedule.dt):016x}", "scale_bits": f"{trace.bits(result.scale):016x}",
              "cfl_bits": f"{trace.bits(result.schedule.cfl):016x}", "time_bits": f"{trace.bits(time):016x}",
              "cfl_limit_bits": f"{trace.bits(cfl):016x}"}
    check = {"status": status, "schedule": report, "dispatch_matches": result.dispatch_matches == 1,
             "euler_calls": result.euler_calls, "captured_frames": result.frames,
             "observed_and_unobserved_native_outputs_match": result.final_matches_plain == 1}
    trace.require(status == 0, f"C capture failed: {check}")
    trace.schedule(report, n, str(time), str(cfl))
    trace.require(result.frames == len(fields) and result.euler_calls == 2 * steps,
                  f"C driver work or stage count differs: {check}")
    trace.require(check["observed_and_unobserved_native_outputs_match"], f"Plain output differs: {check}")
    trace.require(initial_sha == trace.digest(trace.field_bytes(initial)) == trace.digest(trace.field_bytes(fields[0])),
                  "Capture changed the fixture or input buffer")
    return fields, check, result.scale


PHASES = ("euler_first", "euler_second", "ssprk2")


def step_phase(index):
    return ((index - 1) // len(PHASES) + 1, PHASES[(index - 1) % len(PHASES)]) if index else (0, "initial")


def phase_comparison(baseline, generated):
    trace.require(baseline.shape == generated.shape and baseline.ndim == 4 and len(baseline) % 3 == 1,
                  "Invalid phase layout")
    first_mismatch = None
    mismatches = 0
    nonfinite_words = 0
    records = []
    for index, (a, b) in enumerate(zip(baseline, generated, strict=True)):
        step, phase = step_phase(index)
        original_bits, synthesized_bits = a.view(np.uint64), b.view(np.uint64)
        mask = original_bits != synthesized_bits
        count = int(np.count_nonzero(mask))
        nonfinite_words += int(np.count_nonzero(~np.isfinite(a)) + np.count_nonzero(~np.isfinite(b)))
        if count and first_mismatch is None:
            y, x, comp = np.unravel_index(np.argmax(mask), mask.shape)
            first_mismatch = {"step": step, "phase": phase, "y": int(y), "x": int(x),
                              "component": fixtures.COMPONENTS[comp],
                              "original_bits": f"{original_bits[y, x, comp]:016x}",
                              "generated_bits": f"{synthesized_bits[y, x, comp]:016x}"}
        mismatches += count
        records.append({"step": step, "phase": phase, "original_sha256": trace.digest(trace.field_bytes(a)),
                        "generated_sha256": trace.digest(trace.field_bytes(b)), "word_mismatches": count})
    return {"frames_compared": len(records), "words_compared": int(baseline.size), "word_mismatches": mismatches,
            "nonfinite_words": nonfinite_words, "first_mismatch": first_mismatch, "frames": records}


def execute_case(case, folder, native, lean, row):
    baseline, row["original"], base_scale = capture(native, case.initial, False)
    generated, row["generated"], scale = capture(native, case.initial, True)
    trace.require(scale == base_scale and row["original"]["schedule"] == row["generated"]["schedule"],
                  "The original and generated paths used different schedules")
    row["dispatch_matches"] = all(row[path]["dispatch_matches"] for path in ("original", "generated"))
    step = row["generated"]["schedule"]["steps"]
    row["finite_fixture_bound"] = trace.finite_bound(case.initial, step)
    phases = phase_comparison(baseline, generated)
    row["c_comparison"] = phases
    input_path = folder / f"{case.name}.input.bin"
    replay_path = folder / f"{case.name}.lean.bin"
    input_path.write_bytes(trace.field_bytes(case.initial))
    checked_command([str(lean), str(case.initial.shape[0]), str(step), str(trace.bits(scale)), str(input_path),
                     str(replay_path)])
    completed = generated[::3]
    row["initial_sha256"] = trace.file_digest(input_path)
    row["lean_trace_sha256"] = trace.file_digest(replay_path)
    row["lean_comparison"] = trace.compare(completed, trace.load(replay_path, case.initial.shape[0], step), case.initial)
    row["physics"] = physics.check(case, completed, scale)
    trace.require(row["dispatch_matches"], "The live C driver used the wrong Euler dispatch")
    trace.require(not phases["word_mismatches"] and not phases["nonfinite_words"],
                  f"C phase mismatch: {phases['first_mismatch']}")
    row["passed"] = True


def execute_mutation(case, baseline, native, kind):
    fields, captured, _ = capture(native, case.initial, True)
    comparison = phase_comparison(baseline, fields)
    first = comparison["first_mismatch"]
    if kind == "dispatch":
        passed = not captured["dispatch_matches"] and comparison["word_mismatches"] == 0
    else:
        passed = (captured["dispatch_matches"] and first is not None and first["phase"] == "euler_first"
                  and comparison["nonfinite_words"] == 0)
    return {"passed": passed, "case": case.name, "capture": captured, "first_mismatch": first,
            "word_mismatches": comparison["word_mismatches"], "nonfinite_words": comparison["nonfinite_words"]}


SOURCE_MUTATIONS = ("swapped_axis", "sign", "pair", "speed", "volume", "projection", "neighbor", "dispatch")


def mutation_header(folder, kind, graph):
    from mx_emit_c import render
    from mx_synthesis import mutate_graph

    header = folder / "mx_generated.h"
    if kind == "dispatch":
        header.write_bytes(HEADER.read_bytes())
    else:
        changed = render(mutate_graph(graph, "axis" if kind == "swapped_axis" else kind))
        trace.require(changed.encode() != HEADER.read_bytes(), f"{kind} did not alter the generated C")
        header.write_text(changed)
    return header


def mixed_basis_control(graph):
    from mx_synthesis import validate_basis

    axis = graph.axis("x")
    basis = list(axis.basis)
    first, second = [i for i, (speed, row) in enumerate(basis) if speed == 1]
    mixed = tuple(a + b for a, b in zip(basis[first][1], basis[second][1], strict=True))
    basis[first] = (1, mixed)
    # The sum is an eigenvector, and the elementary row addition preserves rank.
    image = tuple(sum(a * b for a, b in zip(mixed, column, strict=True)) for column in zip(*axis.matrix, strict=True))
    trace.require(image == mixed and sum(value != 0 for value in mixed) == 4, "Invalid disjoint mixed basis control")
    row = {"kind": "mixed_basis", "passed": False, "axis": "x", "speed": 1, "mixed_row": mixed,
           "eigenvector_preserved": True}
    try:
        validate_basis(axis.matrix, tuple(basis))
    except ValueError as error:
        row.update(passed="minimum-support" in str(error), error=str(error))
    return row


def execute_mutations(folder, cc, cases, original_c, graph):
    case = next(test for test in cases if test.name == "seeded_dense")
    baseline, check, _ = capture(original_c, case.initial, False)
    trace.require(check["dispatch_matches"], "The mutation reference did not use the original Euler kernel")
    rows = []
    for kind in SOURCE_MUTATIONS:
        scratch = folder / kind
        scratch.mkdir()
        row = {"kind": kind, "passed": False}
        try:
            header = mutation_header(scratch, kind, graph)
            binary, row["build"] = build_c(scratch, cc, header, wrong_dispatch=kind == "dispatch")
            row.update(execute_mutation(case, baseline, binary, kind))
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            row["error"] = str(error)
        rows.append(row)
    rows.append(mixed_basis_control(graph))
    return rows


def run_suite(folder, cc, lean, leanc, report):
    from mx_emit_c import render
    from mx_synthesis import synthesize

    report["sources_sha256"] = fingerprint()
    graph = synthesize()
    report["graph_sha256"] = trace.digest(graph.canonical_bytes())
    trace.require(render(graph).encode() == HEADER.read_bytes(), "Live C header differs from the synthesized graph")
    native, native_build = build_c(folder, cc)
    replay, lean_build = build_lean(folder, lean, leanc)
    report["build"] = {"c": native_build, "lean": lean_build}
    cases = list(fixtures.cases())
    trace.require(len(cases) == 13 and len({case.name for case in cases}) == 13, "Expected 13 distinct fixtures")
    for case in cases:
        row = {"case": case.name, "passed": False}
        try:
            execute_case(case, folder, native, replay, row)
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            row["error"] = str(error)
        report["cases"].append(row)
        outcome = "Passed" if row["passed"] else "Failed"
        print(f"{outcome} {case.name}", flush=True)
    report["mutations"] = execute_mutations(folder, cc, cases, native, graph)
    trace.require(fingerprint() == report["sources_sha256"], "A bound source changed during execution")
    report["passed"] = all(row["passed"] for row in report["cases"] + report["mutations"])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", default=os.environ.get("CC", "clang"))
    parser.add_argument("--lean", default="lean")
    parser.add_argument("--leanc", default="leanc")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args(argv)
    trace.require(not args.output.exists(), f"Archive already exists: {args.output}")
    report = {"schema": 1, "passed": False, "components": fixtures.COMPONENTS, "time": fixtures.TIME,
              "cfl_limit": fixtures.CFL, "dense_seed": fixtures.DENSE_SEED, "cases": [], "mutations": [],
              "host": {"platform": platform.platform(), "machine": platform.machine(),
                       "python": platform.python_version(), "numpy": np.__version__}}
    with TemporaryDirectory(prefix="ck-maxwell-generated-") as scratch:
        folder = Path(scratch).resolve()
        lean_prefix = None
        try:
            lean_prefix = checked_command([args.lean, "--print-prefix"]).strip()
            run_suite(folder, args.cc, args.lean, args.leanc, report)
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            report["error"] = str(error)
        prefixes = [(str(folder), "$BUILD"), (str(ROOT), "$REPO"), (str(Path.home()), "$USER_HOME")]
        if lean_prefix:
            prefixes.insert(0, (lean_prefix, "$LEAN_PREFIX"))
        report["case_count"] = len(report["cases"])
        for path, fields in {"c": ("frames_compared", "words_compared", "word_mismatches", "nonfinite_words"),
                             "lean": ("frames_compared", "words_compared", "zero_sign_differences")}.items():
            for field in fields:
                report[f"{path}_{field}"] = sum(row.get(f"{path}_comparison", {}).get(field, 0)
                                                for row in report["cases"])
        with args.output.open("x") as target:
            json.dump(original.sanitize(report, prefixes), target, indent=2, allow_nan=False)
            target.write("\n")
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
