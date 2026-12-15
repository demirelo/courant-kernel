#!/usr/bin/env python3
"""Replay the generated Burgers C operator with an independent Lean Float program."""

import argparse
import ctypes as ct
from fractions import Fraction
import hashlib
from importlib.util import module_from_spec, spec_from_file_location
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
SOURCE = HERE / "generated.c"
LEAN = ROOT / "Tests/BurgersDeployment.lean"
TRACE = HERE.parent / "burgers_trace"
sys.path.insert(0, str(ROOT / "tools"))
sys.path.insert(0, str(TRACE))

import fixtures
import records

_trace_spec = spec_from_file_location("original_burgers_trace", TRACE / "run.py")
original = module_from_spec(_trace_spec)
_trace_spec.loader.exec_module(original)


class Config(ct.Structure):
    _fields_ = [("cells", ct.c_size_t), ("length", ct.c_double), ("speed_bound", ct.c_double),
                ("final_time", ct.c_double), ("cfl", ct.c_double), ("periodic", ct.c_int)]


class Schedule(ct.Structure):
    _fields_ = [("steps", ct.c_size_t), ("dx", ct.c_double), ("dt", ct.c_double)]


class Report(ct.Structure):
    _fields_ = [("schedule", Schedule), ("scale", ct.c_double), ("full_transfer", ct.c_double),
                ("euler_calls", ct.c_size_t), ("dispatch_matches", ct.c_int),
                ("repeated_matches", ct.c_int), ("plain_matches", ct.c_int)]


QUANTITIES = ("transfer", "cumulative", "first_rate", "second_rate", "first", "second", "field")
MUTATIONS = ("sign", "dissipation", "limiter", "open_face", "seam", "update", "dispatch")


def trace_dtype(n):
    return np.dtype([("step", "<u8"), *((key, "<f8") for key in QUANTITIES[:4]),
                     *((key, "<f8", n) for key in QUANTITIES[4:])])


def checked_command(command):
    completed = subprocess.run(command, cwd=ROOT, capture_output=True, text=True)
    if completed.returncode:
        raise ValueError(f"Command exited {completed.returncode}: {command}\n{completed.stdout}{completed.stderr}")
    return completed.stdout


def fingerprint(baseline):
    local = (ROOT / "docs/BURGERS-SYNTHESIS-PRD.md", LEAN, HERE / "capture.c", Path(__file__).resolve(), SOURCE,
             ROOT / "tools/bg_synthesis.py", ROOT / "tools/bg_emit_c.py")
    return {**original.fingerprint(baseline), **{str(path.relative_to(ROOT)): records.digest(path) for path in local}}


def build_c(folder, cc="clang", source=SOURCE, wrong_dispatch=False):
    binary = folder / "burgers-capture.so"
    command = [cc, *original.C_FLAGS, "-fPIC", "-shared", "-I", "solver"]
    if wrong_dispatch:
        command.append("-DCK_BG_WRONG_DISPATCH=1")
    command += [str(HERE / "capture.c"), "solver/burgers.c", str(source), "-lm", "-o", str(binary)]
    version = original.version(cc)
    records.require("clang version" in version.lower(), "Use Clang to validate native FP actions")
    actions = original.compiler_actions(command)
    checked_command(command)
    native = ct.CDLL(str(binary))
    native.bg_capture.argtypes = [ct.POINTER(Config), ct.c_int, ct.c_void_p, ct.c_void_p, ct.c_size_t,
                                  ct.POINTER(Report)]
    native.bg_capture.restype = ct.c_int
    return native, {"command": command, "actions": actions, "version": version,
                    "generated_source_sha256": records.digest(source), "library_sha256": records.digest(binary)}


def build_lean(folder, lean, leanc):
    binary = folder / "burgers-deployment"
    source = folder / "BurgersDeployment.c"
    generation = [lean, *original.LEAN_FLAGS, "-c", str(source), str(LEAN.relative_to(ROOT))]
    command = [leanc, *original.FP_FLAGS, str(source), "-o", str(binary)]
    version = original.version(leanc)
    records.require("clang version" in version.lower(), "Use the Clang backend to validate Lean FP actions")
    checked_command(generation)
    actions = original.compiler_actions(command)
    checked_command(command)
    return binary, {"generation_command": generation, "command": command, "actions": actions,
                    "lean_version": original.version(lean), "c_version": version,
                    "toolchain": (ROOT / "lean-toolchain").read_text().strip(),
                    "c_source_sha256": records.digest(source), "binary_sha256": records.digest(binary)}


def cases():
    yield from fixtures.cases()
    smallest = np.nextafter(0.0, 1.0)
    for periodic in (True, False):
        label = "periodic" if periodic else "open"
        yield fixtures.Case(f"subnormal_{label}", np.array([0., -0., smallest, -smallest]), "0.125", periodic)
        yield fixtures.Case(f"three_cell_{label}", np.array([-0.875, 0.25, 0.625]), "0.3", periodic)


def checked_plan(case):
    n = case.initial.size
    length, speed, time, cfl = map(float, (case.length, case.speed, case.time, records.CFL))
    steps = max(1, math.ceil(Fraction(case.speed) * Fraction(case.time) * n /
                             (Fraction(case.length) * Fraction(records.CFL))))
    dx, dt = length / n, time / steps
    scale = dt / dx
    exact_cfl = Fraction.from_float(scale) * Fraction.from_float(speed)
    records.require(0 < exact_cfl <= Fraction(1, 3), "Fixture exceeds the exact 1/3 CFL bound")
    evidence = {"cells": n, "steps": steps, "periodic": int(case.periodic), "dx_bits": records.bits(dx),
                "dt_bits": records.bits(dt), "scale_bits": records.bits(scale), "length_bits": records.bits(length),
                "speed_bound_bits": records.bits(speed), "time_bits": records.bits(time), "cfl_bits": records.bits(cfl),
                "exact_cfl": {"numerator": exact_cfl.numerator, "denominator": exact_cfl.denominator,
                              "above_nominal_decimal": exact_cfl > Fraction(records.CFL)}}
    return Config(n, length, speed, time, cfl, int(case.periodic)), evidence


def capture(native, case, generated):
    config, schedule = checked_plan(case)
    initial = np.ascontiguousarray(case.initial, dtype=np.float64)
    initial_bytes = records.field_bytes(initial)
    steps, n = schedule["steps"], schedule["cells"]
    values = np.full((steps + 1, 4 + 3 * n), np.nan)
    info = Report()
    status = native.bg_capture(ct.byref(config), int(generated), initial.ctypes.data, values.ctypes.data,
                               len(values), ct.byref(info))
    evidence = {"status": status, "euler_calls": info.euler_calls, "dispatch_matches": info.dispatch_matches == 1,
                "repeated_steps_match": info.repeated_matches == 1, "plain_matches": info.plain_matches == 1,
                "native_solve_transfer_bits": records.bits(info.full_transfer)}
    records.require(status == 0 and info.euler_calls == 2 * steps, f"Native full trajectory failed: {evidence}")
    records.require(info.schedule.steps == steps and all(records.bits(value) == schedule[f"{key}_bits"]
                    for key, value in (("dx", info.schedule.dx), ("dt", info.schedule.dt), ("scale", info.scale))),
                    "The actual C plan disagrees with the independent plan")
    rows = np.empty(steps + 1, dtype=trace_dtype(n))
    rows["step"] = np.arange(steps + 1)
    for i, key in enumerate(QUANTITIES[:4]):
        rows[key] = values[:, i]
    for i, key in enumerate(QUANTITIES[4:]):
        rows[key] = values[:, 4 + n * i:4 + n * (i + 1)]
    records.require(initial_bytes == records.field_bytes(initial) == records.field_bytes(rows["field"][0]),
                    "Native capture changed the fixture or the caller's input")
    return rows, evidence, schedule


def run_lean(replay, case, schedule, folder):
    initial = folder / f"{case.label}.initial.bin"
    output = folder / f"{case.label}.lean.bin"
    initial.write_bytes(records.field_bytes(case.initial))
    command = [str(replay), *(str(schedule[key]) for key in ("cells", "steps", "periodic")),
               *(str(int(schedule[f"{key}_bits"], 16)) for key in ("dt", "scale", "speed_bound")),
               str(initial), str(output)]
    checked_command(command)
    layout = trace_dtype(schedule["cells"])
    records.require(output.stat().st_size == layout.itemsize * (1 + schedule["steps"]),
                    "Lean wrote an incomplete or trailing frame")
    rows = np.fromfile(output, dtype=layout)
    records.require(np.array_equal(rows["step"], np.arange(len(rows))), "Lean wrote invalid step ordinals")
    return rows


def field_digest(values):
    return hashlib.sha256(records.field_bytes(values)).hexdigest()


def compare_bits(native, lean):
    records.require(native.dtype == lean.dtype and native.shape == lean.shape and
                    np.array_equal(native["step"], lean["step"]), "Trace shape or step ordinals differ")
    compared = {}
    for key in QUANTITIES:
        a, b = native[key], lean[key]
        bits_a, bits_b = a.view("<u8"), b.view("<u8")
        unequal = bits_a != bits_b
        count = int(np.count_nonzero(unequal))
        item = {"words_compared": int(a.size), "word_mismatches": count, "native_sha256": field_digest(a),
                "lean_sha256": field_digest(b),
                "zero_sign_differences": int(np.count_nonzero(unequal & (a == 0.0) & (b == 0.0))),
                "nonfinite_words": int(np.count_nonzero(~np.isfinite(a)) + np.count_nonzero(~np.isfinite(b)))}
        if count:
            index = np.unravel_index(np.argmax(unequal), unequal.shape)
            item["first_mismatch"] = {"step": int(index[0]), "cell": int(index[1]) if len(index) == 2 else None,
                                      "native_bits": f"{bits_a[index]:016x}", "lean_bits": f"{bits_b[index]:016x}"}
        compared[key] = item
    return compared


def execute_case(case, baseline, native, replay, folder, row):
    direct, row["original"], schedule = capture(native, case, False)
    generated, row["generated"], matched = capture(native, case, True)
    row["schedule"] = schedule
    records.require(matched == schedule, "Generated and original schedules differ")
    for path in ("original", "generated"):
        records.require(all(row[path][key] for key in ("dispatch_matches", "repeated_steps_match", "plain_matches")),
                        f"{path} failed dispatch or full field/transfer agreement")
    lean = run_lean(replay, case, schedule, folder)
    row["comparison"] = compare_bits(generated, lean)
    records.require(not any(item["word_mismatches"] or item["nonfinite_words"] for item in row["comparison"].values()),
                    "Generated C and independent Lean fields or transfer bits differ")
    records.require(records.bits(lean["cumulative"][-1]) == row["generated"]["native_solve_transfer_bits"],
                    "Lean cumulative transfer does not match the actual C full solve")
    row["max_original_gaps"] = {key: float(np.max(np.abs(generated[key] - direct[key]))) for key in QUANTITIES}
    records.require(max(row["max_original_gaps"].values()) <= 1e-10, "Generated and original trajectories differ")
    row["physics"] = fixtures.physics(case, generated, {**schedule, **row["generated"]}, baseline)
    row["initial_sha256"] = field_digest(generated["field"][0])
    row["final_sha256"] = field_digest(generated["field"][-1])
    row["passed"] = True


def execute_mutation(case, reference, native, kind, native_reference=None):
    fields, checks, _ = capture(native, case, True)
    first = compare_bits(reference, fields)["first"]
    witness = first.get("first_mismatch")
    if kind == "dispatch":
        passed = (not checks["dispatch_matches"] and checks["plain_matches"] and checks["repeated_steps_match"]
                  and native_reference is not None and native_reference.tobytes() == fields.tobytes())
    else:
        passed = (checks["dispatch_matches"] and witness is not None and witness["step"] == 1
                  and first["nonfinite_words"] == 0)
    return {"passed": passed, "case": case.label, "capture": checks, "first_euler_word_mismatches": first["word_mismatches"],
            "first_euler_mismatch": witness}


def lean_negative_controls(replay, folder):
    scale = float.fromhex("0x1.4203385a29dc9p-1")
    speed = float.fromhex("0x1.0f5c28f5c28f6p-1")
    exact = Fraction.from_float(scale) * Fraction.from_float(speed)
    records.require(scale * speed == 1.0 / 3.0 and exact > Fraction(1, 3), "Invalid exact CFL witness")
    finite = records.field_bytes(np.array([0.0, -0.0, 0.125]))
    controls = (("exact_cfl", scale, finite, "invalid replay grid or schedule"),
                ("trailing_input", 0.2, finite + b"\0", "exactly one binary64 word per cell"),
                ("nonfinite", 0.2, records.field_bytes(np.array([0.0, np.inf, 0.125])), "exceeds finite speed bound"))
    rows = []
    for label, candidate_scale, data, error in controls:
        input_path = folder / f"reject-{label}.input"
        output_path = folder / f"reject-{label}.output"
        input_path.write_bytes(data)
        args = [str(int(records.bits(value), 16)) for value in (0.125, candidate_scale, speed)]
        result = subprocess.run([str(replay), "3", "1", "1", *args, str(input_path), str(output_path)],
                                capture_output=True, text=True, cwd=ROOT)
        rows.append({"kind": label, "passed": result.returncode != 0 and error in result.stderr and not output_path.exists(),
                     "status": result.returncode, "diagnostic": result.stderr.strip()})
    rows[0].update(scale_bits=records.bits(scale), speed_bits=records.bits(speed),
                   rounded_cfl_bits=records.bits(scale * speed), exact_cfl_numerator=exact.numerator,
                   exact_cfl_denominator=exact.denominator)
    return rows


def run_suite(args, folder, report):
    from bg_emit_c import render
    from bg_synthesis import mutate_graph, synthesize

    baseline = json.loads(original.BASELINE.read_text())
    report["sources_sha256"] = fingerprint(baseline)
    graph = synthesize()
    report["graph_sha256"] = hashlib.sha256(graph.canonical_bytes()).hexdigest()
    records.require(render(graph).encode() == SOURCE.read_bytes(), "Live C source differs from the synthesized graph")
    native, c_build = build_c(folder, args.cc)
    replay, lean_build = build_lean(folder, args.lean, args.leanc)
    report["build"] = {"c": c_build, "lean": lean_build}
    all_cases = list(cases())
    expected = {(case.name, n) for case in fixtures.ORIGINAL["CASES"] for n in fixtures.GRID_SIZES}
    coverage = [(case.name, case.initial.size) for case in all_cases if case.expected is not None]
    records.require(len(coverage) == len(expected) == 16 and set(coverage) == expected, "Canonical coverage differs")
    records.require(len({case.label for case in all_cases}) == len(all_cases), "Duplicate fixture labels")
    for case in all_cases:
        row = {"case": case.name, "label": case.label, "canonical": case.expected is not None, "passed": False}
        try:
            execute_case(case, baseline, native, replay, folder, row)
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            row["error"] = str(error)
        report["cases"].append(row)
        print(f"{'Passed' if row['passed'] else 'Failed'} {case.label}", flush=True)
    for kind in MUTATIONS:
        case = next(case for case in all_cases if case.name == ("seeded_open" if kind == "open_face" else "seeded_periodic"))
        row = {"kind": kind, "passed": False}
        try:
            scratch = folder / kind
            scratch.mkdir()
            source = scratch / "generated.c"
            mutated = SOURCE.read_bytes() if kind == "dispatch" else render(mutate_graph(graph, kind)).encode()
            records.require(kind == "dispatch" or mutated != SOURCE.read_bytes(), f"No emitted C change for {kind}")
            source.write_bytes(mutated)
            operator, row["build"] = build_c(scratch, args.cc, source, wrong_dispatch=kind == "dispatch")
            reference, _, _ = capture(native, case, True)
            native_reference = capture(native, case, False)[0] if kind == "dispatch" else None
            row.update(execute_mutation(case, reference, operator, kind, native_reference))
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            row["error"] = str(error)
        report["mutations"].append(row)
    report["lean_rejections"] = lean_negative_controls(replay, folder)
    records.require(fingerprint(baseline) == report["sources_sha256"], "A bound source changed during execution")
    report["passed"] = all(row["passed"] for group in ("cases", "mutations", "lean_rejections") for row in report[group])
    if report["passed"]:
        report["orders_128_to_512"] = fixtures.convergence(report["cases"])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", default=os.environ.get("CC", "clang"))
    parser.add_argument("--lean", default="lean")
    parser.add_argument("--leanc", default="leanc")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    records.require(not args.output.exists(), f"Archive already exists: {args.output}")
    report = {"schema": 1, "passed": False, "cases": [], "mutations": [], "requested_cfl": records.CFL,
              "dense_seed": fixtures.DENSE_SEED, "host": {"platform": platform.platform(), "machine": platform.machine(),
                                                        "python": platform.python_version(), "numpy": np.__version__}}
    with TemporaryDirectory(prefix="ck-burgers-generated-") as scratch:
        folder = Path(scratch).resolve()
        prefixes = [(str(folder), "$BUILD"), (str(ROOT), "$REPO"), (str(Path.home()), "$USER_HOME")]
        try:
            prefix = checked_command([args.lean, "--print-prefix"]).strip()
            if prefix:
                prefixes.insert(0, (prefix, "$LEAN_PREFIX"))
            run_suite(args, folder, report)
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            report.update(passed=False, error=str(error))
        report["case_count"] = len(report["cases"])
        report["canonical_cases"] = sum(row["canonical"] for row in report["cases"])
        report["full_steps_compared"] = sum(row["schedule"]["steps"] for row in report["cases"] if "comparison" in row)
        for metric in ("words_compared", "word_mismatches", "zero_sign_differences", "nonfinite_words"):
            report[metric] = sum(item[metric] for row in report["cases"] for item in row.get("comparison", {}).values())
        with args.output.open("x") as target:
            json.dump(original.sanitize(report, prefixes), target, indent=2, allow_nan=False)
            target.write("\n")
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
