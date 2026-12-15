#!/usr/bin/env python3
"""Check Burgers wave C stages, Lean Float, and pinned baseline agreement."""

import argparse
import ctypes as ct
import hashlib
from importlib.util import module_from_spec, spec_from_file_location
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PREVIOUS = HERE.parent / "bg_generated"
SOURCE = HERE / "generated.c"
LEAN = ROOT / "Tests/BurgersWavesDeployment.lean"
ADAPTER = HERE.parent / "burgers/adapter.c"
PIN_REV = "dd9b081228ea598daa1a097726a84246f94c075d"
PIN_NAME = "inviscid_burgers_1d.c"
PIN_BLOB = "65d41a190456f818357605918dd62dd8d69457a4"
PIN_SHA = "f045ea7f2355527cf8c3f38f5d922c3b120d9a586959ab8d31e6d3f416789f43"
DEFAULT_PIN = ROOT.parents[1] / f"work/public-pde/BurgersEquation/{PIN_REV}/implementations/{PIN_NAME}"
MUTATIONS = ("sign", "neighbor", "volume", "seam", "limiter", "cut", "dispatch")
TOLERANCE = 1e-10

_protocol_spec = spec_from_file_location("shared_face_verification", PREVIOUS / "verify.py")
shared = module_from_spec(_protocol_spec)
_protocol_spec.loader.exec_module(shared)
original = shared.original
records = shared.records


def fingerprint(baseline):
    paths = (ROOT / "docs/BURGERS-WAVE-SYNTHESIS.md", LEAN, HERE / "capture.c", Path(__file__).resolve(),
             SOURCE, ADAPTER, ROOT / "tools/bw_synthesis.py", ROOT / "tools/bw_emit_c.py")
    return {**shared.fingerprint(baseline), **{str(path.relative_to(ROOT)): records.digest(path) for path in paths}}


def check_pin(path, folder):
    data = path.read_bytes()
    sha = hashlib.sha256(data).hexdigest()
    blob = hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
    records.require((sha, blob) == (PIN_SHA, PIN_BLOB), "Pinned public Burgers source digest differs")
    pinned_file = folder / PIN_NAME
    pinned_file.write_bytes(data)
    return {"repository": "lanyonai/BurgersEquation", "revision": PIN_REV, "source": PIN_NAME,
            "sha256": sha, "git_blob": blob}


def build_c(folder, cc="clang", source=SOURCE, *, wrong_dispatch=False, public_pin_dir=None):
    binary = folder / "burgers-waves-capture.so"
    command = [cc, *original.C_FLAGS, "-fPIC", "-shared", "-I", "solver"]
    if wrong_dispatch:
        command.append("-DCK_BG_WRONG_DISPATCH=1")
    if public_pin_dir is not None:
        command += ["-DCK_BW_EULER=burgers_lanyon_euler", "-isystem", str(public_pin_dir)]
    command += [str(HERE / "capture.c"), "solver/burgers.c", str(source), "-lm", "-o", str(binary)]
    version = original.version(cc)
    records.require("clang version" in version.lower(), "Use Clang to validate native FP actions")
    actions = original.compiler_actions(command)
    shared.checked_command(command)
    native = ct.CDLL(str(binary))
    native.bg_capture.argtypes = [ct.POINTER(shared.Config), ct.c_int, ct.c_void_p, ct.c_void_p, ct.c_size_t,
                                  ct.POINTER(shared.Report)]
    native.bg_capture.restype = ct.c_int
    return native, {"command": command, "actions": actions, "version": version,
                    "operator_source_sha256": records.digest(source), "library_sha256": records.digest(binary)}


def build_lean(folder, lean, leanc):
    binary = folder / "burgers-waves-deployment"
    source = folder / "BurgersWavesDeployment.c"
    generation = [lean, *original.LEAN_FLAGS, "-c", str(source), str(LEAN.relative_to(ROOT))]
    command = [leanc, *original.FP_FLAGS, str(source), "-o", str(binary)]
    version = original.version(leanc)
    records.require("clang version" in version.lower(), "Use the Clang backend to validate Lean FP actions")
    shared.checked_command(generation)
    actions = original.compiler_actions(command)
    shared.checked_command(command)
    return binary, {"generation_command": generation, "command": command, "actions": actions,
                    "lean_version": original.version(lean), "c_version": version,
                    "toolchain": (ROOT / "lean-toolchain").read_text().strip(),
                    "c_source_sha256": records.digest(source), "binary_sha256": records.digest(binary)}


def exact_comparison(generated, reference, reference_name):
    result = shared.compare_bits(generated, reference)
    for item in result.values():
        item["generated_sha256"] = item.pop("native_sha256")
        item[f"{reference_name}_sha256"] = item.pop("lean_sha256")
        if "first_mismatch" in item:
            witness = item["first_mismatch"]
            witness["generated_bits"] = witness.pop("native_bits")
            witness[f"{reference_name}_bits"] = witness.pop("lean_bits")
    return result


def checked_capture(binary, case, generated=True):
    fields, report, schedule = shared.capture(binary, case, generated)
    records.require(all(report[key] for key in ("dispatch_matches", "repeated_steps_match", "plain_matches")),
                    f"Live dispatch or repeated steps differ for {case.label}: {report}")
    return fields, report, schedule


def execute_case(case, baseline, libraries, replay, folder, row):
    waves = libraries["waves"]
    fields, row["waves"], schedule = checked_capture(waves, case)
    direct, row["handwritten"], direct_schedule = checked_capture(waves, case, generated=False)
    row["schedule"] = schedule
    records.require(schedule == direct_schedule, "Wave and handwritten plans differ")
    lean = shared.run_lean(replay, case, schedule, folder)
    row["exact"] = {path: exact_comparison(fields, reference, path)
                    for path, reference in (("handwritten", direct), ("lean", lean))}
    records.require(not any(item["word_mismatches"] or item["nonfinite_words"] for comparison in row["exact"].values()
                            for item in comparison.values()), "An exact wave, handwritten or Lean comparison failed")
    row["full_transfer_bits"] = records.bits(lean["cumulative"][-1])
    records.require(row["full_transfer_bits"] == row["waves"]["native_solve_transfer_bits"] ==
                    row["handwritten"]["native_solve_transfer_bits"], "Complete driver transfer bits differ")
    row["other_paths"] = {}
    providers = ("shared", "adapted") if case.expected is not None else ("shared",)
    for path in providers:
        other, row[path], other_schedule = checked_capture(libraries[path], case)
        records.require(other_schedule == schedule, f"{path} used a different time plan")
        records.require(all(np.isfinite(other[key]).all() for key in shared.QUANTITIES), f"Nonfinite {path} trajectory")
        gaps = {key: float(np.max(np.abs(fields[key] - other[key]))) for key in shared.QUANTITIES}
        row["other_paths"][path] = gaps
        records.require(max(gaps.values()) <= TOLERANCE, f"Roundoff limit exceeded against {path}: {gaps}")
    row["physics"] = shared.fixtures.physics(case, fields, {**schedule, **row["waves"]}, baseline)
    row["initial_sha256"] = shared.field_digest(fields["field"][0])
    row["final_sha256"] = shared.field_digest(fields["field"][-1])
    row["passed"] = True


def execute_mutation(case, reference, native, kind):
    fields, check, _ = shared.capture(native, case, True)
    evidence = exact_comparison(reference, fields, "mutated")
    first = evidence["first"].get("first_mismatch")
    if kind == "dispatch":
        passed = (not check["dispatch_matches"] and check["plain_matches"] and check["repeated_steps_match"]
                  and all(not item["word_mismatches"] and not item["nonfinite_words"] for item in evidence.values()))
    else:
        passed = (check["dispatch_matches"] and first is not None and first["step"] == 1
                  and evidence["first"]["nonfinite_words"] == 0)
    return {"passed": passed, "case": case.label, "capture": check, "first_euler_mismatch": first,
            "first_euler_word_mismatches": evidence["first"]["word_mismatches"],
            "trajectory_word_mismatches": (sum(item["word_mismatches"] for item in evidence.values())
                                           if check["repeated_steps_match"] else None)}


def collect_mutations(folder, cc, cases, native, graph):
    from bw_emit_c import render
    from bw_synthesis import mutate_graph

    rows = []
    for kind in MUTATIONS:
        name = "seeded_open" if kind == "cut" else "seeded_periodic"
        case = next(case for case in cases if case.name == name)
        row = {"kind": kind, "passed": False}
        try:
            scratch = folder / kind
            scratch.mkdir()
            source = scratch / "generated.c"
            data = SOURCE.read_bytes() if kind == "dispatch" else render(mutate_graph(graph, kind)).encode()
            records.require(kind == "dispatch" or data != SOURCE.read_bytes(), f"No emitted C mutation for {kind}")
            source.write_bytes(data)
            operator, row["build"] = build_c(scratch, cc, source, wrong_dispatch=kind == "dispatch")
            expected, _, _ = checked_capture(native, case)
            row.update(execute_mutation(case, expected, operator, kind))
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            row["error"] = str(error)
        rows.append(row)
    return rows


def run_suite(args, folder, report):
    from bw_emit_c import render
    from bw_synthesis import synthesize

    baseline = json.loads(original.BASELINE.read_text())
    report["sources_sha256"] = fingerprint(baseline)
    graph = synthesize()
    report["graph_sha256"] = hashlib.sha256(graph.canonical_bytes()).hexdigest()
    records.require(render(graph).encode() == SOURCE.read_bytes(), "Live C source differs from the direct graph")
    paths = {name: folder / name for name in ("waves", "shared", "adapted")}
    for path in paths.values():
        path.mkdir()
    report["pin"] = check_pin(args.source, paths["adapted"])
    waves, waves_build = build_c(paths["waves"], args.cc)
    shared_native, shared_build = shared.build_c(paths["shared"], args.cc)
    adapted, adapted_build = build_c(paths["adapted"], args.cc, ADAPTER, public_pin_dir=paths["adapted"])
    replay, lean_build = build_lean(folder, args.lean, args.leanc)
    libraries = {"waves": waves, "shared": shared_native, "adapted": adapted}
    report["build"] = {"waves": waves_build, "shared": shared_build, "adapted": adapted_build, "lean": lean_build}
    cases = list(shared.cases())
    expected = {(c.name, n) for c in shared.fixtures.ORIGINAL["CASES"] for n in shared.fixtures.GRID_SIZES}
    coverage = [(c.name, c.initial.size) for c in cases if c.expected is not None]
    records.require(len(coverage) == len(expected) == 16 and set(coverage) == expected, "Canonical coverage differs")
    records.require(len(cases) == len({c.label for c in cases}) == 29, "Unexpected adversarial fixture coverage")
    for case in cases:
        row = {"case": case.name, "label": case.label, "canonical": case.expected is not None, "passed": False}
        try:
            execute_case(case, baseline, libraries, replay, folder, row)
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            row["error"] = str(error)
        report["cases"].append(row)
        print(f"{'Passed' if row['passed'] else 'Failed'} {case.label}", flush=True)
    report["mutations"] = collect_mutations(folder, args.cc, cases, waves, graph)
    report["lean_rejections"] = shared.lean_negative_controls(replay, folder)
    records.require(fingerprint(baseline) == report["sources_sha256"], "A bound source changed during execution")
    report["passed"] = all(item["passed"] for key in ("cases", "mutations", "lean_rejections") for item in report[key])
    if report["passed"]:
        report["orders_128_to_512"] = shared.fixtures.convergence(report["cases"])


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", default=os.environ.get("CC", "clang"))
    parser.add_argument("--lean", default="lean")
    parser.add_argument("--leanc", default="leanc")
    parser.add_argument("--source", type=Path, default=DEFAULT_PIN, help="pinned inviscid_burgers_1d.c")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args(argv)
    records.require(not args.output.exists(), f"Archive already exists: {args.output}")
    report = {"schema": 1, "passed": False, "requested_cfl": records.CFL, "tolerance": TOLERANCE,
              "cases": [], "mutations": [], "lean_rejections": [], "dense_seed": shared.fixtures.DENSE_SEED,
              "host": {"platform": platform.platform(), "machine": platform.machine(),
                       "python": platform.python_version(), "numpy": np.__version__}}
    with TemporaryDirectory(prefix="ck-burgers-waves-generated-") as scratch:
        folder = Path(scratch).resolve()
        prefixes = [(str(folder), "$BUILD"), (str(ROOT), "$REPO"), (str(Path.home()), "$USER_HOME")]
        try:
            lean_prefix = shared.checked_command([args.lean, "--print-prefix"]).strip()
            if lean_prefix:
                prefixes.insert(0, (lean_prefix, "$LEAN_PREFIX"))
            run_suite(args, folder, report)
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            report.update(passed=False, error=str(error))
        report["case_count"] = len(report["cases"])
        report["canonical_cases"] = sum(row["canonical"] for row in report["cases"])
        report["full_steps_compared"] = sum(row["schedule"]["steps"] for row in report["cases"] if "exact" in row)
        report["exact_totals"] = {
            path: {metric: sum(item[metric] for row in report["cases"]
                               for item in row.get("exact", {}).get(path, {}).values())
                   for metric in ("words_compared", "word_mismatches", "zero_sign_differences", "nonfinite_words")}
            for path in ("handwritten", "lean")}
        with args.output.open("x") as target:
            json.dump(original.sanitize(report, prefixes), target, indent=2, allow_nan=False)
            target.write("\n")
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
