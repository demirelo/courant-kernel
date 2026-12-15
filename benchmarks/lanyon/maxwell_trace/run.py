#!/usr/bin/env python3
"""Compile and replay the finite Maxwell execution traces."""

import argparse
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import platform
import shlex
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import fixtures
import physics
import regression
import trace


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASELINE = HERE.parent / "maxwell/results-m4-max.json"
LEAN_SOURCE = HERE / "MaxwellTrace.lean"
CAPTURE = HERE / "capture.c"
FP_FLAGS = ("-O3", "-fno-fast-math", "-ffp-contract=off")
C_FLAGS = ("-std=c11", *FP_FLAGS, "-Wall", "-Wextra", "-Wpedantic", "-Werror")
LEAN_FLAGS = ("-DwarningAsError=true",)


def fingerprint():
    expected = json.loads(BASELINE.read_text())["source_hashes"]
    original = {path: trace.file_digest(ROOT / path) for path in expected}
    trace.require(original == expected, "Original Maxwell sources differ from the benchmark archive")
    local = (LEAN_SOURCE, CAPTURE, Path(__file__).resolve(), HERE / "fixtures.py", HERE / "trace.py",
             HERE / "physics.py", HERE / "regression.py", ROOT / "lean-toolchain", ROOT / "docs/MAXWELL-PRD.md", BASELINE)
    return {**original, **{str(path.relative_to(ROOT)): trace.file_digest(path) for path in local}}


def compiler_actions(command):
    binary, *args = command
    dry = subprocess.run([binary, "-###", *args], text=True, capture_output=True, check=True)
    actions = [shlex.split(line) for line in dry.stderr.splitlines() if '"-cc1"' in line]
    unsafe = {"-ffast-math", "-menable-unsafe-fp-math", "-menable-no-infs", "-menable-no-nans", "-fno-signed-zeros",
              "-fapprox-func", "-freciprocal-math", "-funsafe-math-optimizations", "-fassociative-math",
              "-ffinite-math-only", "-ffp-contract=fast", "-ffp-contract=on"}
    trace.require(actions and all("-ffp-contract=off" in row and not unsafe.intersection(row) for row in actions),
                  f"Compiler actions changed the expected floating-point options: {binary}")
    macros = subprocess.run([binary, *FP_FLAGS, "-dM", "-E", "-x", "c", "-"], input="", text=True,
                            capture_output=True, check=True).stdout.splitlines()
    trace.require(not any(line.startswith("#define __FAST_MATH__") for line in macros)
                  and "#define __FINITE_MATH_ONLY__ 0" in macros, f"Compiler defines fast or finite-only math: {binary}")
    return [{"compiler": line[0], "target": line[line.index("-triple") + 1], "fp_contract": "off",
             "unsafe_fp_options": [], "fast_math_macro": False, "finite_math_only": False} for line in actions]


def version(binary):
    return subprocess.check_output([binary, "--version"], text=True).strip()


def build(folder, compiler, lean, leanc):
    capture_bin = folder / "maxwell-capture"
    lean_bin = folder / "maxwell-trace"
    generated = folder / "MaxwellTrace.c"
    c_command = [compiler, *C_FLAGS, "-I", str(ROOT / "solver"), str(CAPTURE), str(ROOT / "solver/mx2.c"),
                 "-lm", "-o", str(capture_bin)]
    lean_command = [lean, *LEAN_FLAGS, "-c", str(generated), str(LEAN_SOURCE)]
    leanc_command = [leanc, *FP_FLAGS, str(generated), "-o", str(lean_bin)]
    c_version, leanc_version = version(compiler), version(leanc)
    trace.require("clang version" in c_version.lower() and "clang version" in leanc_version.lower(),
                  "Floating-point action checks require Clang for both generated and native C")
    subprocess.run(lean_command, cwd=ROOT, check=True)
    c_actions, lean_actions = compiler_actions(c_command), compiler_actions(leanc_command)
    for command in (c_command, leanc_command):
        subprocess.run(command, cwd=ROOT, check=True)

    def portable(command):
        return [arg.replace(str(ROOT) + "/", "").replace(str(folder), "$BUILD") for arg in command]

    record = {"native_c": {"compiler_version": c_version, "command": portable(c_command), "actions": c_actions},
              "lean": {"toolchain": (ROOT / "lean-toolchain").read_text().strip(), "version": version(lean),
                       "generation_command": portable(lean_command), "generated_c_sha256": trace.file_digest(generated),
                       "c_compiler_version": leanc_version, "c_command": portable(leanc_command), "actions": lean_actions}}
    return capture_bin, lean_bin, record


def execute(folder, capture, lean, case):
    n = case.initial.shape[0]
    time_text, cfl_text = str(fixtures.TIME), str(fixtures.CFL)
    expected_steps = math.ceil(2 * n * Fraction(time_text) / Fraction(cfl_text))
    finite = trace.finite_bound(case.initial, expected_steps)
    initial_path = folder / (case.name + ".input.bin")
    initial_path.write_bytes(trace.field_bytes(case.initial))
    native_path = folder / (case.name + ".native.bin")
    report = json.loads(subprocess.check_output([capture, str(n), time_text, cfl_text, initial_path, native_path], text=True))
    steps, scale = trace.schedule(report, n, time_text, cfl_text)
    scale_bits = int(report["scale_bits"], 16)
    lean_path = folder / (case.name + ".lean.bin")
    subprocess.run([lean, str(n), str(steps), str(scale_bits), initial_path, lean_path], check=True)
    c_fields, l_fields = trace.load(native_path, n, steps), trace.load(lean_path, n, steps)
    comparison = trace.compare(c_fields, l_fields, case.initial)
    result = {"case": case.name, "schedule": report, "observed_and_unobserved_native_outputs_match": True,
              "finite_fixture_bound": finite, "initial_sha256": trace.file_digest(initial_path),
              "native_trace_sha256": trace.file_digest(native_path), "lean_trace_sha256": trace.file_digest(lean_path),
              "trace_bytes": native_path.stat().st_size, "comparison": comparison,
              "physics": physics.check(case, c_fields, scale)}
    if case.name == "signed_zero":
        result["regression"] = {
            "protocol": regression.protocol_controls(folder, case, native_path, lean_path, steps, report, time_text, cfl_text),
            "input_rejections": regression.reject_inputs(folder, capture, lean, case, steps, scale_bits, time_text, cfl_text),
        }
    return result


def sanitize(value, paths):
    if isinstance(value, str):
        for path, replacement in paths:
            value = value.replace(path, replacement)
        return value
    if isinstance(value, dict):
        return {key: sanitize(entry, paths) for key, entry in value.items()}
    if isinstance(value, (list, tuple)):
        return [sanitize(entry, paths) for entry in value]
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", default=os.environ.get("CC", "clang"))
    parser.add_argument("--lean", default="lean")
    parser.add_argument("--leanc", default="leanc")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    trace.require(not args.output.exists(), f"Archive already exists: {args.output}")
    sources = fingerprint()
    lean_prefix = subprocess.check_output([args.lean, "--print-prefix"], text=True).strip()
    with TemporaryDirectory(prefix="ck-maxwell-trace-") as name:
        folder = Path(name).resolve()
        capture, lean, build_record = build(folder, args.cc, args.lean, args.leanc)
        rows = []
        for case in fixtures.cases():
            row = execute(folder, capture, lean, case)
            rows.append(row)
            print(f"Verified {row['schedule']['observer_frames']} {case.name} frames", flush=True)
    trace.require(sources == fingerprint(), "A trace source changed during execution")
    checks = [row["comparison"] for row in rows]
    result = {"protocol": "LE u64 step + n*n*6 binary64 words, step 0 through final SSPRK2 step",
              "components": fixtures.COMPONENTS, "time": fixtures.TIME, "cfl_limit": fixtures.CFL,
              "dense_seed": fixtures.DENSE_SEED, "host": {"platform": platform.platform(), "machine": platform.machine(),
                                                            "python": platform.python_version(), "numpy": np.__version__},
              "sources_sha256": sources, "build": build_record, "case_count": len(rows),
              "frames_compared": sum(row["frames_compared"] for row in checks),
              "words_compared": sum(row["words_compared"] for row in checks),
              "zero_sign_differences": sum(row["zero_sign_differences"] for row in checks),
              "nonzero_bit_mismatches": 0, "cases": rows}
    prefixes = ((str(folder), "$BUILD"), (lean_prefix, "$LEAN_PREFIX"),
                (str(ROOT), "$REPO"), (str(Path.home()), "$USER_HOME"))
    with args.output.open("x") as target:
        target.write(json.dumps(sanitize(result, prefixes), indent=2, allow_nan=False) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
