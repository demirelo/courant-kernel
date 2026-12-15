#!/usr/bin/env python3
"""Build and compare completed Burgers SSPRK2 steps from native C and Lean Float."""

import argparse
import json
import os
from pathlib import Path
import platform
import shlex
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

import fixtures
import records
import regression


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASELINE = HERE.parent / "burgers/m4-max.json"
FP_FLAGS = ("-O3", "-fno-fast-math", "-ffp-contract=off")
C_FLAGS = ("-std=c11", *FP_FLAGS, "-Wall", "-Wextra", "-Wpedantic", "-Werror")
LEAN_FLAGS = ("-DwarningAsError=true",)


def fingerprint(baseline):
    required = {"solver/burgers.c", "solver/burgers.h", "solver/burgers_internal.h", "solver/burgers_spatial.h"}
    records.require(required.issubset(baseline["source_hashes"]), "Baseline omits solver files")
    original = {path: records.digest(ROOT / path) for path in baseline["source_hashes"]}
    records.require(original == baseline["source_hashes"], "Original Burgers sources differ from the baseline archive")
    names = ("BurgersTrace.lean", "capture.c", "fixtures.py", "records.py", "regression.py", "run.py")
    local = [BASELINE, ROOT / "lean-toolchain", ROOT / "docs/BURGERS-VERIFY-PRD.md",
             ROOT / "docs/BURGERS-PRD.md", *(HERE / name for name in names)]
    return {**original, **{str(path.relative_to(ROOT)): records.digest(path) for path in local}}


def version(executable):
    return subprocess.check_output([executable, "--version"], text=True).strip()


def compiler_actions(command):
    executable, *args = command
    dry = subprocess.run([executable, "-###", *args], cwd=ROOT, capture_output=True, text=True, check=True)
    actions = [shlex.split(line) for line in dry.stderr.splitlines() if '"-cc1"' in line]
    unsafe = {"-ffast-math", "-menable-unsafe-fp-math", "-menable-no-infs", "-menable-no-nans",
              "-fno-signed-zeros", "-fapprox-func", "-freciprocal-math", "-funsafe-math-optimizations",
              "-fassociative-math", "-ffinite-math-only", "-ffp-contract=fast", "-ffp-contract=on"}
    records.require(actions and all("-ffp-contract=off" in row and not unsafe.intersection(row) for row in actions),
                    f"Compiler actions changed the expected floating-point options: {executable}")
    macros = subprocess.run([executable, *FP_FLAGS, "-dM", "-E", "-x", "c", "-"], input="", text=True,
                            capture_output=True, check=True).stdout.splitlines()
    records.require(not any(line.startswith("#define __FAST_MATH__") for line in macros)
                    and "#define __FINITE_MATH_ONLY__ 0" in macros,
                    f"Compiler enables fast or finite-only math: {executable}")
    return [{"compiler": line[0], "target": line[line.index("-triple") + 1], "fp_contract": "off",
             "unsafe_fp_options": [], "fast_math_macro": False, "finite_math_only": False} for line in actions]


def build(folder, cc, lean, leanc):
    native, replay = folder / "burgers-capture", folder / "burgers-trace"
    generated = folder / "BurgersTrace.c"
    directory = HERE.relative_to(ROOT)
    native_recipe = [cc, *C_FLAGS, "-I", "solver", str(directory / "capture.c"), "solver/burgers.c",
                     "-lm", "-o", str(native)]
    gen_recipe = [lean, *LEAN_FLAGS, "-c", str(generated), str(directory / "BurgersTrace.lean")]
    lean_recipe = [leanc, *FP_FLAGS, str(generated), "-o", str(replay)]
    cc_version, leanc_version = version(cc), version(leanc)
    records.require("clang version" in cc_version.lower() and "clang version" in leanc_version.lower(),
                    "Replay compiler checks require Clang for both native and generated C")
    subprocess.run(gen_recipe, cwd=ROOT, check=True)
    native_actions, lean_actions = compiler_actions(native_recipe), compiler_actions(lean_recipe)
    for command in (native_recipe, lean_recipe):
        subprocess.run(command, cwd=ROOT, check=True)
    return native, replay, {
        "native": {"compiler_version": cc_version, "command": native_recipe, "actions": native_actions},
        "lean": {"toolchain": (ROOT / "lean-toolchain").read_text().strip(), "version": version(lean),
                 "generation_command": gen_recipe, "generated_c_sha256": records.digest(generated),
                 "c_compiler_version": leanc_version, "c_command": lean_recipe, "actions": lean_actions},
    }


def execute(folder, case, baseline, capture, replay):
    n = case.initial.size
    initial = folder / f"{case.label}.initial.bin"
    native_path = folder / f"{case.label}.native.bin"
    lean_path = folder / f"{case.label}.lean.bin"
    initial.write_bytes(records.field_bytes(case.initial))
    native_command = [str(capture), str(n), case.length, case.speed, case.time, records.CFL, str(int(case.periodic))]
    report = json.loads(subprocess.check_output([*native_command, initial, native_path], text=True))
    cfl = records.schedule(case, report)
    if case.name == "nominal_cfl_roundup":
        records.require(cfl["above_nominal_decimal"] and cfl["above_nominal_binary64"],
                        "The selected case did not exercise the nominal CFL overshoot")
    steps = report["steps"]
    lean_command = [str(replay), str(n), str(steps), str(report["periodic"]),
                    *(str(int(report[f"{key}_bits"], 16)) for key in ("dt", "scale", "speed_bound"))]
    subprocess.run([*lean_command, initial, lean_path], check=True)
    a, b = (records.load(path, n, steps) for path in (native_path, lean_path))
    row = {"case": case.name, "schedule": report, "exact_cfl": cfl,
           "repeated_native_matches_full_native": True, "initial_sha256": records.digest(initial),
           "native_trace_sha256": records.digest(native_path), "lean_trace_sha256": records.digest(lean_path),
           "trace_bytes": native_path.stat().st_size, "comparison": records.compare(a, b, case.initial),
           "physics": fixtures.physics(case, a, report, baseline)}
    if case.name == "signed_zero_periodic":
        row["regression"] = {"protocol": regression.protocol(folder, case, native_path, a, report),
                             "input_rejections": regression.input_rejections(folder, initial, native_command, lean_command)}
    return row


def sanitize(value, prefixes):
    if isinstance(value, str):
        for path, alias in prefixes:
            value = value.replace(path, alias)
        return value
    if isinstance(value, dict):
        return {key: sanitize(entry, prefixes) for key, entry in value.items()}
    if isinstance(value, (list, tuple)):
        return [sanitize(entry, prefixes) for entry in value]
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", default=os.environ.get("CC", "clang"))
    parser.add_argument("--lean", default="lean")
    parser.add_argument("--leanc", default="leanc")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    records.require(not args.output.exists(), f"Archive already exists: {args.output}")
    baseline = json.loads(BASELINE.read_text())
    sources = fingerprint(baseline)
    lean_prefix = subprocess.check_output([args.lean, "--print-prefix"], text=True).strip()
    rows = []
    with TemporaryDirectory(prefix="ck-burgers-trace-") as name:
        folder = Path(name).resolve()
        capture, replay, build_record = build(folder, args.cc, args.lean, args.leanc)
        for case in fixtures.cases():
            row = execute(folder, case, baseline, capture, replay)
            rows.append(row)
            print(f"Verified {row['comparison']['frames']} frames for {case.label}", flush=True)
    records.require(sources == fingerprint(baseline), "A replay source changed during execution")
    counts = [row["comparison"] for row in rows]
    result = {
        "protocol": "LE u64 step, binary64 step transfer, binary64 cumulative transfer, n binary64 cells",
        "requested_cfl": records.CFL, "dense_seed": fixtures.DENSE_SEED, "sources_sha256": sources,
        "host": {"platform": platform.platform(), "machine": platform.machine(),
                 "python": platform.python_version(), "numpy": np.__version__},
        "build": build_record, "case_count": len(rows), "frames": sum(row["frames"] for row in counts),
        "field_words": sum(row["field_words"] for row in counts),
        "transfer_words": sum(row["transfer_words"] for row in counts),
        "zero_sign_differences": {quantity: sum(row["zero_signs"][quantity]["differences"] for row in counts)
                                  for quantity in records.QUANTITIES},
        "nonzero_bit_mismatches": sum(row["nonzero_bit_mismatches"] for row in counts),
        "cfl_above_nominal_decimal_cases": sum(row["exact_cfl"]["above_nominal_decimal"] for row in rows),
        "cfl_above_nominal_binary64_cases": sum(row["exact_cfl"]["above_nominal_binary64"] for row in rows),
        "native_api_rejection_checks": sum(row["schedule"]["native_rejection_checks"] for row in rows),
        "original_128_to_512_l1_orders": fixtures.convergence(rows),
        "cases": rows,
    }
    records.require(sum("regression" in r for r in rows) == 1, "Missing or repeated regression controls")
    records.require(result["cfl_above_nominal_decimal_cases"] == result["cfl_above_nominal_binary64_cases"] == 1,
                    "The rounding witness coverage changed")
    records.require(not any(result["zero_sign_differences"].values()), "Unexpected sign of zero")
    prefixes = ((str(folder), "$BUILD"), (lean_prefix, "$LEAN_PREFIX"),
                (str(ROOT), "$REPO"), (str(Path.home()), "$USER_HOME"))
    with args.output.open("x") as stream:
        stream.write(json.dumps(sanitize(result, prefixes), indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
