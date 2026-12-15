"""Verify synthesized Burgers volume terms and measure complete volume batches."""

import argparse
import ctypes as ct
import hashlib
import itertools
import json
import os
from pathlib import Path
import platform
import re
import runpy
import subprocess
import sys
import tempfile
from types import SimpleNamespace
from urllib.request import urlopen

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ORIGINAL = HERE.parent / "burgers_dg"
DG = runpy.run_path(str(ORIGINAL / "verify.py"))
PTR, CONFIG, STATS = (DG[name] for name in ("PTR", "Config", "Stats"))
CANDIDATES = ("synthesized", "native_gauss", "public_gauss")
SYMBOLS = ("synthesized", "native", "pinned")
CACHE_BYTES = 512 * 1024**2
STREAM_CELLS = 4 * 1024**2
HOT_CELLS = 16 * 1024
EPSILON = 1e-12


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def addr(array):
    return PTR(array.ctypes.data)


def original_archive():
    path = ORIGINAL / "results-m4-max.json"
    record = json.loads(path.read_text(encoding="utf-8"))
    require(all(record["gates"].values()), "The original Burgers DG run has failed gates")
    for name, digest in record["sources"].items():
        require(sha((ROOT / name).read_bytes()) == digest, f"Original Burgers DG source changed: {name}")
    return record, sha(path.read_bytes())


def pinned_files(folder, source_dir):
    records = []
    for degree, (git_blob, digest) in DG["BLOBS"].items():
        name = f"inviscid_burgers_1d_dg_p{degree}.c"
        url = f"{DG['URL']}/{name}"
        if source_dir is None:
            with urlopen(url, timeout=25) as response:
                data = response.read()
        else:
            data = (source_dir / name).read_bytes()
        require(sha(data) == digest, f"SHA-256 mismatch for {name}")
        git_data = f"blob {len(data)}\0".encode() + data
        require(hashlib.sha1(git_data).hexdigest() == git_blob, f"Git blob mismatch for {name}")
        (folder / name).write_bytes(data)
        records.append({"degree": degree, "sha256": digest, "git_blob": git_blob, "url": url})
    return records


def build(folder, compiler, source_dir, asm_dir):
    base = ("-std=c11", "-O3", "-ffp-contract=off", "-fno-fast-math", "-fno-lto", "-fPIC")
    architecture = ("-mcpu=apple-m4",) if sys.platform == "darwin" and platform.machine() == "arm64" else ()
    flags = (*base, *architecture)
    warnings = ("-Wall", "-Wextra", "-Wpedantic", "-Werror")
    include = ("-I", "solver", "-I", str(folder))
    records = pinned_files(folder, source_dir)
    commands = []

    def run(*args):
        command = [compiler, *args]
        subprocess.run(command, check=True, cwd=ROOT)
        commands.append([str(arg).replace(str(folder), "$BUILD") for arg in command])

    objects = []
    for filename in ("solver/burgers_dg.c", "benchmarks/lanyon/dg_synthesis/driver.c",
                     "benchmarks/lanyon/dg_synthesis/timer.c"):
        destination = str(folder / (Path(filename).stem + ".o"))
        run(*flags, *warnings, *include, "-c", filename, "-o", destination)
        objects.append(destination)
    inspection = []
    if asm_dir is not None:
        asm_dir.mkdir(parents=True, exist_ok=True)
    for degree in (1, 2):
        destination = str(folder / f"batch-p{degree}.o")
        source = "benchmarks/lanyon/dg_synthesis/batch.c"
        args = (*flags, *include, f"-DDEGREE={degree}")
        run(*args, "-c", source, "-o", destination)
        objects.append(destination)
        assembly = folder / f"batch-p{degree}.s"
        run(*args, "-S", source, "-o", str(assembly))
        inspected = inspect_assembly(assembly.read_text(encoding="utf-8"), degree)
        inspection.extend(inspected)
        if asm_dir is not None:
            (asm_dir / assembly.name).write_bytes(assembly.read_bytes())
    lib = folder / "volumes"
    link = "-dynamiclib" if sys.platform == "darwin" else "-shared"
    run(link, "-fno-lto", *objects, "-lm", "-o", str(lib))
    library = ct.CDLL(str(lib))
    configure(library)
    return library, {"flags": flags, "commands": commands, "pins": records, "assembly": inspection}


def inspect_assembly(assembly, degree):
    observations = []
    for candidate, symbol in zip(CANDIDATES, SYMBOLS, strict=True):
        prefix = f"ck_burgers_volume_batch_p{degree}_{symbol}"
        body = re.search(rf"^_?{prefix}:[^\n]*\n(.*?)(?=^[ \t]*\.globl\b|\Z)", assembly, re.S | re.M)
        require(body is not None, f"No compiled batch body for p{degree} {candidate}")
        instructions = body[1]
        multiply = len(re.findall(r"(?m)^\s*(?:fmul|mulsd|mulpd|vmulpd|vmulsd)\b", instructions))
        store = len(re.findall(r"(?m)^\s*(?:str|stur|stp|st1|st2|movsd|movupd|movups|movq|vmovupd)\b", instructions))
        call = len(re.findall(r"(?m)^\s*(?:bl|blr|call|callq)\b", instructions))
        observations.append({"degree": degree, "candidate": candidate, "fp_multiply_instructions": multiply,
                             "store_or_move_instructions": store, "call_instructions": call,
                             "inline_numeric_loop": multiply > 0 and store > 0 and call == 0})
    return observations


def configure(library):
    for name in ("ck_burgers_dg_solve", "ck_burgers_dg_synthesized_solve"):
        function = getattr(library, name)
        function.argtypes = [CONFIG, PTR, PTR, ct.POINTER(STATS)]
        function.restype = ct.c_int
    for name in ("ck_burgers_dg_gauss_residual", "ck_burgers_dg_synthesized_residual"):
        function = getattr(library, name)
        function.argtypes = [CONFIG, PTR, PTR]
        function.restype = ct.c_double
    for degree in (1, 2):
        for symbol in SYMBOLS:
            fn = getattr(library, f"ck_burgers_volume_batch_p{degree}_{symbol}")
            fn.argtypes = [ct.c_size_t, PTR, PTR]
            fn.restype = None
    library.ck_burgers_volume_time.argtypes = [PTR, ct.c_size_t, PTR, PTR]
    library.ck_burgers_volume_time.restype = ct.c_uint64
    library.ck_burgers_volume_touch.argtypes = [PTR, PTR, ct.c_size_t]
    library.ck_burgers_volume_touch.restype = None
    library.ck_burgers_volume_evict.argtypes = [PTR, ct.c_size_t]
    library.ck_burgers_volume_evict.restype = None


def candidates(library, degree):
    return {candidate: getattr(library, f"ck_burgers_volume_batch_p{degree}_{symbol}")
            for candidate, symbol in zip(CANDIDATES, SYMBOLS, strict=True)}


def polynomial_values(q):
    expected = np.zeros_like(q)
    scale = np.ones_like(q)
    mean, slope = q[:, 0], q[:, 1]
    expected[:, 1] = mean**2 + slope**2 / 3
    if q.shape[1] == 3:
        quadratic = q[:, 2]
        expected[:, 1] += quadratic**2 / 5
        a, b = 2 * mean * slope, 4 * slope * quadratic / 5
        expected[:, 2] = a + b
        scale[:, 2] = np.maximum(1, np.abs(a) + np.abs(b))
    scale[:, 1] = np.maximum(1, expected[:, 1])
    return expected, scale


def compare(output, expected, scale):
    difference = np.abs(output - expected)
    finite = bool(np.isfinite(output).all())
    max_abs = float(np.max(difference)) if finite else None
    scaled = float(np.max(difference / scale)) if finite else None
    return {"finite": finite, "maximum_absolute_error": max_abs, "maximum_scaled_error": scaled,
            "pass": finite and scaled <= EPSILON, "output_sha256": sha(memoryview(output))}


def volume_checks(library, baseline, check):
    tests = []
    cases = {case.name: case for case in DG["FV_REFERENCE"]["CASES"]}
    for degree in (1, 2):
        rng = np.random.default_rng(81927 + degree)
        datasets = [("signed_seed_" + str(81927 + degree), rng.uniform(-4, 4, (256, degree + 1)))]
        for row in baseline["cases"]:
            if row["degree"] == degree:
                label = f"{row['case']}_n{row['n']}_{'limited' if row['limited'] else 'unlimited'}"
                projection = DG["modal_projection"](cases[row["case"]], row["n"], degree)
                datasets.append((label, np.ascontiguousarray(projection[:, :degree + 1])))
        for label, q in datasets:
            p = np.pad(q, ((0, 0), (0, 2 - degree)))
            exact = DG["oracle_volume"](p)[:, :degree + 1]
            formula, scale = polynomial_values(q)
            check(compare(formula, exact, scale)["pass"], f"p{degree} {label} frozen polynomial versus quadrature")
            row = {"degree": degree, "inputs": label, "cells": len(q), "input_sha256": sha(memoryview(q)),
                   "paths": {}}
            for name, evaluate in candidates(library, degree).items():
                output = np.full_like(q, np.nan)
                evaluate(len(q), addr(q), addr(output))
                result = compare(output, exact, scale)
                check(result["pass"], f"p{degree} {label} {name} volume versus quadrature")
                row["paths"][name] = result
            tests.append(row)
    return tests


def replace_integration_labels(record):
    if isinstance(record, list):
        return [replace_integration_labels(item) for item in record]
    if isinstance(record, dict):
        return {key.replace("pinned", "synthesized"): replace_integration_labels(value)
                for key, value in record.items()}
    return record


def solve_checks(library, check):
    # The original checker runs every frozen gate on its two driver slots.
    # Supply the synthesized residual and solve for the second slot.
    comparison = SimpleNamespace(
        ck_burgers_dg_solve=library.ck_burgers_dg_solve,
        ck_burgers_dg_pin1_solve=library.ck_burgers_dg_synthesized_solve,
        ck_burgers_dg_pin2_solve=library.ck_burgers_dg_synthesized_solve,
        ck_burgers_dg_native_residual=library.ck_burgers_dg_gauss_residual,
        ck_burgers_dg_pin1_residual=library.ck_burgers_dg_synthesized_residual,
        ck_burgers_dg_pin2_residual=library.ck_burgers_dg_synthesized_residual,
    )

    def adapted_check(condition, label):
        check(condition, label.replace("pinned", "synthesized"))

    stencils = DG["stencil_checks"](comparison, adapted_check)
    results = DG["numerical_checks"](comparison, adapted_check)
    return replace_integration_labels({"stencils": stencils, "cases": results})


def cache_info():
    measurements = {}
    for key in ("hw.perflevel0.l2cachesize", "hw.perflevel1.l2cachesize", "hw.l3cachesize",
                "hw.cachelinesize", "machdep.cpu.brand_string"):
        command = subprocess.run(["sysctl", "-n", key], capture_output=True, text=True)
        if command.returncode == 0:
            value = command.stdout.strip()
            if key == "machdep.cpu.brand_string" and value:
                measurements[key] = value
            elif value.isdecimal() and int(value) > 0:
                measurements[key] = int(value)
    return measurements


def fill_input(q, seed):
    np.random.default_rng(seed).random(out=q)
    q *= 2.5
    q -= 1.25


def measure(library, seed, check):
    require(sys.platform == "darwin" and platform.machine() == "arm64", "Timing protocol requires Apple arm64")
    hosts = cache_info()
    if "hw.l3cachesize" in hosts:
        require(CACHE_BYTES > 2 * hosts["hw.l3cachesize"], "512 MiB sweep must exceed twice the reported L3")
    rng = np.random.default_rng(seed)
    cache = np.empty(CACHE_BYTES, dtype=np.uint8)
    cache.fill(149)
    summary = []
    for degree in (1, 2):
        functions = candidates(library, degree)
        for condition, cells in (("cache_resident", HOT_CELLS), ("512MiB_sweep", STREAM_CELLS)):
            shape = (cells, degree + 1)
            q, output = np.empty(shape), np.empty(shape)
            if condition == "cache_resident" and "hw.perflevel1.l2cachesize" in hosts:
                require(q.nbytes + output.nbytes < hosts["hw.perflevel1.l2cachesize"], "Hot pair exceeds E-core L2")
            orders = list(itertools.permutations(CANDIDATES)) * 2
            rng.shuffle(orders)
            warm_seed = int(rng.integers(2**63))
            fill_input(q, warm_seed)
            warm_digest = sha(memoryview(q))
            expected, scale = polynomial_values(q)
            warm_checks = {}
            for name, function in functions.items():
                output.fill(np.nan)
                function(cells, addr(q), addr(output))
                warm_checks[name] = compare(output, expected, scale)
                check(warm_checks[name]["pass"], f"p{degree} {condition} warm-up {name}")
            del expected, scale
            seen = {warm_digest}
            trials = []
            for index, order in enumerate(orders, 1):
                trial_seed = int(rng.integers(2**63))
                fill_input(q, trial_seed)
                digest = sha(memoryview(q))
                require(digest not in seen, "Each timed set needs distinct modal inputs")
                seen.add(digest)
                expected, scale = polynomial_values(q)
                values = {}
                for name in order:
                    output.fill(np.nan)
                    if condition == "cache_resident":
                        library.ck_burgers_volume_touch(addr(q), addr(output), q.nbytes)
                    else:
                        library.ck_burgers_volume_evict(addr(cache), cache.nbytes)
                    elapsed = library.ck_burgers_volume_time(ct.cast(functions[name], PTR), cells,
                                                            addr(q), addr(output))
                    require(elapsed > 0, "Monotonic volume timer failed")
                    result = compare(output, expected, scale)
                    check(result["pass"], f"p{degree} {condition} set {index} {name} output")
                    values[name] = {"ns": elapsed, "ns_per_cell": elapsed / cells, **result}
                check(sha(memoryview(q)) == digest, f"p{degree} {condition} set {index} input unchanged")
                ratios = {f"{first}_over_{second}": values[first]["ns"] / values[second]["ns"]
                          for first, second in itertools.combinations(CANDIDATES, 2)}
                trials.append({"seed": trial_seed, "input_sha256": digest, "order": order,
                               "candidates": values, "paired_time_ratios": ratios})
                del expected, scale
            pairs = [f"{first}_over_{second}" for first, second in itertools.combinations(CANDIDATES, 2)]
            overview = {name: distribution([trial["candidates"][name]["ns_per_cell"] for trial in trials])
                        for name in CANDIDATES}
            summary.append({"degree": degree, "condition": condition, "cells": cells,
                            "stride_bytes": q.strides[0], "input_output_bytes": q.nbytes + output.nbytes,
                            "warmup_seed": warm_seed, "warmup_sha256": warm_digest, "warmup": warm_checks,
                            "ns_per_cell": overview, "paired_time_ratios": {pair: distribution(
                                [row["paired_time_ratios"][pair] for row in trials]) for pair in pairs},
                            "sets": trials})
            print(f"p{degree} {condition} complete", flush=True)
    return {"seed": seed, "cache": hosts, "sweep_bytes": cache.nbytes, "timer": "clock_gettime(CLOCK_MONOTONIC)",
            "threading": "One C calling thread. macOS core affinity unspecified.", "conditions": summary}


def distribution(values):
    return {"min": min(values), "median": float(np.median(values)), "max": max(values)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--asm-dir", type=Path)
    parser.add_argument("--timing-seed", type=int)
    args = parser.parse_args()
    compiler = os.environ.get("CC", "clang")
    baseline, baseline_digest = original_archive()
    gates = {}

    def check(condition, label):
        require(label not in gates, f"Duplicate gate {label}")
        gates[label] = bool(condition)

    command = [sys.executable, "tools/synthesize_burgers.py", "--check"]
    subprocess.run(command, check=True, cwd=ROOT)
    with tempfile.TemporaryDirectory(prefix="ck-dg-synthesis-") as folder:
        library, build_record = build(Path(folder), compiler, args.source_dir, args.asm_dir)
        for row in build_record["assembly"]:
            check(row["inline_numeric_loop"], f"p{row['degree']} {row['candidate']} inlined arithmetic and stores")
        volumes = volume_checks(library, baseline, check)
        integration = solve_checks(library, check)
        timing = None
        if args.timing_seed is not None and all(gates.values()):
            timing = measure(library, args.timing_seed, check)
    paths = sorted([*HERE.glob("*.c"), Path(__file__).resolve(), ROOT / "tools/synthesize_burgers.py",
                    ROOT / "solver/burgers_volume_generated.h", ROOT / "docs/DG-SYNTHESIS-PRD.md"])
    report = {"platform": platform.platform(), "numpy": np.__version__, "original_archive_sha256": baseline_digest,
              "sources": {str(p.relative_to(ROOT)): sha(p.read_bytes()) for p in paths},
              "compiler": subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
              "build": build_record, "volume_tolerance_scaled": EPSILON, "volumes": volumes,
              "integration": integration, "timing": timing, "gates": gates}
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    failures = [name for name, passed in gates.items() if not passed]
    for failure in failures:
        print(f"FAIL {failure}", file=sys.stderr)
    print(f"{len(gates) - len(failures)}/{len(gates)} Burgers synthesis checks passed.")
    return bool(failures)


if __name__ == "__main__":
    raise SystemExit(main())
