"""Repeat the frozen volume protocol with mach_absolute_time on Apple arm64."""

import argparse
from collections import Counter
import ctypes as ct
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import runpy
import statistics
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
ROOT = HERE.parents[3]
BASE = runpy.run_path(str(PARENT / "verify.py"))
SEEDS = (93247, 172817)
CALIBRATION_SAMPLES = 4096
ARCHIVES = {
    "accuracy-m4-max.json": "8e87dee847cfd34bba74d87ee2948e35bbc57c86e89752bf4a29cace3e0c3ade",
    "timing-m4-max-1.json": "bc753b5d53f0728e68eee1248746e7f7a9ff9f9cc0fe482efbaf045e2a8ea082",
    "timing-m4-max-2.json": "e4115d9778ae565634008f9d46eef388a8108617fa20ab0539a90a0749603772",
}


def configure_clock(folder, library, build, compiler):
    source = HERE / "timer.c"
    dylib = folder / "mach-clock.dylib"
    cmd = [compiler, *build["flags"], "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-dynamiclib",
           str(source.relative_to(ROOT)), "-o", str(dylib)]
    subprocess.run(cmd, cwd=ROOT, check=True)
    build["commands"].append([arg.replace(str(folder), "$BUILD") for arg in cmd])
    clock = ct.CDLL(str(dylib))
    clock.ck_burgers_volume_mach_time.argtypes = [ct.c_void_p, ct.c_size_t, ct.c_void_p, ct.c_void_p]
    clock.ck_burgers_volume_mach_time.restype = ct.c_uint64
    clock.ck_burgers_volume_mach_pair_ticks.argtypes = []
    clock.ck_burgers_volume_mach_pair_ticks.restype = ct.c_uint64
    clock.ck_burgers_volume_mach_last_ticks.argtypes = []
    clock.ck_burgers_volume_mach_last_ticks.restype = ct.c_uint64
    clock.ck_burgers_volume_mach_init.argtypes = [ct.POINTER(ct.c_uint32), ct.POINTER(ct.c_uint32)]
    clock.ck_burgers_volume_mach_init.restype = ct.c_int
    numerator, denominator = ct.c_uint32(), ct.c_uint32()
    status = clock.ck_burgers_volume_mach_init(ct.byref(numerator), ct.byref(denominator))
    BASE["require"](status == 0, "Mach timebase initialization failed")
    # Route the unchanged measurement harness to this shared library symbol.
    library.ck_burgers_volume_time = clock.ck_burgers_volume_mach_time
    build["bound_timing_symbol"] = "ck_burgers_volume_mach_time from mach-clock.dylib"
    return clock, {"numerator": numerator.value, "denominator": denominator.value,
                   "ns_per_tick": numerator.value / denominator.value}


def calibration_stats(values):
    count = len(values)
    nonzero = [value for value in values if value > 0]
    return {"samples": count, "zero_samples": count - len(nonzero), "nonzero_samples": len(nonzero),
            "zero_fraction": (count - len(nonzero)) / count, "nonzero_fraction": len(nonzero) / count,
            "all_min": min(values), "all_median": statistics.median(values), "all_max": max(values),
            "positive_min": min(nonzero) if nonzero else None,
            "positive_median": statistics.median(nonzero) if nonzero else None,
            "positive_max": max(nonzero) if nonzero else None,
            "histogram": dict(sorted(Counter(values).items()))}


def calibrate(clock):
    noop = ct.cast(clock.ck_burgers_volume_mach_noop, ct.c_void_p)
    timer = clock.ck_burgers_volume_mach_time
    read_pair_ticks = clock.ck_burgers_volume_mach_pair_ticks
    for _ in range(16):
        read_pair_ticks()
        timer(noop, 0, None, None)
    pair, empty_call = [], []
    for _ in range(CALIBRATION_SAMPLES):
        pair.append(read_pair_ticks())
        empty_call.append(timer(noop, 0, None, None))
    return {"consecutive_clock_reads_in_ticks": calibration_stats(pair),
            "empty_batch_call_in_integer_ns": calibration_stats(empty_call),
            "overhead_subtracted": False}


def collect(library, clock, timebase, seed, check):
    start = datetime.now(timezone.utc).isoformat()
    calibration = calibrate(clock)
    positive = calibration["consecutive_clock_reads_in_ticks"]["positive_min"]
    interval = None if positive is None else positive * timebase["ns_per_tick"]
    ready = interval is not None and interval < 100
    check(ready, "Minimum positive measured timer interval below 100 ns")
    timing = {"conditions": [], "seed": seed, "status": "timer_resolution_failed"}
    if ready:
        sampled_ticks = []

        def record_time(*args):
            elapsed = clock.ck_burgers_volume_mach_time(*args)
            sampled_ticks.append(clock.ck_burgers_volume_mach_last_ticks())
            return elapsed

        library.ck_burgers_volume_time = record_time
        timing = BASE["measure"](library, seed, check)
        results = [trial["candidates"][name] for group in timing["conditions"]
                   for trial in group["sets"] for name in trial["order"]]
        for result, ticks in zip(results, sampled_ticks, strict=True):
            result["raw_ticks"] = ticks
            BASE["require"](ticks * timebase["numerator"] // timebase["denominator"] == result["ns"],
                            "Recorded raw Mach ticks do not match elapsed nanoseconds")
        timing["status"] = "complete"
    timing.update(timer="mach_absolute_time", calibration=calibration, start_utc=start,
                  end_utc=datetime.now(timezone.utc).isoformat(), timebase=timebase,
                  smallest_positive_measured_interval_ns=interval)
    return timing


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--timing-seed", type=int, choices=SEEDS)
    args = parser.parse_args()
    BASE["require"](sys.platform == "darwin" and platform.machine() == "arm64", "Requires Apple arm64")
    baseline, baseline_digest = BASE["original_archive"]()
    sha = BASE["sha"]
    for filename, expected in ARCHIVES.items():
        BASE["require"](sha((PARENT / filename).read_bytes()) == expected, f"Frozen archive changed: {filename}")
    compiler = os.environ.get("CC", "clang")
    gates = {}

    def check(condition, label):
        BASE["require"](label not in gates, f"Duplicate gate {label}")
        gates[label] = bool(condition)

    subprocess.run([sys.executable, "tools/synthesize_burgers.py", "--check"], cwd=ROOT, check=True)
    with tempfile.TemporaryDirectory(prefix="ck-dg-highres-") as directory:
        folder = Path(directory)
        library, build = BASE["build"](folder, compiler, args.source_dir, None)
        clock, timebase = configure_clock(folder, library, build, compiler)
        for row in build["assembly"]:
            check(row["inline_numeric_loop"], f"p{row['degree']} {row['candidate']} inlined arithmetic and stores")
        volumes = BASE["volume_checks"](library, baseline, check)
        integration = BASE["solve_checks"](library, check)
        timing = None
        if args.timing_seed is not None and all(gates.values()):
            timing = collect(library, clock, timebase, args.timing_seed, check)
    base_sources = json.loads((PARENT / "accuracy-m4-max.json").read_text(encoding="utf-8"))["sources"]
    for filename, digest in base_sources.items():
        BASE["require"](sha((ROOT / filename).read_bytes()) == digest, f"Frozen synthesis source changed: {filename}")
    paths = [HERE / "timer.c", Path(__file__).resolve(), ROOT / "docs/DG-HIGHRES.md"]
    sources = {str(path.relative_to(ROOT)): sha(path.read_bytes()) for path in paths}
    report = {"platform": platform.platform(), "original_archive_sha256": baseline_digest,
              "preserved_archives": ARCHIVES, "sources": {**base_sources, **sources}, "build": build,
              "compiler": subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
              "timebase": timebase, "volume_tolerance_scaled": BASE["EPSILON"], "volumes": volumes,
              "integration": integration, "timing": timing, "gates": gates}
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    failures = [label for label, passed in gates.items() if not passed]
    for label in failures:
        print(f"FAIL {label}", file=sys.stderr)
    print(f"{len(gates) - len(failures)}/{len(gates)} Burgers synthesis checks passed.")
    return bool(failures)


if __name__ == "__main__":
    raise SystemExit(main())
