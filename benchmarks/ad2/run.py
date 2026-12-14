#!/usr/bin/env python3
"""Replay the paired experiment in docs/AD2-PRD.md with pinned upstream C."""
import argparse
import hashlib
import json
import platform
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT))
from tools import ad2
from benchmarks.ad2 import reference as ref

PIN = "71d2724e9d5bee03913a5a0fd151255f0478feed"
SOURCE = "advection_diffusion_iso_2d.c"
SHA = "efbfe1901960fea2fa7dc9c475d4121058152dce58f68053c1d4f2b78bc1811e"
URL = f"https://raw.githubusercontent.com/lanyonai/AdvectionDiffusion/{PIN}/implementations/{SOURCE}"
PATHS = ["ck", "lanyon_flux", "neutral_flux", "neutral_weights", "lanyon_weights"]
PAIRS = [(1,0), (2,0), (1,2), (3,0), (4,0)]
SEED = 714209


def digest(data):
    return hashlib.sha256(data).hexdigest()


def compile_adapter(folder, local):
    if local:
        data = local.read_bytes()
    else:
        with urllib.request.urlopen(URL, timeout=30) as response:
            data = response.read()
    if digest(data) != SHA:
        raise ValueError("Lanyon source digest mismatch")
    (folder / SOURCE).write_bytes(data)
    start = time.perf_counter()
    lib = ad2.build(folder, folder)
    return lib, time.perf_counter() - start


def assess(out, expected, ck):
    minimum = float(out.min())
    drift = float(np.max(abs(out.mean(axis=(0,1)) - 0.5)) / 0.5)
    error = float(np.max(np.abs(out - expected)))
    gap = float(np.max(np.abs(out - ck)))
    return dict(minimum=minimum, max_relative_mass_drift=drift, max_error=error,
                max_difference_vs_ck=gap,
                passed=minimum >= 0 and drift <= 1e-11 and error + 1e-4 <= .01 and gap <= 1e-10)


def measure(lib, inputs, basis, shear, index):
    dx, dy = (0, 0) if shear else (37*index % ref.N, 73*index % ref.N)
    shift = (dx, dy)
    east, north = ref.faces(ref.N, shear, shift)
    target = ref.tracers(basis, shift)
    record = dict(shift=shift, methods={})
    outputs = {}
    for j in range(5):
        mode = (index+j) % 5
        name = PATHS[mode]
        start = time.perf_counter_ns()
        out, info = ad2.solve(lib, inputs, east, north, ref.D, ref.T, tol=1e-11, mode=mode)
        elapsed = time.perf_counter_ns() - start
        if (info["steps"] != 583 or info["max_abs_divergence"] > 1e-11
                or info["max_peclet"] > 2 or not np.isfinite(out).all()):
            raise ValueError(f"invalid time step, faces or output from {name}")
        record["methods"][name] = dict(ns=elapsed, **info)
        outputs[name] = out
    for name, out in outputs.items():
        record["methods"][name].update(assess(out, target, outputs["ck"]))
    return record


def summarize(rows, shear):
    if len(rows) != 50 or any(set(r["methods"]) != set(PATHS) for r in [*rows, shear]):
        raise ValueError("incomplete trial")
    ok = all(m["passed"] for r in [*rows, shear] for m in r["methods"].values())
    worst = max(m["max_error"] for r in [*rows, shear] for m in r["methods"].values())
    result = dict(eligible=ok, worst_error=worst, ratios={}, median_ms={},
                  error_plus_allowance={str(e): worst + 1e-4 <= e for e in (.005,.01,.02)})
    if not ok:
        return result
    times = np.array([[r["methods"][name]["ns"] for name in PATHS] for r in rows])
    ix = np.random.default_rng(SEED).integers(0, 10, (10000, 10))
    result["median_ms"] = dict(zip(PATHS, (np.median(times, axis=0)/1e6).tolist()))
    for i,j in PAIRS:
        ratios = times[:,i]/times[:,j]
        boot = np.median(ratios.reshape(10,5)[ix].reshape(-1,50), axis=1)
        result["ratios"][PATHS[i]+"/"+PATHS[j]] = dict(
            median=float(np.median(ratios)), low=float(ratios.min()), high=float(ratios.max()),
            interval=np.percentile(boot,[2.5,97.5]).tolist())
    result["direct_2x"] = result["ratios"]["lanyon_flux/ck"]["interval"][0] >= 2
    result["beats_precomputed"] = all(result["ratios"][path+"/ck"]["interval"][0] > 1
                                        for path in PATHS[3:])
    return result


def run(local, path):
    sources = ["solver/ck_ad2.c", "solver/ck_ad2.h", "tools/ad2.py", "docs/AD2-PRD.md",
               "benchmarks/ad2/adapter.c", "benchmarks/ad2/reference.py", "benchmarks/ad2/run.py"]
    digests = {s: digest((ROOT/s).read_bytes()) for s in sources}
    cpu = platform.processor()
    if sys.platform == "darwin":
        cpu = subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
    with tempfile.TemporaryDirectory() as td:
        lib, compile_time = compile_adapter(Path(td), local)
        start = time.perf_counter()
        cells, changes = ref.refined(False)
        shear, shear_changes = ref.refined(True)
        inputs = ref.tracers([ref.plane(ref.N,*mode) for mode in ref.MODES])
        meta = dict(cpu=cpu, os=platform.platform(), numpy=np.__version__, python=platform.python_version(),
                    compiler=subprocess.check_output(["cc", "--version"], text=True).splitlines()[0],
                    flags=ad2.FLAGS, source=URL, upstream_sha256=SHA, hashes=digests,
                    compile_seconds=compile_time, reference_seconds=time.perf_counter()-start,
                    reference_max_change=max(changes+shear_changes), threads=1, seed=SEED)
        print("Prepared", meta, flush=True)
        warm = measure(lib, inputs, cells, False, 0)
        print("Warmup", [m["max_error"] for m in warm["methods"].values()], flush=True)
        rows = []
        for i in range(50):
            rows.append(measure(lib, inputs, cells, False, i))
            print(i+1, {k:round(v["ns"]/1e6,2) for k,v in rows[-1]["methods"].items()}, flush=True)
        secondary = measure(lib, inputs, shear, True, 0)
        stats = summarize(rows, secondary)
    if digests != {s: digest((ROOT/s).read_bytes()) for s in sources}:
        raise RuntimeError("source changed during the experiment")
    with path.open("x") as f:
        json.dump(dict(metadata=meta, batches=rows, shear=secondary, summary=stats), f,
                  indent=2, allow_nan=False)
        f.write("\n")
    print(json.dumps(stats, indent=2))
    return 0 if stats["eligible"] else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="local pinned source file, otherwise download")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("use a new output filename")
    sys.exit(run(args.source, args.out))
