#!/usr/bin/env python3
"""Verify and time the fully discrete scalar wave update."""
import argparse
import ctypes as ct
from dataclasses import asdict
import json
import math
import os
from pathlib import Path
import platform
import shlex
import statistics
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent / "fv"))
from run import (Case, DIGESTS, Info, METHODS, PIN, PDouble, TOL, URL, buffer, check,
                 digest, error_metrics, exact, tv)

SOURCE = "linear_advection_1d.c"
FLAGS = ["-std=c11", "-pedantic", "-Wall", "-Wextra", "-Werror", "-O3", "-ffp-contract=off",
         "-fno-fast-math", "-flto", "-fPIC"]
PULSE = Case("flat_top_64", 64, 2.0, 0.0, "pulse", 0.055, 0.45)
SYSTEMS = [PULSE] + [
    Case(f"sine_{label}", 67, 0.37, 0.0, "sine", 0.02, 0.06,
         length=1.3, velocity=speed, periods=1)
    for label, speed in (("positive", 0.73), ("negative", -0.73), ("zero", 0.0))
]


class Config(ct.Structure):
    _fields_ = [("cells", ct.c_size_t), ("length", ct.c_double), ("velocity", ct.c_double),
                ("final_time", ct.c_double), ("cfl", ct.c_double)]


def compile_library(directory, source_dir, compiler, library, sources, digests):
    for file, expected in digests.items():
        if source_dir:
            data = (source_dir / file).read_bytes()
        else:
            with urlopen(URL + file, timeout=30) as response:
                data = response.read()
        check(digest(data) == expected, f"{file} SHA-256 mismatch")
        (directory / file).write_bytes(data)
    output = directory / (library + ".so")
    link = "-dynamiclib" if platform.system() == "Darwin" else "-shared"
    subprocess.run([*compiler, *FLAGS, link, "-I", str(ROOT / "solver"),
                    "-isystem", str(directory), *map(str, sources), "-lm", "-o", str(output)],
                   check=True)
    return ct.CDLL(str(output))


def setup(lib, prefix, cfgtype):
    lib.compare_create.argtypes = [ct.c_int, ct.POINTER(cfgtype), ct.POINTER(ct.c_void_p)]
    lib.compare_create.restype = ct.c_int
    plan_info = getattr(lib, prefix + "_plan_info")
    destroy = getattr(lib, prefix + "_plan_destroy")
    solve = getattr(lib, prefix + "_solve")
    plan_info.argtypes, plan_info.restype = [ct.c_void_p], Info
    destroy.argtypes, destroy.restype = [ct.c_void_p], None
    solve.argtypes, solve.restype = [ct.c_void_p, PDouble, PDouble], ct.c_int
    lib.compare_sample.argtypes = [ct.c_int, ct.c_int, ct.c_size_t, ct.POINTER(cfgtype), PDouble,
                                   PDouble, PDouble, PDouble, PDouble, ct.POINTER(ct.c_uint64)]
    lib.compare_sample.restype = ct.c_int


def config(case):
    return Config(case.cells, case.length, case.velocity, case.final_time, case.cfl)


def plan_create(lib, method, config):
    plan = ct.c_void_p()
    check(lib.compare_create(method, ct.byref(config), ct.byref(plan)) == 0, "Plan creation failed")
    return plan


def evaluate(lib, method, case, initial=None, inspect=False):
    cfg = config(case)
    p = plan_create(lib, method, cfg)
    info = lib.ck_wave1_plan_info(p)
    init = buffer(exact(case, 0.0) if initial is None else initial)
    out = buffer([math.nan] * case.cells)
    try:
        check(lib.ck_wave1_solve(p, init, out) == 0, "Solve failed")
        metrics = error_metrics(out, exact(case, case.final_time), info.dx, case.length)
        metrics.update(steps=info.steps, dt=info.dt, peak=max(out), samples=list(out),
                       advection_cfl=abs(case.velocity) * (info.dt / info.dx),
                       initial_tv=tv(init), final_tv=tv(out))
        if case.profile == "sine":
            k = math.tau * case.periods / case.length
            phase = math.atan2(
                -math.fsum(q * math.cos(k * (i + 0.5) * info.dx) for i, q in enumerate(out)),
                math.fsum(q * math.sin(k * (i + 0.5) * info.dx) for i, q in enumerate(out)))
            metrics["phase_error_rad"] = math.remainder(
                phase - k * case.velocity * case.final_time, math.tau)
        if inspect:
            previous, mass, lower, upper = tv(init), math.fsum(init), min(init), max(init)
            max_rise = max_drift = max_excess = 0.0
            for step in range(info.steps):
                check(lib.ck_wave1_step(p, init, init) == 0, "Step failed")
                current = tv(init)
                max_rise = max(max_rise, current - previous)
                max_drift = max(max_drift, abs(math.fsum(init) - mass) * info.dx)
                max_excess = max(max_excess, lower - min(init), max(init) - upper)
                check(current <= previous + TOL, f"{case.name} step {step + 1} increased TV")
                previous = current
            check(max_drift <= TOL and max_excess <= TOL, "Mass or bounds check failed")
            check(list(init) == list(out), "Step and full solve differ")
            metrics.update(checked_steps=info.steps, max_tv_rise=max_rise,
                           max_mass_drift=max_drift, max_box_excess=max_excess)
        return metrics
    finally:
        lib.ck_wave1_plan_destroy(p)


def check_stencil(lib):
    q = [-0.23, 0.31, 0.76, 0.8, 0.8, 0.11, -0.12]

    def minmod(a, b):
        if a > 0 and b > 0:
            return min(a, b)
        if a < 0 and b < 0:
            return max(a, b)
        return 0.0

    results = {}
    for method, name in enumerate(METHODS):
        differences = []
        for a in (-0.73, 0.0, 0.73):
            for target in (0.2, 0.65, 0.9, 0.98):
                n = len(q)
                p = plan_create(lib, method, Config(n, 1.9, a, 2.7, target))
                info = lib.ck_wave1_plan_info(p)
                scale = info.dt / info.dx
                c = (1 - abs(a) * scale) * 0.5
                try:
                    slopes = [minmod(q[i]-q[i-1], q[(i+1) % n]-q[i]) for i in range(n)]
                    f = [a*(q[i] + c*slopes[i] if a >= 0 else
                            q[(i+1) % n] - c*slopes[(i+1) % n]) for i in range(n)]
                    want = [q[i] - scale * (f[i] - f[i-1]) for i in range(n)]
                    out = buffer([math.nan] * n)
                    check(lib.ck_wave1_step(p, buffer(q), out) == 0, "Stencil call failed")
                    differences.append(max(abs(x-y) for x, y in zip(want, out)))
                    before = list(out)
                    check(lib.ck_wave1_step(p, buffer([math.inf] * n), out) == 3 and
                          list(out) == before, "Nonfinite input must leave output unmodified")
                finally:
                    lib.ck_wave1_plan_destroy(p)
        results[name] = max(differences)
        check(results[name] <= 2e-15, "Independent flux form disagrees")
    return results


def time_pair(lib, cfg, inputs, expected, rounds, pairs):
    output = [buffer([math.nan] * len(inputs[0])) for _ in range(2)]
    samples = {"fresh": [], "reuse": []}
    for trial in range(rounds + 2):
        for reuse in (trial % 2, 1 - trial % 2):
            first = (trial % 2) ^ reuse
            order = (first, 1 - first)
            row = {"round": trial - 2, "method_order": [METHODS[i] for i in order]}
            for method in order:
                duration = ct.c_uint64()
                for field in output:
                    field[0] = math.nan
                status = lib.compare_sample(method, reuse, pairs, ct.byref(cfg), *inputs,
                                            *output, ct.byref(duration))
                check(status == 0 and [list(q) for q in output] == expected[method],
                      "Timed solve failed or returned a different result")
                row[METHODS[method] + "_ns"] = duration.value
            if trial >= 2:
                samples["reuse" if reuse else "fresh"].append(row)
    return {
        mode: {
            "samples": rows,
            "median_ns_per_solve": {
                name: statistics.median(row[name + "_ns"] / (2 * pairs) for row in rows)
                for name in METHODS
            },
            "paired_median_adapter_over_ck": statistics.median(
                row["lanyon_adapter_ns"] / row["ck_ns"] for row in rows),
        }
        for mode, rows in samples.items()
    }


def metadata(compiler, rounds, pairs):
    return {"platform": platform.platform(),
            "cpu": subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"],
                                           text=True).strip() if platform.system() == "Darwin"
            else platform.processor(),
            "compiler": subprocess.check_output([*compiler, "--version"], text=True).strip(),
            "flags": FLAGS, "upstream_pin": PIN, "rounds": rounds, "pairs_per_sample": pairs}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--rounds", type=int, default=20)
    parser.add_argument("--pairs", type=int, default=40)
    args = parser.parse_args()
    if args.rounds < 2 or args.rounds % 2 or args.pairs < 1:
        parser.error("Use a positive even --rounds and a positive --pairs")
    cc = shlex.split(os.environ.get("CC", "cc"))
    files = sorted([*HERE.glob("*.c"), *ROOT.glob("solver/wave1*"),
                    Path(__file__).resolve(), HERE.parent / "fv/run.py"])
    hashes = {str(p.relative_to(ROOT)): digest(p.read_bytes()) for p in files}
    report, convergence = {}, {}
    with TemporaryDirectory(prefix="ck-wave1-") as tmp:
        src = [ROOT / "solver/wave1.c", HERE / "adapter.c", HERE / "lanyon_wave.c"]
        lib = compile_library(Path(tmp), args.source_dir, cc, "wave1", src, {SOURCE: DIGESTS[SOURCE]})
        setup(lib, "ck_wave1", Config)
        lib.ck_wave1_step.argtypes = [ct.c_void_p, PDouble, PDouble]
        lib.ck_wave1_step.restype = ct.c_int
        stencils = check_stencil(lib)
        for case in SYSTEMS:
            values = {name: evaluate(lib, method, case, inspect=True)
                      for method, name in enumerate(METHODS)}
            ck, adapter = (values[k] for k in METHODS)
            delta = max(abs(a-b) for a, b in zip(ck["samples"], adapter["samples"]))
            check(delta <= TOL, f"{case.name} adapter difference {delta}")
            for name, result in values.items():
                check(result["l1"] <= case.l1_limit and result["linf"] <= case.linf_limit,
                      f"{case.name}/{name} accuracy check failed")
                if case.profile == "sine":
                    check(abs(result["phase_error_rad"]) < 0.005, "Incorrect arrival phase")
                else:
                    check(0.89 < result["advection_cfl"] < 0.90, "Pulse CFL must be nondegenerate")
                    check(result["peak"] > 0.995, "Insufficient flat-top height")
            report[case.name] = {"case": asdict(case), **values, "max_ck_adapter_delta": delta,
                                 "exact_final": exact(case, case.final_time)}
        for label, speed in (("positive", 0.73), ("negative", -0.73)):
            convergence[label] = {}
            for method, name in enumerate(METHODS):
                rows = []
                for n in (32, 64, 128, 256):
                    case = Case(label, n, 0.37, 0.0, "sine", 0, 0, velocity=speed, periods=1)
                    m = evaluate(lib, method, case)
                    order = math.log2(rows[-1]["l1"] / m["l1"]) if rows else None
                    rows.append({"cells": n, "steps": m["steps"], "l1": m["l1"],
                                 "phase_error_rad": m["phase_error_rad"], "observed_l1_order": order})
                check(min(row["observed_l1_order"] for row in rows[1:]) > 1.65, "Convergence too low")
                convergence[label][name] = rows
        q = exact(PULSE, 0.0)
        second = [0.2 + 0.53 * q[(i+3) % len(q)] for i in range(len(q))]
        warm = [0.37 - 0.18 * x for x in q]
        expected = [[evaluate(lib, i, PULSE, x)["samples"] for x in (q, second)] for i in (0, 1)]
        check(all(max(abs(a-b) for a, b in zip(x, y)) <= TOL
                  for x, y in zip(*expected)), "Timing inputs disagree across methods")
        timing = time_pair(lib, config(PULSE), [buffer(x) for x in (q, second, warm)],
                           expected, args.rounds, args.pairs)
    check(hashes == {str(p.relative_to(ROOT)): digest(p.read_bytes()) for p in files},
          "Local source changed during run")
    summary = {**metadata(cc, args.rounds, args.pairs), "upstream_file_sha256": DIGESTS[SOURCE],
               "local_sources_sha256": hashes, "tolerance": TOL, "cases": report,
               "max_stencil_oracle_differences": stencils, "smooth_convergence": convergence,
               "timings": timing}
    for name, result in report.items():
        print(name, {k: result["ck"][k] for k in (
            "steps", "advection_cfl", "peak", "l1", "linf", "max_tv_rise")})
    for mode, result in timing.items():
        print(mode, result["median_ns_per_solve"], result["paired_median_adapter_over_ck"])
    if args.out:
        args.out.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
