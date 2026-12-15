#!/usr/bin/env python3
"""Verify and time the periodic one-dimensional FV solver and Lanyon adapter."""

import argparse
import ctypes as ct
from dataclasses import asdict, dataclass
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import random
import shlex
import statistics
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PIN = "71d2724e9d5bee03913a5a0fd151255f0478feed"
URL = f"https://raw.githubusercontent.com/lanyonai/AdvectionDiffusion/{PIN}/implementations/"
DIGESTS = {
    "linear_advection_1d.c": "40d6a9e706071f94db96916bf9e4a4927fc1b0724bdc5b8e0da52ca240495b43",
    "advection_diffusion_iso_1d.c": "891f525a03e0685c0e4a5e738388ba16267356ce6552ac0cb9d319fe731605e3",
}
FLAGS = ["-std=c11", "-pedantic", "-Wall", "-Wextra", "-Werror", "-O3", "-ffp-contract=off",
         "-fno-fast-math", "-fPIC"]
METHODS = ["ck", "lanyon_adapter"]
TOL = 3e-13
PDouble = ct.POINTER(ct.c_double)


class Config(ct.Structure):
    _fields_ = [("cells", ct.c_size_t), ("length", ct.c_double), ("velocity", ct.c_double),
                ("diffusivity", ct.c_double), ("final_time", ct.c_double), ("cfl", ct.c_double)]


class Info(ct.Structure):
    _fields_ = [("steps", ct.c_size_t), ("dx", ct.c_double), ("dt", ct.c_double)]


@dataclass(frozen=True)
class Case:
    name: str
    cells: int
    final_time: float
    diffusivity: float
    profile: str
    l1_limit: float
    linf_limit: float
    length: float = 1.0
    velocity: float = 1.0
    cfl: float = 0.9
    periods: int = 2

    def config(self):
        return Config(self.cells, self.length, self.velocity, self.diffusivity, self.final_time,
                      self.cfl)


CASES = [
    Case("sine_32", 32, 1.0, 0.01, "sine", 0.07, 0.10),
    Case("sine_64", 64, 1.0, 0.01, "sine", 0.025, 0.04),
    Case("flat_top_64", 64, 2.0, 0.0, "pulse", 0.125, 0.55),
]
EXTRA = [
    Case("negative_velocity", 67, 0.3, 0.0, "pulse", 0.055, 0.45, length=1.7, velocity=-0.8),
    Case("stationary_velocity", 48, 0.25, 0.01, "sine", 0.004, 0.006, velocity=0.0),
    Case("negative_velocity_and_diffusion", 53, 0.37, 0.009, "sine", 0.025, 0.06,
         length=1.3, velocity=-0.73),
]


def check(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def build(directory, source_dir, compiler):
    for file, expected in DIGESTS.items():
        if source_dir is None:
            with urlopen(URL + file, timeout=30) as response:
                data = response.read()
        else:
            data = (source_dir / file).read_bytes()
        check(digest(data) == expected, f"Upstream SHA-256 mismatch for {file}")
        (directory / file).write_bytes(data)
    output = directory / "libfv1.so"
    link = "-dynamiclib" if platform.system() == "Darwin" else "-shared"
    sources = [ROOT / "solver/fv1.c", *(HERE / f for f in (
        "adapter.c", "lanyon_advection.c", "lanyon_advection_diffusion.c"
    ))]
    subprocess.run([*compiler, *FLAGS, link, "-I", str(ROOT / "solver"),
                    "-isystem", str(directory), *map(str, sources), "-lm", "-o", str(output)],
                   check=True)
    lib = ct.CDLL(str(output))
    lib.compare_create.argtypes = [ct.c_int, ct.POINTER(Config), ct.POINTER(ct.c_void_p)]
    lib.compare_create.restype = ct.c_int
    lib.ck_fv1_plan_info.argtypes = [ct.c_void_p]
    lib.ck_fv1_plan_info.restype = Info
    lib.ck_fv1_plan_destroy.argtypes = [ct.c_void_p]
    lib.ck_fv1_plan_destroy.restype = None
    for fn in (lib.ck_fv1_solve, lib.ck_fv1_step):
        fn.argtypes = [ct.c_void_p, PDouble, PDouble]
        fn.restype = ct.c_int
    lib.compare_sample.argtypes = [ct.c_int, ct.c_int, ct.c_size_t, ct.POINTER(Config), PDouble,
                                   PDouble, PDouble, PDouble, PDouble, ct.POINTER(ct.c_uint64)]
    lib.compare_sample.restype = ct.c_int
    return lib


def exact(case, t):
    n, length = case.cells, case.length
    dx = length / n
    shift = (case.velocity * t) % length
    if case.profile == "sine":
        k = math.tau * case.periods / length
        eta = 0.5 * k * dx
        amplitude = math.exp(-case.diffusivity * k * k * t) * math.sin(eta) / eta
        return [amplitude * math.sin(k * ((i + 0.5) * dx - shift)) for i in range(n)]
    low, high = 0.25 * n + shift / dx, 0.5 * n + shift / dx
    return [
        math.fsum(
            max(0.0, min(i + 1, high + lap) - max(i, low + lap))
            for lap in (-n, 0)
        )
        for i in range(n)
    ]


def start(lib, method, cfg):
    plan = ct.c_void_p()
    check(lib.compare_create(method, ct.byref(cfg), ct.byref(plan)) == 0, "Plan creation failed")
    return plan, lib.ck_fv1_plan_info(plan)


def buffer(values):
    return (ct.c_double * len(values))(*values)


def error_metrics(result, expected, dx, length):
    errors = [abs(got - want) for got, want in zip(result, expected)]
    return {"l1": math.fsum(errors) * dx / length,
            "l2": math.sqrt(math.fsum(e * e for e in errors) * dx / length),
            "linf": max(errors)}


def tv(q):
    return math.fsum(abs(q[i] - q[i-1]) for i in range(len(q)))


def evaluate(lib, method, case, initial=None, inspect_steps=True):
    cfg = case.config()
    initial = exact(case, 0.0) if initial is None else initial
    plan, info = start(lib, method, cfg)
    init = buffer(initial)
    result = buffer([math.nan] * case.cells)
    try:
        check(lib.ck_fv1_solve(plan, init, result) == 0, f"Solve failed for {case.name}")
        metrics = error_metrics(result, exact(case, case.final_time), info.dx, case.length)
        metrics.update(samples=list(result), steps=info.steps, dx=info.dx, dt=info.dt,
                       initial_tv=tv(init), final_tv=tv(result),
                       mass_drift=info.dx * (math.fsum(result) - math.fsum(init)),
                       advection_cfl=abs(cfg.velocity) * info.dt / info.dx)
        if inspect_steps:
            q = buffer(initial)
            start_mass = math.fsum(q)
            previous_tv = tv(q)
            previous_energy = math.fsum(x * x for x in q)
            max_tv_rise = max_energy_rise = max_mass_drift = box_violation = 0.0
            lower, upper = min(q), max(q)
            for i in range(info.steps):
                check(lib.ck_fv1_step(plan, q, q) == 0, f"{case.name} step {i+1} failed")
                current_tv = tv(q)
                max_tv_rise = max(max_tv_rise, current_tv - previous_tv)
                check(current_tv <= previous_tv + TOL, f"{case.name} step {i+1} increased TV")
                previous_tv = current_tv
                max_mass_drift = max(max_mass_drift, abs(math.fsum(q) - start_mass) * info.dx)
                box_violation = max(box_violation, lower - min(q), max(q) - upper)
                if case.diffusivity:
                    energy = math.fsum(x * x for x in q)
                    max_energy_rise = max(max_energy_rise, (energy - previous_energy) * info.dx)
                    previous_energy = energy
            check(max_mass_drift <= TOL, f"{case.name} mass drift {max_mass_drift}")
            check(box_violation <= TOL, f"{case.name} bounds violation {box_violation}")
            check(max_energy_rise <= TOL, f"{case.name} energy increase {max_energy_rise}")
            check(list(q) == list(result), "Single-step and full-solve outputs differ")
            metrics.update(checked_steps=info.steps, max_tv_rise=max_tv_rise,
                           max_mass_drift=max_mass_drift, max_box_violation=box_violation,
                           max_energy_rise=max_energy_rise)
    finally:
        lib.ck_fv1_plan_destroy(plan)
    return metrics


def reference_euler(q, cfg, info):
    def slope(a, b):
        if a > 0.0 and b > 0.0:
            return min(a, b)
        if a < 0.0 and b < 0.0:
            return max(a, b)
        return 0.0

    n = len(q)
    s = [slope(q[i] - q[i-1], q[(i+1) % n] - q[i]) for i in range(n)]
    flux = []
    for i in range(n):
        j = (i+1) % n
        a = cfg.velocity
        q_face = q[i] + 0.5 * s[i] if a >= 0.0 else q[j] - 0.5 * s[j]
        flux.append(a * q_face - cfg.diffusivity * ((q[j] - q[i]) / info.dx))
    return [q[i] - (info.dt / info.dx) * (flux[i] - flux[i-1]) for i in range(n)]


def stencil_checks(lib):
    initial = [0.4, 1.1, 1.3, 1.7, 1.3, 0.2, 0.0, -0.1, -0.4, -0.2, 0.3]
    differences = {}
    for method, name in enumerate(METHODS):
        worst = 0.0
        for velocity in (-1.3, 0.0, 0.7):
            for diffusion in (0.0, 0.03):
                cfg = Config(len(initial), 1.7, velocity, diffusion, 0.01, 0.9)
                plan, info = start(lib, method, cfg)
                try:
                    expected = reference_euler(reference_euler(initial, cfg, info), cfg, info)
                    output = buffer([math.nan] * len(initial))
                    check(lib.ck_fv1_step(plan, buffer(initial), output) == 0, "Stencil call failed")
                    difference = max(abs(got - (a + b) / 2)
                                     for got, a, b in zip(output, initial, expected))
                    worst = max(worst, difference)
                    check(difference <= 2e-15, f"{name} disagrees with flux-form oracle")
                    bad_input = list(initial)
                    bad_input[3] = math.nan
                    before = list(output)
                    check(lib.ck_fv1_solve(plan, buffer(bad_input), output) == 3,
                          "Solver must reject a nonfinite input")
                    check(list(output) == before, "Error modified output")
                finally:
                    lib.ck_fv1_plan_destroy(plan)
        differences[name] = worst
    return differences


def convergence(lib):
    result = {}
    for profile, diffusivity in (("advection", 0.0), ("advection_diffusion", 0.01)):
        result[profile] = {}
        for method, name in enumerate(METHODS):
            result[profile][name] = []
            previous = None
            for n in (32, 64, 128, 256):
                case = Case(f"convergence_{n}", n, 0.5, diffusivity, "sine", 0, 0, periods=1)
                metrics = evaluate(lib, method, case, inspect_steps=False)
                order = None if previous is None else math.log2(previous / metrics["l1"])
                result[profile][name].append({
                    "cells": n, "steps": metrics["steps"], "l1": metrics["l1"],
                    "observed_l1_order": order,
                })
                previous = metrics["l1"]
            check(min(row["observed_l1_order"] for row in result[profile][name][1:]) >= 1.7,
                  f"{name} {profile} smooth convergence fell below the L1 order check")
    return result


def variation_stress(lib):
    rng = random.Random(14929)
    initial = [rng.uniform(-1.0, 1.0) for _ in range(23)]
    observed = {}
    for method, name in enumerate(METHODS):
        rise = 0.0
        steps = 0
        for velocity in (-1.2, 0.0, 1.2):
            for diffusivity in (0.0, 0.007):
                case = Case("variation_stress", len(initial), 0.31, diffusivity, "sine",
                            0, 0, velocity=velocity, cfl=0.99)
                report = evaluate(lib, method, case, initial)
                steps += report["checked_steps"]
                rise = max(rise, report["max_tv_rise"])
        observed[name] = {"checked_steps": steps, "max_tv_rise": rise}
    return observed


def time_cases(lib, audits, rounds, pairs):
    data = {}
    for case in CASES:
        cfg = case.config()
        init_data = exact(case, 0.0)
        alt_data = [0.52 + 0.41 * init_data[(i+3) % case.cells] for i in range(case.cells)]
        inputs = [buffer(init_data), buffer(alt_data),
                  buffer([0.08 - 0.15 * v for v in init_data])]
        expected = [
            [audits[case.name][name]["samples"],
             evaluate(lib, method, case, alt_data, inspect_steps=False)["samples"]]
            for method, name in enumerate(METHODS)
        ]
        check(max(abs(a-b) for a, b in zip(expected[0][1], expected[1][1])) <= TOL,
              "Second timing input differs across implementations")
        output = [buffer([math.nan] * case.cells), buffer([math.nan] * case.cells)]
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
                    check(status == 0, "Timed solve failed")
                    check([list(q) for q in output] == expected[method],
                          f"Timing output changed for {case.name}/{METHODS[method]}")
                    row[METHODS[method] + "_ns"] = duration.value
                if trial >= 2:
                    samples["reuse" if reuse else "fresh"].append(row)
        data[case.name] = {}
        for mode, rows in samples.items():
            data[case.name][mode] = {
                "samples": rows,
                "median_ns_per_solve": {
                    name: statistics.median(row[name + "_ns"] / (2 * pairs) for row in rows)
                    for name in METHODS
                },
                "paired_median_adapter_over_ck": statistics.median(
                    row["lanyon_adapter_ns"] / row["ck_ns"] for row in rows
                ),
            }
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, help="Use local digest-checked Lanyon sources")
    parser.add_argument("--out", type=Path, help="Write results and all timing samples to JSON")
    parser.add_argument("--rounds", type=int, default=20, help="Even number of paired rounds")
    parser.add_argument("--pairs", type=int, default=24, help="Two solves per pair")
    args = parser.parse_args()
    if args.rounds < 2 or args.rounds % 2 or args.pairs < 1:
        parser.error("--rounds must be positive and even and --pairs must be positive")
    compiler = shlex.split(os.environ.get("CC", "cc"))
    sources = sorted([*HERE.glob("*.h"), *HERE.glob("*.c"), *ROOT.glob("solver/fv1*"),
                      Path(__file__).resolve()])
    hashes = {str(file.relative_to(ROOT)): digest(file.read_bytes()) for file in sources}
    with TemporaryDirectory(prefix="ck-fv1-") as scratch:
        lib = build(Path(scratch), args.source_dir, compiler)
        stencils = stencil_checks(lib)
        stress = variation_stress(lib)
        audits = {}
        for case in (*CASES, *EXTRA):
            results = {name: evaluate(lib, method, case) for method, name in enumerate(METHODS)}
            delta = max(abs(a-b) for a, b in zip(*(row["samples"] for row in results.values())))
            check(delta <= TOL, f"CK and adapter mismatch for {case.name}: {delta}")
            for name, row in results.items():
                check(row["l1"] <= case.l1_limit and row["linf"] <= case.linf_limit,
                      f"{name}/{case.name} analytic error L1={row['l1']}, Linf={row['linf']}")
            audits[case.name] = dict(asdict(case), **results, max_ck_adapter_delta=delta,
                                     initial=exact(case, 0.0), exact_final=exact(case, case.final_time))
        check(audits["sine_64"]["ck"]["l1"] < audits["sine_32"]["ck"]["l1"],
              "Refining sine grid did not lower the error")
        orders = convergence(lib)
        timings = time_cases(lib, audits, args.rounds, args.pairs)
    check(hashes == {str(file.relative_to(ROOT)): digest(file.read_bytes()) for file in sources},
          "Local source changed during experiment")
    mac_cpu = None
    if platform.system() == "Darwin":
        mac_cpu = subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"],
                                         text=True).strip()
    summary = {
        "platform": platform.platform(), "cpu": mac_cpu or platform.processor(),
        "compiler": subprocess.check_output([*compiler, "--version"], text=True).strip(),
        "flags": FLAGS, "upstream_pin": PIN, "upstream_files_sha256": DIGESTS,
        "local_sources_sha256": hashes, "rounds": args.rounds, "pairs_per_sample": args.pairs,
        "tolerance": TOL, "max_stencil_oracle_differences": stencils, "variation_stress": stress,
        "cases": audits,
        "smooth_convergence": orders, "timings": timings,
    }
    for case in CASES:
        print(f"{case.name}:")
        row = audits[case.name]
        for name in METHODS:
            method = row[name]
            print(f"  {name:16} {method['steps']:3d} steps, L1={method['l1']:.8f}, "
                  f"Linf={method['linf']:.8f}, max TV rise={method['max_tv_rise']:.2g}")
        for mode, timing in timings[case.name].items():
            medians = timing["median_ns_per_solve"]
            print(f"  {mode:7} CK {medians['ck']/1e3:.2f} us, "
                  f"adapter {medians['lanyon_adapter']/1e3:.2f} us, "
                  f"paired ratio {timing['paired_median_adapter_over_ck']:.3f}")
    if args.out:
        args.out.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
