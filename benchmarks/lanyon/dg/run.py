#!/usr/bin/env python3
"""Verify and time the pinned Lanyon DG components and the native CK DG solver."""

import argparse
import ctypes as c
import hashlib
import json
import os
from pathlib import Path
import platform
import random
import shlex
import statistics
import subprocess
import tempfile
import urllib.request

import numpy as np


HERE = Path(__file__).resolve().parent
SOLVER = HERE.parents[2] / "solver"
PIN = "71d2724e9d5bee03913a5a0fd151255f0478feed"
DIGESTS = {
    1: "687dfb4b9e4714e272ef33f5c29a5892c1e4e6554b1117f2004a43b44dac04ec",
    2: "2ed811104e8d255f4d96cdc493a531c72ff8613850aadb8f27f566b559f4bde3",
}
FLAGS = ["-std=c11", "-O3", "-fPIC", "-ffp-contract=off", "-fno-fast-math"]
PAIRS = 20
REPEATS = 100
SEED = 641983
CASES = ((1, 32), (2, 32), (2, 12))
GAUSS_X0 = 0.25
GAUSS_SIGMA = 0.06
GAUSS_L2_LIMITS = {(1, 32): 0.12, (2, 32): 0.01, (2, 12): 0.12}
PTR = c.POINTER(c.c_double)


class Config(c.Structure):
    _fields_ = [
        ("cells", c.c_size_t), ("degree", c.c_uint), ("cell_width", c.c_double),
        ("speed", c.c_double), ("dt", c.c_double), ("steps", c.c_size_t),
    ]


SOLVE = c.CFUNCTYPE(c.c_int, c.POINTER(Config), PTR, PTR, PTR, c.c_size_t)


def build(build_dir, source_dir):
    cc = shlex.split(os.environ.get("CC", "cc"))
    common = [*cc, *FLAGS, "-I", str(SOLVER), "-Wall", "-Wextra", "-Werror"]
    objects = []
    for src in (SOLVER / "dg1.c", HERE / "timer.c"):
        obj = build_dir / (src.stem + ".o")
        subprocess.run([*common, "-D_POSIX_C_SOURCE=200809L", "-c", str(src), "-o", str(obj)], check=True)
        objects.append(obj)
    for degree, digest in DIGESTS.items():
        folder = build_dir / f"p{degree}"
        folder.mkdir()
        name = f"linear_advection_1d_dg_p{degree}.c"
        if source_dir is not None:
            data = (source_dir / name).read_bytes()
        else:
            url = f"https://raw.githubusercontent.com/lanyonai/AdvectionDiffusion/{PIN}/implementations/{name}"
            with urllib.request.urlopen(url, timeout=30) as response:
                data = response.read()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError(f"Pinned upstream digest differs for {name}")
        (folder / "upstream.c").write_bytes(data)
        obj = folder / "adapter.o"
        subprocess.run([
            *common, "-Wno-unused-function", "-Wno-unused-variable", "-Wno-unused-parameter",
            "-Wno-strict-prototypes", f"-DDG_DEGREE={degree}", "-I", str(folder),
            "-c", str(HERE / "adapter.c"), "-o", str(obj),
        ], check=True)
        objects.append(obj)
    library = build_dir / "dg1.so"
    subprocess.run([*cc, "-shared", *map(str, objects), "-lm", "-o", str(library)], check=True)
    version = subprocess.check_output([*cc, "--version"], text=True).splitlines()[0]
    return c.CDLL(str(library)), version


def ptr(array):
    return array.ctypes.data_as(PTR)


def basis(nodes, degree):
    return np.polynomial.legendre.legvander(nodes, degree)


def sample_positions(cells, nodes):
    return (np.arange(cells)[:, None] + 0.5 * (1.0 + nodes)) / cells


def gaussian(x, time=0.0, speed=1.0):
    delta = (x - GAUSS_X0 - speed * time + 0.5) % 1.0 - 0.5
    return sum(np.exp(-0.5 * ((delta + shift) / GAUSS_SIGMA) ** 2) for shift in (-1, 0, 1))


def project(degree, cells, profile):
    nodes, weights = np.polynomial.legendre.leggauss(24)
    values = profile(sample_positions(cells, nodes))
    return (values * weights) @ basis(nodes, degree) * (np.arange(degree + 1) + 0.5)


def gauges(state, time, mass0, speed=1.0):
    cells, modes = state.shape
    degree = modes - 1
    nodes, weights = np.polynomial.legendre.leggauss(24)
    exact = gaussian(sample_positions(cells, nodes), time, speed)
    residual = state @ basis(nodes, degree).T - exact
    rel_l2 = np.sqrt(np.sum(weights * residual ** 2) / np.sum(weights * exact ** 2))
    samples = np.linspace(-1.0, 1.0, 129)
    values = state @ basis(samples, degree).T
    sample_exact = gaussian(sample_positions(cells, samples), time, speed)
    return {
        "relative_l2": float(rel_l2),
        "sampled_linf": float(np.max(np.abs(values - sample_exact))),
        "relative_mass_drift": float(abs(state[:, 0].mean() - mass0) / abs(mass0)),
        "sampled_peak": float(np.max(values)),
        "sampled_min": float(np.min(values)),
    }


def solve(method, config, initial, output, scratch):
    status = method(config, ptr(initial), ptr(output), ptr(scratch), scratch.size)
    if status != 0 or not np.isfinite(output).all():
        raise RuntimeError(f"Invalid solve output (status {status})")


def config_for(degree, cells, speed=1.0):
    # Ten equal steps per cell per circuit. The step count also gives exact
    # half-circuit sample indices for every test grid.
    return Config(cells, degree, 1.0 / cells, speed, 1.0 / (10 * cells * abs(speed)), 20 * cells)


def validate_api(lib, methods):
    workspace_length = lib.ck_dg1_workspace_values
    workspace_length.argtypes = (c.c_size_t, c.c_uint)
    workspace_length.restype = c.c_size_t
    if workspace_length(4, 2) != 48 or workspace_length(1, 1) != 0 or workspace_length(4, 0) != 0:
        raise AssertionError("Workspace size or grid validation failed")
    native = methods["ck"]
    rng = np.random.default_rng(SEED)
    for degree in (1, 2):
        config = config_for(degree, 7)
        initial = rng.normal(size=(7, degree + 1))
        scratch = np.empty(4 * initial.size)
        output = np.empty_like(initial)
        upstream = np.empty_like(initial)
        # Use non-periodic-looking modal data with both velocity signs.
        for speed in (1.0, -1.0, 0.625, -0.625):
            config = config_for(degree, 7, speed)
            config.steps = 1
            solve(native, config, initial, output, scratch)
            solve(methods[f"p{degree}"], config, initial, upstream, scratch)
            np.testing.assert_allclose(output, upstream, rtol=2e-14, atol=2e-14)
            np.testing.assert_allclose(output[:, 0].sum(), initial[:, 0].sum(), atol=1e-13, rtol=0)

        conf_positive = config_for(degree, 7)
        conf_negative = config_for(degree, 7, -1.0)
        mirrored = initial[::-1].copy()
        mirrored[:, 1] *= -1.0
        solve(native, conf_positive, mirrored, output, scratch)
        solve(native, conf_negative, initial, upstream, scratch)
        reflected_out = output[::-1].copy()
        reflected_out[:, 1] *= -1.0
        np.testing.assert_allclose(upstream, reflected_out, rtol=2e-14, atol=2e-14)
        solve(native, conf_positive, mirrored, mirrored, scratch)
        np.testing.assert_array_equal(mirrored, output)

        config = config_for(degree, 7)
        constant = np.zeros_like(initial)
        constant[:, 0] = 0.75
        for name in ("ck", f"p{degree}"):
            solve(methods[name], config, constant, output, scratch)
            np.testing.assert_allclose(output, constant, rtol=0, atol=3e-14)

        output.fill(-3.0)
        invalid = native(config, ptr(initial), ptr(output), ptr(scratch), scratch.size - 1)
        config.dt = 0.2
        cfl = native(config, ptr(initial), ptr(output), ptr(scratch), scratch.size)
        config.dt = 1.0 / 70
        if invalid != 1 or cfl != 1 or not (output == -3.0).all():
            raise AssertionError("An invalid solve wrote to output or returned the wrong status")
        config.speed = 0.0
        solve(native, config, initial, output, scratch)
        np.testing.assert_array_equal(output, initial)
        initial[0, 0] = np.nan
        if native(config, ptr(initial), ptr(output), ptr(scratch), scratch.size) != 2:
            raise AssertionError("Nonfinite initial condition was accepted")


def check_gaussian(methods, degree, cells):
    initial = project(degree, cells, gaussian)
    scratch = np.empty(4 * initial.size)
    state = {name: initial.copy() for name in methods}
    config = config_for(degree, cells)
    times = (0.0, 0.5, 1.0, 2.0) if degree == 1 else (0.0, 0.5, 1.0, 1.5, 2.0)
    snapshots = []
    previous = 0.0
    for time in times:
        config.steps = round((time - previous) * 10 * cells)
        previous = time
        stats = {"time": time, "steps_from_previous": config.steps}
        for name, method in methods.items():
            solve(method, config, state[name], state[name], scratch)
            stats[name] = gauges(state[name], time, initial[:, 0].mean())
            if (stats[name]["relative_l2"] > GAUSS_L2_LIMITS[(degree, cells)] or
                    stats[name]["relative_mass_drift"] > 1e-12):
                raise AssertionError(f"Analytic check failed for p{degree}, {cells} cells, {name}: {stats}")
        delta = float(np.max(np.abs(state["ck"] - state["lanyon_components"])))
        if not delta <= 2e-13:
            raise AssertionError(f"Pinned component and native modal outputs differ by {delta}")
        stats["modal_max_pair_difference"] = delta
        snapshots.append(stats)
    return initial, state, snapshots


def time_pair_blocks(timer, methods, config, initial, final, pair_count, repeats, rng):
    order = [False, True] * (pair_count // 2)
    rng.shuffle(order)
    x = np.empty_like(initial)
    scratch = np.empty(4 * initial.size)
    records = []
    for reverse in order:
        names = list(methods)
        if reverse:
            names.reverse()
        record = {"first": names[0]}
        for name in names:
            x.fill(np.nan)
            duration = timer(methods[name], config, ptr(initial), ptr(x), ptr(scratch), scratch.size, repeats)
            if duration <= 0.0:
                raise RuntimeError(f"Timing call failed for {name}")
            np.testing.assert_array_equal(x, final[name])
            record[name + "_s"] = float(duration)
        record["lanyon_over_ck"] = record["lanyon_components_s"] / record["ck_s"]
        records.append(record)
    return records


def timing_summary(records):
    ratio = [pair["lanyon_over_ck"] for pair in records]
    return {
        "ck_us": 1e6 * statistics.median(pair["ck_s"] for pair in records),
        "lanyon_components_us": 1e6 * statistics.median(pair["lanyon_components_s"] for pair in records),
        "median_paired_ratio": statistics.median(ratio),
        "pair_ratio_range": [min(ratio), max(ratio)],
        "paired_ratio_by_first": {
            name: statistics.median(pair["lanyon_over_ck"] for pair in records if pair["first"] == name)
            for name in ("ck", "lanyon_components")
        },
    }


def run(args, build_dir):
    lib, compiler = build(build_dir, args.source_dir)
    methods = {
        "ck": SOLVE(("ck_dg1_solve", lib)),
        "p1": SOLVE(("lanyon_dg1_p1_solve", lib)),
        "p2": SOLVE(("lanyon_dg1_p2_solve", lib)),
    }
    timer = lib.dg1_measure
    timer.argtypes = (SOLVE, c.POINTER(Config), PTR, PTR, PTR, c.c_size_t, c.c_size_t)
    timer.restype = c.c_double
    validate_api(lib, methods)
    result = {
        "scope": "native CK and pinned Lanyon DG components in a shared periodic SSPRK(3,3) driver",
        "upstream_pin": PIN,
        "upstream_sha256_by_degree": DIGESTS,
        "platform": platform.platform(),
        "cpu": (subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
                if platform.system() == "Darwin" else platform.processor()),
        "compiler": compiler,
        "compiler_flags": FLAGS,
        "numpy": np.__version__,
        "domain": [0.0, 1.0],
        "gaussian_center": GAUSS_X0,
        "gaussian_sigma_plot_estimate": GAUSS_SIGMA,
        "speed": 1.0,
        "target_courant": 0.1,
        "pairs_per_case": 0 if args.check_only else args.pairs,
        "measured_solves_per_block": 0 if args.check_only else args.repeats,
        "seed": SEED,
        "cases": [],
    }
    rng = random.Random(SEED)
    for degree, cells in CASES:
        pair = {"ck": methods["ck"], "lanyon_components": methods[f"p{degree}"]}
        initial, final, snapshots = check_gaussian(pair, degree, cells)
        config = config_for(degree, cells)
        case = {
            "degree": degree, "cells": cells, "dt": config.dt, "steps": config.steps,
            "snapshots": snapshots,
        }
        if not args.check_only:
            records = time_pair_blocks(timer, pair, config, initial, final, args.pairs, args.repeats, rng)
            case["timing"] = timing_summary(records)
            case["raw_pairs"] = records
        result["cases"].append(case)
    p1_fine, p2_fine, p2_coarse = (case["snapshots"][-1] for case in result["cases"])
    for method in ("ck", "lanyon_components"):
        fine_error = p2_fine[method]["relative_l2"]
        if not fine_error < min(p1_fine[method]["relative_l2"], p2_coarse[method]["relative_l2"]) / 5:
            raise AssertionError(f"Expected a smaller p2 error on the fine grid for {method}")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, help="Use local copies of the two pinned C files")
    parser.add_argument("--check-only", action="store_true", help="Run checks without timing")
    parser.add_argument("--pairs", type=int, default=PAIRS, help="Even number of pairs per case")
    parser.add_argument("--repeats", type=int, default=REPEATS, help="Solves in a timed block per method")
    parser.add_argument("--output", type=Path, help="Write JSON to a new file")
    args = parser.parse_args()
    if args.pairs < 2 or args.pairs % 2 or args.repeats < 1:
        parser.error("Use a positive even pair count and a positive repeat count")
    with tempfile.TemporaryDirectory(prefix="ck-lanyon-dg-") as build_dir:
        result = run(args, Path(build_dir))
    if args.output:
        with args.output.open("x") as handle:
            json.dump(result, handle, indent=2, allow_nan=False)
            handle.write("\n")
    for case in result["cases"]:
        final = case["snapshots"][-1]
        print(f"p{case['degree']} {case['cells']} cells: relative L2 {final['ck']['relative_l2']:.6g}, "
              f"max modal difference at t=2 {final['modal_max_pair_difference']:.3g}")
        if "timing" in case:
            print(json.dumps(case["timing"]))


if __name__ == "__main__":
    main()
