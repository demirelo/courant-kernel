#!/usr/bin/env python3
"""Check 2D DG rotation, probe pinned Lanyon volumes, and time the equivalent face components."""

import argparse
import ctypes as c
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
import tempfile
import urllib.request

import numpy as np


HERE = Path(__file__).resolve().parent
SOLVER = HERE.parents[2] / "solver"
PIN = "71d2724e9d5bee03913a5a0fd151255f0478feed"
SOURCE = "linear_advection_2d_dg_p2.c"
DIGEST = "a3351e8ef33680985f6ce38052f72d413aacf50aa358f26ad74829fc150f9be6"
FLAGS = ("-std=c11", "-O3", "-flto", "-fPIC", "-ffp-contract=off", "-fno-fast-math")
SEED = 921486
SWEEP_BYTES = 128 * 1024 * 1024
PTR = c.POINTER(c.c_double)
U64PTR = c.POINTER(c.c_uint64)


class Config(c.Structure):
    _fields_ = [("side", c.c_size_t), ("dt", c.c_double), ("steps", c.c_size_t)]


SOLVE = c.CFUNCTYPE(c.c_int, c.POINTER(Config), PTR, PTR, PTR, c.c_size_t)


def build(folder, source):
    if source is None:
        url = f"https://raw.githubusercontent.com/lanyonai/AdvectionDiffusion/{PIN}/implementations/{SOURCE}"
        with urllib.request.urlopen(url, timeout=30) as response:
            upstream = response.read()
    else:
        upstream = source.read_bytes()
    if hashlib.sha256(upstream).hexdigest() != DIGEST:
        raise ValueError("Local or downloaded source differs from the pinned Lanyon C file")
    (folder / "upstream.c").write_bytes(upstream)
    cc = shlex.split(os.environ.get("CC", "cc"))
    common = [*cc, *FLAGS, "-I", str(SOLVER), "-I", str(folder), "-Wall", "-Wextra", "-Werror"]
    objects = []
    for source in (SOLVER / "dg2.c", HERE / "adapter.c", HERE / "timer.c"):
        obj = folder / (source.stem + ".o")
        extra = ["-D_POSIX_C_SOURCE=200809L"]
        if source.name == "adapter.c":
            extra += ["-Wno-unused-function", "-Wno-unused-variable", "-Wno-unused-parameter",
                      "-Wno-strict-prototypes"]
        subprocess.run([*common, *extra, "-c", str(source), "-o", str(obj)], check=True)
        objects.append(obj)
    library = folder / "dg2.so"
    subprocess.run([*cc, "-flto", "-shared", *map(str, objects), "-lm", "-o", str(library)], check=True)
    compiler = subprocess.check_output([*cc, "--version"], text=True).splitlines()[0]
    return c.CDLL(str(library)), compiler


def ptr(array):
    return array.ctypes.data_as(PTR)


def center(time):
    return 0.5 - 0.25 * math.cos(time), 0.5 - 0.25 * math.sin(time)


def positions(side, nodes):
    return (np.arange(side)[:, None] + 0.5 * (1.0 + nodes)) / side


def exact(side, radius, time, nodes):
    x0, y0 = center(time)
    coords = positions(side, nodes)
    dx = coords[None, :, None, :] - x0
    dy = coords[:, None, :, None] - y0
    radial = np.minimum(np.hypot(dx, dy) / radius, 1.0)
    return 0.25 * (1.0 + np.cos(np.pi * radial))


def legendre(nodes):
    return np.polynomial.legendre.legvander(nodes, 2)


def project(side, radius, time, order):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    transform = legendre(nodes) * weights[:, None] * np.array([0.5, 1.5, 2.5])
    values = exact(side, radius, time, nodes)
    return np.ascontiguousarray(np.einsum("yxpq,pi,qj->yxij", values, transform, transform, optimize=True))


def reconstruct(field, nodes):
    poly = legendre(nodes)
    return np.einsum("yxij,pi,qj->yxpq", field, poly, poly, optimize=True)


def exact_reference(side, radius, time):
    integration_nodes, integration_weights = np.polynomial.legendre.leggauss(22)
    sample_nodes = np.linspace(-1.0, 1.0, 13)
    return {
        "continuous": exact(side, radius, time, integration_nodes),
        "weights": np.outer(integration_weights, integration_weights),
        "integration_nodes": integration_nodes,
        "projected": project(side, radius, time, 34),
        "sampled": exact(side, radius, time, sample_nodes),
        "sample_nodes": sample_nodes,
    }


def gauges(field, radius, time, mass0, reference):
    side = field.shape[0]
    density = field[:, :, 0, 0]
    mass = float(density.mean())
    exact_mass = radius ** 2 * (math.pi / 4 - 1 / math.pi)
    coords = (np.arange(side) + 0.5) / side
    cx = (density * coords[None, :] + field[:, :, 0, 1] / (6 * side)).mean() / mass
    cy = (density * coords[:, None] + field[:, :, 1, 0] / (6 * side)).mean() / mass
    ex, ey = center(time)
    projected = reference["projected"]
    modal_mass = np.outer(1 / np.arange(1, 6, 2), 1 / np.arange(1, 6, 2))
    delta = field - projected
    rel_modal = np.sqrt(np.sum(modal_mass * delta ** 2) / np.sum(modal_mass * projected ** 2))
    weights = reference["weights"]
    continuous = reference["continuous"]
    residual = reconstruct(field, reference["integration_nodes"]) - continuous
    relative_l2 = np.sqrt(np.sum(weights * residual ** 2) / np.sum(weights * continuous ** 2))
    samples = reconstruct(field, reference["sample_nodes"])
    return {
        "relative_l2": float(relative_l2), "relative_projected_l2": float(rel_modal),
        "sampled_linf": float(np.max(np.abs(samples - reference["sampled"]))),
        "sampled_peak": float(np.max(samples)), "sampled_minimum": float(np.min(samples)),
        "mass": mass, "relative_mass_drift": abs(mass - mass0) / mass0,
        "relative_exact_mass_error": abs(mass - exact_mass) / exact_mass,
        "centroid": [float(cx), float(cy)], "centroid_error": math.hypot(cx - ex, cy - ey),
    }


def config_for(side):
    quarter_steps = math.ceil(math.pi / 2 * side / 0.1)
    return Config(side, math.pi / 2 / quarter_steps, 4 * quarter_steps)


def probe_public_volume(lib):
    raw = lib.lanyon_dg2_raw_volume
    raw.argtypes = (PTR, PTR, PTR, PTR)
    raw.restype = None
    modal_axes = np.eye(9)
    measured = np.empty((2, 9, 9))
    out_x, out_y = np.empty(9), np.empty(9)
    for k, expansion in enumerate(modal_axes):
        raw(ptr(expansion), ptr(expansion), ptr(out_x), ptr(out_y))
        measured[0, :, k] = out_x
        measured[1, :, k] = out_y

    # Reference integrals use independent high-order quadrature and the same
    # unnormalized tensor Legendre basis defined by the pinned Lean and C.
    points, weights = np.polynomial.legendre.leggauss(8)
    basis = legendre(points)
    derivative = np.stack((np.zeros_like(points), np.ones_like(points), 3 * points), axis=-1)
    mass = (basis.T * weights) @ basis
    gradient = (derivative.T * weights) @ basis
    expected = np.array([np.kron(mass, gradient), np.kron(gradient, mass)])
    difference = np.max(np.abs(measured - expected), axis=2)
    rows = [np.flatnonzero(axis > 2e-14).tolist() for axis in difference]
    if rows != [[2, 4, 5, 8], [4, 6, 7, 8]]:
        raise AssertionError(f"Pinned volume probe differs from expected failure: {rows}")
    return {
        "modal_order": "k=3*y_degree+x_degree, zero-based",
        "unit_speed_mismatch_rows": {"x": rows[0], "y": rows[1]},
        "x_from_P1_x_test_P2_x": {"pinned": measured[0, 2, 1], "reference": expected[0, 2, 1]},
        "y_from_P2_x_test_P2_x_P2_y": {"pinned": measured[1, 8, 2], "reference": expected[1, 8, 2]},
        "pinned_matrices": {"x": measured[0].tolist(), "y": measured[1].tolist()},
        "quadrature_matrices": {"x": expected[0].tolist(), "y": expected[1].tolist()},
    }


def solve(method, config, initial, output, scratch):
    status = method(config, ptr(initial), ptr(output), ptr(scratch), scratch.size)
    if status != 0 or not np.isfinite(output).all():
        raise RuntimeError(f"DG solve failed (status {status})")


def check_api(methods, workspace_size):
    if workspace_size(3) != 0 or workspace_size(4) != 42 * 16:
        raise AssertionError("Invalid workspace sizing")
    config = config_for(4)
    config.steps = 2
    sample = np.zeros((4, 4, 3, 3))
    sample[:, :, 0, 0] = 0.75
    scratch = np.empty(workspace_size(4))
    out = np.empty_like(sample)
    for method in methods.values():
        solve(method, config, sample, out, scratch)
        np.testing.assert_allclose(out, sample, atol=3e-14, rtol=0)

    rng = np.random.default_rng(SEED)
    sample = rng.normal(size=sample.shape)
    solve(methods["ck"], config, sample, out, scratch)
    np.testing.assert_allclose(out[:, :, 0, 0].sum(), sample[:, :, 0, 0].sum(), atol=3e-14, rtol=0)
    adapted = sample.copy()
    solve(methods["lanyon_faces"], config, adapted, adapted, scratch)
    np.testing.assert_allclose(out, adapted, atol=2e-14, rtol=2e-14)
    out.fill(-42.0)
    short = methods["ck"](config, ptr(sample), ptr(out), ptr(scratch), scratch.size - 1)
    config.dt = 0.25
    cfl = methods["ck"](config, ptr(sample), ptr(out), ptr(scratch), scratch.size)
    if short != 1 or cfl != 1 or not np.all(out == -42.0):
        raise AssertionError("Invalid input changed output or returned the wrong status")


def check_rotation(side, radius, methods, workspace_size):
    config = config_for(side)
    record = {"side": side, "radius": radius, "steps": config.steps, "dt": config.dt, "snapshots": []}
    config.steps //= 4
    initial = project(side, radius, 0.0, 20)
    mass0 = float(initial[:, :, 0, 0].mean())
    fields = {name: initial.copy() for name in methods}
    scratch = np.empty(workspace_size(side))
    for quarter in range(5):
        time = quarter * math.pi / 2
        reference = exact_reference(side, radius, time)
        snap = {"time": time, "exact_centroid": center(time)}
        for name, method in methods.items():
            if quarter:
                solve(method, config, fields[name], fields[name], scratch)
            snap[name] = gauges(fields[name], radius, time, mass0, reference)
            observed = snap[name]
            if (observed["relative_l2"] > 0.15 or observed["relative_mass_drift"] > 2e-12 or
                    observed["relative_exact_mass_error"] > 3e-6 or observed["centroid_error"] > 0.002):
                raise AssertionError(f"Analytic check failed for side {side}, radius {radius}, {name}: {snap}")
        if len(fields) > 1:
            delta = fields["ck"] - fields["lanyon_faces"]
            snap["modal_max_pair_difference"] = float(np.max(np.abs(delta)))
            if snap["modal_max_pair_difference"] > 5e-12:
                raise AssertionError(f"Paired outputs differ for side {side}, radius {radius}: {snap}")
        record["snapshots"].append(snap)
    return record, initial, fields


def timings(lib, methods, initial, outputs, workspace_size, pairs):
    timer = lib.dg2_measure
    timer.argtypes = (SOLVE, c.POINTER(Config), PTR, PTR, PTR, c.c_size_t, U64PTR, c.c_size_t)
    timer.restype = c.c_double
    config = config_for(initial.shape[0])
    scratch = np.empty(workspace_size(config.side))
    out = np.empty_like(initial)
    sweep = np.zeros(SWEEP_BYTES // 8, dtype=np.uint64)
    sweep += 1  # Commit pages before conditioning any timed solve.
    address = sweep.ctypes.data_as(U64PTR)
    rng = random.Random(SEED)
    order = [(condition, ck_first) for condition in ("warm", "cache_sweep")
             for ck_first in (False, True) for _ in range(pairs // 2)]
    rng.shuffle(order)
    records = []
    for condition, ck_first in order:
        names = list(methods) if ck_first else list(reversed(methods))
        raw = {"condition": condition, "first": names[0]}
        for name in names:
            out.fill(np.nan)
            elapsed = timer(methods[name], config, ptr(initial), ptr(out), ptr(scratch), scratch.size,
                            address, sweep.size if condition == "cache_sweep" else 0)
            if elapsed <= 0:
                raise RuntimeError(f"Invalid timing for {name}")
            np.testing.assert_array_equal(out, outputs[name])
            raw[name + "_s"] = elapsed
        raw["lanyon_faces_over_ck"] = raw["lanyon_faces_s"] / raw["ck_s"]
        records.append(raw)

    summary = {}
    for condition in ("warm", "cache_sweep"):
        group = [record for record in records if record["condition"] == condition]
        ratios = [record["lanyon_faces_over_ck"] for record in group]
        summary[condition] = {
            "ck_ms": 1000 * statistics.median(record["ck_s"] for record in group),
            "lanyon_faces_ms": 1000 * statistics.median(record["lanyon_faces_s"] for record in group),
            "median_paired_ratio": statistics.median(ratios), "pair_ratio_range": [min(ratios), max(ratios)],
            "paired_ratio_by_first": {name: statistics.median(
                record["lanyon_faces_over_ck"] for record in group if record["first"] == name) for name in methods},
        }
    return summary, records


def run(args, folder):
    lib, compiler = build(folder, args.source)
    workspace_size = lib.ck_dg2_workspace_values
    workspace_size.argtypes = (c.c_size_t,)
    workspace_size.restype = c.c_size_t
    methods = {"ck": SOLVE(("ck_dg2_solve", lib)), "lanyon_faces": SOLVE(("lanyon_dg2_faces_solve", lib))}
    check_api(methods, workspace_size)
    volume_probe = probe_public_volume(lib)
    cases = []
    for side, radius in ((16, 0.20), (32, 0.20), (64, 0.20), (32, 0.15)):
        pair = methods if side == 32 else {"ck": methods["ck"]}
        case, initial, final = check_rotation(side, radius, pair, workspace_size)
        cases.append(case)
        if (side, radius) == (32, 0.20):
            timing_data = initial, final
        error = case["snapshots"][-1]["ck"]["relative_l2"]
        print(f"{side} x {side}, radius {radius:.2f}, final relative L2 {error:.7g}", flush=True)
    errors = [case["snapshots"][-1]["ck"]["relative_l2"] for case in cases[:3]]
    orders = [math.log2(coarse / fine) for coarse, fine in zip(errors, errors[1:])]
    if min(orders) < 1.5:
        raise AssertionError(f"Refinement failed: errors={errors}, orders={orders}")
    result = {
        "scope": "native degree-2 DG rotation and pinned Lanyon faces with the same CK volume and time driver",
        "platform": platform.platform(),
        "cpu": (subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
                if platform.system() == "Darwin" else platform.processor()),
        "compiler": compiler, "compiler_flags": FLAGS, "numpy": np.__version__,
        "upstream_pin": PIN, "upstream_sha256": DIGEST, "seed": SEED,
        "public_volume_probe": volume_probe, "cases": cases, "ck_primary_refinement_orders": orders,
    }
    if not args.check_only:
        print(f"Timing {args.pairs} paired solves per cache condition", flush=True)
        summary, records = timings(lib, methods, *timing_data, workspace_size, args.pairs)
        result.update({"timing_side": 32, "timing_radius": 0.20, "sweep_bytes": SWEEP_BYTES,
                       "pairs_per_condition": args.pairs, "timing": summary, "raw_pairs": records})
        print(json.dumps(summary), flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="Use a local copy of the pinned C file")
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--pairs", type=int, default=8, help="Even number of pairs per cache condition")
    parser.add_argument("--output", type=Path, help="Write JSON to a new file")
    args = parser.parse_args()
    if args.pairs < 2 or args.pairs % 2:
        parser.error("Use a positive even pair count")
    with tempfile.TemporaryDirectory(prefix="ck-lanyon-dg2-") as folder:
        result = run(args, Path(folder))
    if args.output:
        with args.output.open("x") as handle:
            json.dump(result, handle, indent=2, allow_nan=False)
            handle.write("\n")


if __name__ == "__main__":
    main()
