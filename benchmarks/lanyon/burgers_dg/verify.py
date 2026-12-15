"""Verify 1D Burgers DG against entropy solutions and pinned public components."""

import argparse
import ctypes as ct
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import runpy
import subprocess
import sys
import tempfile
from urllib.request import urlopen

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
FV = HERE.parent / "burgers" / "run.py"
FV_REFERENCE = runpy.run_path(str(FV))
PIN = "dd9b081228ea598daa1a097726a84246f94c075d"
URL = f"https://raw.githubusercontent.com/lanyonai/BurgersEquation/{PIN}/implementations"
BLOBS = {
    1: ("279604850f6d7e444c7b10b743bce3b75002f4a7", "ada159f761b6531957894e86e308a40b2fd1f71ea9b5560c3e57aec8f39a3804"),
    2: ("54e5c3d86c55a4b9cba68797a4b1e1d84ae3c09d", "60be5f61dcf3556dd4d169220592e8cd19d6b4097e1d165c357cf35ca9614067"),
}
FLAGS = ("-std=c11", "-O3", "-ffp-contract=off", "-fno-fast-math", "-fPIC")
TOLERANCES = {"mass": 1e-11, "components": 2e-13, "residual": 2e-12,
              "shared_driver_solution": 1e-10, "constant": 1e-13,
              "sine_reference_over_l1_error": 0.01, "pulse_shock_cells": 2,
              "pulse_mean_bound": 1e-10, "sine_p1_order": 1.7, "sine_p2_order": 2.5}
STATUS = ("complete", "invalid", "allocation_failed", "nonfinite_stage", "retry_limit", "step_limit")
PTR = ct.c_void_p


class Config(ct.Structure):
    _fields_ = [("cells", ct.c_size_t), ("degree", ct.c_int), ("periodic", ct.c_int),
                ("limited", ct.c_int), ("final_time", ct.c_double)]


class Stats(ct.Structure):
    _fields_ = [(name, ct.c_size_t) for name in
                ("steps", "retries", "slope_changes", "scalings", "mean_violations",
                 "initial_node_violations", "initial_node_violations_over_tol",
                 "node_violations", "node_violations_over_tol")] + [
        ("failure_stage", ct.c_int)] + [(name, ct.c_double) for name in
        ("time", "maximum_cfl", "maximum_dt_over_dx", "integrated_outflow", "initial_mass", "final_mass",
         "maximum_mass_balance_error", "maximum_mean_violation", "initial_maximum_node_violation",
         "maximum_node_violation")]


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def pointer(array):
    return PTR(array.ctypes.data)


def configure(library):
    for name in ("ck_burgers_dg_solve", "ck_burgers_dg_pin1_solve", "ck_burgers_dg_pin2_solve"):
        fn = getattr(library, name)
        fn.argtypes = [Config, PTR, PTR, ct.POINTER(Stats)]
        fn.restype = ct.c_int
    for name in ("native", "pin1", "pin2"):
        fn = getattr(library, f"ck_burgers_dg_{name}_residual")
        fn.argtypes = [Config, PTR, PTR]
        fn.restype = ct.c_double
    for name in ("pin1", "pin2"):
        fn = getattr(library, f"ck_burgers_dg_{name}_probe")
        fn.argtypes = [PTR, ct.c_double, ct.c_double, PTR]
        fn.restype = None


def build(folder, source_dir, compiler):
    records = []
    commands = []

    def run(*args):
        command = [compiler, *args]
        subprocess.run(command, check=True, cwd=ROOT)
        commands.append([str(arg).replace(str(folder), "$BUILD") for arg in command])

    run(*FLAGS, "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-c", "solver/burgers_dg.c",
        "-o", str(folder / "native.o"))
    for degree, (blob, digest) in BLOBS.items():
        source = f"inviscid_burgers_1d_dg_p{degree}.c"
        if source_dir is None:
            with urlopen(f"{URL}/{source}", timeout=25) as response:
                data = response.read()
        else:
            data = (source_dir / source).read_bytes()
        require(sha256(data) == digest, f"Incorrect SHA-256 for {source}")
        git_data = f"blob {len(data)}\0".encode() + data
        require(hashlib.sha1(git_data).hexdigest() == blob, f"Incorrect Git blob for {source}")
        (folder / source).write_bytes(data)
        records.append({"degree": degree, "url": f"{URL}/{source}", "blob": blob, "sha256": digest})
        run(*FLAGS, f"-DDEGREE={degree}", "-I", "solver", "-I", str(folder),
            "-c", "benchmarks/lanyon/burgers_dg/adapter.c", "-o", str(folder / f"pin{degree}.o"))
    shared = folder / "shared"
    link = "-dynamiclib" if sys.platform == "darwin" else "-shared"
    run(link, str(folder / "native.o"), str(folder / "pin1.o"), str(folder / "pin2.o"),
        "-lm", "-o", str(shared))
    library = ct.CDLL(str(shared))
    configure(library)
    return library, records, commands


def legendre(x):
    return np.stack((np.ones_like(x), x, (3 * x * x - 1) / 2), axis=-1)


def modal_projection(case, n, degree):
    coeff = np.zeros((n, 3))
    if case.periodic:
        nodes, weights = np.polynomial.legendre.leggauss(16)
        x = (np.arange(n)[:, None] + (1 + nodes[None, :]) / 2) / n
        coeff = 0.5 * (np.sin(math.tau * x) * weights) @ legendre(nodes)
    else:
        # Integrate the portion of the pulse that overlaps each cell.
        for j in range(n):
            lo, hi = max(-1, 2 * (n * 0.25 - j) - 1), min(1, 2 * (n * 0.50 - j) - 1)
            if lo < hi:
                coeff[j] = ((hi - lo) / 2, (hi**2 - lo**2) / 4,
                            ((hi**3 - hi) - (lo**3 - lo)) / 4)
    coeff *= (1, 3, 5)
    coeff[:, degree + 1:] = 0
    return np.ascontiguousarray(coeff)


def sine_mean_quadrature(n, time, order):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    turn = 0.5 if math.tau * time <= 1 else math.acos(-1 / (math.tau * time)) / math.tau

    def integrate(left, right, sign):
        x = left + (right - left) * (nodes + 1) / 2
        sample = x if sign > 0 else 1 - x
        lo = np.zeros_like(nodes)
        hi = np.full_like(nodes, turn)
        for _ in range(56):
            mid = (lo + hi) / 2
            advance = mid + time * np.sin(math.tau * mid) < sample
            lo = np.where(advance, mid, lo)
            hi = np.where(advance, hi, mid)
        return sign * (right - left) * 0.5 * float(weights @ np.sin(math.tau * (lo + hi) / 2))

    means = np.zeros(n)
    for j in range(n):
        left, right = j / n, (j + 1) / n
        if left < 0.5:
            means[j] += n * integrate(left, min(right, 0.5), 1)
        if right > 0.5:
            means[j] += n * integrate(max(left, 0.5), right, -1)
    return means


def physical(u):
    return 0.5 * u * u


def flux(left, right):
    return 0.5 * (physical(left) + physical(right) - max(abs(left), abs(right)) * (right - left))


def oracle_volume(q):
    nodes, weights = np.polynomial.legendre.leggauss(8)
    evaluation = q @ legendre(nodes).T
    derivative = np.stack((np.zeros_like(nodes), np.ones_like(nodes), 3 * nodes), axis=1)
    return (physical(evaluation) * weights) @ derivative


def oracle_residual(q, config):
    face_lo, face_hi = (q @ legendre(np.array([-1.0, 1.0])).T).T
    # Assemble one conservative flux at every face, including each boundary.
    boundary_lo = face_hi[-1] if config.periodic else 0
    boundary_hi = face_lo[0] if config.periodic else face_hi[-1]
    left = np.r_[boundary_lo, face_hi]
    right = np.r_[face_lo, boundary_hi]
    faces = np.array([flux(l, r) for l, r in zip(left, right, strict=True)])
    degree = config.degree
    volume = oracle_volume(q)
    tests = legendre(np.array([-1., 1.]))
    residual = (volume + faces[:-1, None] * tests[0] - faces[1:, None] * tests[1]) * (
        config.cells * np.array([1, 3, 5]))
    residual[:, degree + 1:] = 0
    return residual, float(faces[-1] - faces[0])


def max_abs(values):
    return float(np.max(np.abs(values)))


def components(library, check):
    rng = np.random.default_rng(93731)
    results = []
    for degree in (1, 2):
        state = rng.uniform(-1, 1, (128, 3))
        state[:, degree + 1:] = 0
        pairs = rng.uniform(-1, 1, (128, 2))
        pairs[:5] = ((0, 0), (0, -0.5), (0.5, 0), (-0.5, 0.5), (-0.5, -0.5))
        observed = np.empty((len(state), 10))
        func = getattr(library, f"ck_burgers_dg_pin{degree}_probe")
        for q, (left, right), out in zip(state, pairs, observed, strict=True):
            func(pointer(q), left, right, pointer(out))
        f_lf = np.array([flux(left, right) for left, right in pairs])
        f_phys = physical(pairs)
        expected_fluctuation = np.column_stack((f_lf - f_phys[:, 0], f_phys[:, 1] - f_lf))
        expected_trace = state @ legendre(np.array([-1., 1.])).T
        expected_volume = oracle_volume(state)
        expected_volume[:, degree + 1:] = 0
        errors = {
            "raw_physical_flux": max_abs(observed[:, :2] - f_phys),
            "raw_nonzero_face_left_fluctuation": max_abs(observed[1:, 2] - expected_fluctuation[1:, 0]),
            "raw_nonzero_face_right_fluctuation": max_abs(observed[1:, 3] - expected_fluctuation[1:, 1]),
            "raw_modal_trace": max_abs(observed[:, 4:6] - expected_trace),
            "raw_weak_volume_each_mode": np.max(np.abs(observed[:, 6:9] - expected_volume), axis=0).tolist(),
            "guarded_numerical_flux": max_abs(observed[:, 9] - f_lf),
        }
        limit = TOLERANCES["components"]
        check(all(np.max(v) <= limit for v in errors.values()), f"p{degree} raw component agreement")
        check(bool(np.isnan(observed[0, 2:4]).all()) and observed[0, 9] == 0,
              f"p{degree} raw zero behavior and analytic guard")
        results.append({"degree": degree, "cases": len(state), "errors": errors,
                        "zero_face_raw_nonfinite": {"left": bool(not np.isfinite(observed[0, 2])),
                                                    "right": bool(not np.isfinite(observed[0, 3]))},
                        "zero_face_guarded_value": observed[0, 9]})
    return results


def invoke(library, cfg, initial, pinned=False):
    solve = getattr(library, f"ck_burgers_dg_pin{cfg.degree}_solve" if pinned else "ck_burgers_dg_solve")
    output = np.empty_like(initial)
    output.fill(np.nan)
    stats = Stats()
    code = solve(cfg, pointer(initial), pointer(output), ct.byref(stats))
    require(0 <= code < len(STATUS), f"Unknown solver status {code}")
    return output, {"status": STATUS[code], **{key: getattr(stats, key) for key, _ in Stats._fields_}}


def stencil_checks(library, check):
    rng = np.random.default_rng(17499)
    summaries = []
    for degree in (1, 2):
        for periodic in (False, True):
            n = 19
            cfg = Config(n, degree, periodic, False, 0.05)
            summary = {"degree": degree, "periodic": periodic, "random_fields": 32,
                       "native_residual_max": 0., "pinned_residual_max": 0., "outflow_max": 0.}
            for _ in range(summary["random_fields"]):
                q = rng.uniform(-1, 1, (n, 3))
                q[:, degree + 1:] = 0
                expected, outward = oracle_residual(q, cfg)
                for name in ("native", f"pin{degree}"):
                    fn = getattr(library, f"ck_burgers_dg_{name}_residual")
                    rhs = np.empty_like(q)
                    reported = fn(cfg, pointer(q), pointer(rhs))
                    key = "native_residual_max" if name == "native" else "pinned_residual_max"
                    summary[key] = max(summary[key], max_abs(expected - rhs))
                    summary["outflow_max"] = max(summary["outflow_max"], abs(outward - reported),
                                                 abs(float(np.mean(rhs[:, 0])) + reported))
            case = f"p{degree} {'periodic' if periodic else 'open'}"
            check(max(summary[name] for name in ("native_residual_max", "pinned_residual_max",
                                                "outflow_max")) < TOLERANCES["residual"],
                  f"{case} random residual and outward flux")
            if periodic:
                constants = (0., 0.75, -0.125)
            else:
                constants = (0.,)
            summary["constant_solutions"] = []
            for const in constants:
                q = np.zeros((n, 3))
                q[:, 0] = const
                for pinned in (False, True):
                    output, stats = invoke(library, cfg, q, pinned)
                    difference = max_abs(output - q)
                    summary["constant_solutions"].append({"input": const, "pinned": pinned, "max_gap": difference})
                    check(stats["status"] == "complete" and difference <= TOLERANCES["constant"],
                          f"{case} {'pinned' if pinned else 'native'} constant {const}")
            if not periodic:
                q = np.zeros((n, 3))
                q[:, 0] = 0.5
                summary["boundary_mass_exchange"] = []
                for pinned in (False, True):
                    _, stats = invoke(library, cfg, q, pinned)
                    summary["boundary_mass_exchange"].append({"pinned": pinned, **stats})
                    check(stats["status"] == "complete" and stats["integrated_outflow"] > 1e-3 and
                          stats["maximum_mass_balance_error"] <= TOLERANCES["mass"],
                          f"{case} {'pinned' if pinned else 'native'} nonzero boundary mass exchange")
                q[:, 0] = 1e155
                output, stats = invoke(library, cfg, q)
                summary["nonfinite_stage_fixture"] = stats
                check(stats["status"] == "nonfinite_stage" and stats["failure_stage"] == 1 and
                      stats["time"] == 0 and (output == q).all(), f"{case} recorded nonfinite stage")
            summaries.append(summary)
    return summaries


def polynomial_limits(q):
    ends = q @ legendre(np.array([-1.0, 1.0])).T
    interior = np.abs(q[:, 1]) < 3 * np.abs(q[:, 2])
    coeff = q[interior]
    where = -coeff[:, 1] / (3 * coeff[:, 2])
    vertices = np.sum(coeff * legendre(where), axis=1)
    extrema = np.concatenate((ends.ravel(), vertices))
    return float(np.min(extrema)), float(np.max(extrema))


def metrics(metrics_field, exact, shock, periodic):
    n = len(exact)
    means = metrics_field[:, 0]
    lo, hi = polynomial_limits(metrics_field)
    floor = -1.0 if periodic else 0.0
    where = None if shock is None else (int(np.argmax(means[:-1] - means[1:])) + 1) / n
    return {"mean_l1": float(np.mean(np.abs(means - exact))),
            "mean_linf": max_abs(means - exact), "mean_min": float(np.min(means)),
            "mean_max": float(np.max(means)), "polynomial_min": lo, "polynomial_max": hi,
            "polynomial_undershoot": max(0, floor - lo), "polynomial_overshoot": max(0, hi - 1),
            "worst_range_violation": max(0, floor - lo, hi - 1),
            "mean_total_variation": FV_REFERENCE["variation"](means, periodic),
            "shock_x": where, "entropy_shock_x": shock,
            "shock_error_cells": None if where is None else abs(where - shock) * n}


def numerical_checks(library, check):
    reference = {}
    reports = []
    for degree in (1, 2):
        for case in FV_REFERENCE["CASES"]:
            pre = case.name == "sine_pre_shock"
            grids = (64, 128, 256) if pre else (128, 256)
            modes = (False,) if case.periodic else (False, True)
            checked = {}
            for limited in modes:
                rows = []
                for n in grids:
                    key = (case.name, n)
                    if key not in reference:
                        fv_initial, exact, shock = FV_REFERENCE["phases"](case, n)
                        gaps = {}
                        if case.periodic:
                            coarse = sine_mean_quadrature(n, case.t, 8)
                            fine = sine_mean_quadrature(n, case.t, 16)
                            gaps = {"gauss8_vs_16_l1": float(np.mean(np.abs(coarse - fine))),
                                    "analytic_vs_gauss16_l1": float(np.mean(np.abs(exact - fine)))}
                        reference[key] = fv_initial, exact, shock, gaps
                    fv_initial, exact, shock, gaps = reference[key]
                    initial = modal_projection(case, n, degree)
                    label = f"p{degree} {case.name} n={n} {'limited' if limited else 'unlimited'}"
                    projection_gap = max_abs(initial[:, 0] - fv_initial)
                    check(projection_gap <= 2e-13, f"{label} L2 projection means")
                    cfg = Config(n, degree, case.periodic, limited, case.t)
                    native, nat = invoke(library, cfg, initial)
                    pinned, pin = invoke(library, cfg, initial, pinned=True)
                    row = {"degree": degree, "case": case.name, "n": n, "requested_time": case.t,
                           "limited": limited, "projection_mean_max_gap": projection_gap,
                           "initial_sha256": sha256(initial.tobytes()), "provider": {}, **gaps}
                    matched = nat["status"] == pin["status"] == "complete"
                    for name, field, stats in (("native", native, nat), ("pinned", pinned, pin)):
                        complete = stats["status"] == "complete" and stats["time"] == case.t
                        check(complete, f"{label} {name} reached requested time")
                        stats.update(metrics(field, exact, shock, case.periodic) if complete else {
                            "last_accepted_field_sha256": sha256(field.tobytes())})
                        row["provider"][name] = stats
                        check(stats["maximum_mass_balance_error"] <= TOLERANCES["mass"],
                              f"{label} {name} mass balance")
                        check(stats["maximum_cfl"] <= 0.1, f"{label} {name} CFL")
                        if complete:
                            stats["field_sha256"] = sha256(field.tobytes())
                            if case.periodic:
                                check(max(gaps.values()) <= TOLERANCES["sine_reference_over_l1_error"] *
                                      stats["mean_l1"], f"{label} {name} entropy quadrature check")
                        if complete and limited:
                            tol = TOLERANCES["pulse_mean_bound"]
                            check(stats["mean_min"] >= -tol and stats["mean_max"] <= 1 + tol and
                                  stats["maximum_mean_violation"] <= tol, f"{label} {name} mean bounds")
                            check(stats["shock_error_cells"] <= TOLERANCES["pulse_shock_cells"],
                                  f"{label} {name} shock position")
                    diff = max_abs(native - pinned) if matched else None
                    row["shared_driver_max_gap"] = diff
                    check(diff is not None and diff <= TOLERANCES["shared_driver_solution"],
                          f"{label} shared driver endpoint")
                    rows.append(row)
                    reports.append(row)
                    report_text = (f"L1 {nat['mean_l1']:.6g} steps {nat['steps']} retries {nat['retries']}"
                                   if "mean_l1" in nat else nat["status"])
                    print(f"{label} {report_text}, field gap {diff}", flush=True)
                checked[limited] = rows
            for provider in ("native", "pinned"):
                eligible = checked[not case.periodic]
                if pre or not case.periodic:
                    rates = []
                    for coarse, fine in zip(eligible, eligible[1:]):
                        u, v = coarse["provider"][provider], fine["provider"][provider]
                        valid = "mean_l1" in u and "mean_l1" in v and min(u["mean_l1"], v["mean_l1"]) > 0
                        rates.append(math.log2(u["mean_l1"] / v["mean_l1"]) if valid else None)
                    minimum = TOLERANCES[f"sine_p{degree}_order"] if pre else 0
                    passed = all(r is not None and (r >= minimum if pre else r > minimum) for r in rates)
                    check(passed, f"p{degree} {case.name} {provider} refinement")
                    eligible[-1].setdefault("orders", {})[provider] = rates
                if not case.periodic:
                    for unlimited, limited in zip(checked[False], checked[True], strict=True):
                        base = unlimited["provider"][provider]
                        reduced = limited["provider"][provider]
                        measured = "worst_range_violation" in base and "worst_range_violation" in reduced
                        improved = measured and reduced["worst_range_violation"] < base["worst_range_violation"]
                        limited.setdefault("range_comparison", {})[provider] = (
                            "improved" if improved else "failed" if measured else "unresolved")
                        check(improved, f"p{degree} {case.name} n={limited['n']} {provider} range improvement")
    return reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    compiler = os.environ.get("CC", "clang")
    gates = {}

    def check(condition, label):
        require(label not in gates, f"Duplicate gate {label}")
        gates[label] = bool(condition)

    with tempfile.TemporaryDirectory(prefix="ck-burgers-dg-") as temporary:
        library, pins, commands = build(Path(temporary), args.source_dir, compiler)
        component_rows = components(library, check)
        stencil_rows = stencil_checks(library, check)
        cases = numerical_checks(library, check)
    sources = sorted([*ROOT.glob("solver/burgers_dg*"), *HERE.glob("*.c"),
                      Path(__file__), ROOT / "docs/BURGERS-DG-PRD.md", FV])
    report = {"pin": PIN, "pinned_components": pins, "compiler_commands": commands,
              "compiler": subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
              "platform": platform.platform(), "tolerances": TOLERANCES,
              "numpy": np.__version__, "cfl_limit": 0.1, "retry_limit": 12, "step_limit": 100000,
              "sources": {str(p.resolve().relative_to(ROOT)): sha256(p.read_bytes()) for p in sources},
              "components": component_rows, "stencils": stencil_rows, "cases": cases, "gates": gates}
    if args.output is not None:
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    failures = [label for label, passed in gates.items() if not passed]
    for label in failures:
        print(f"FAIL {label}", file=sys.stderr)
    print(f"{len(gates) - len(failures)}/{len(gates)} Burgers DG checks passed.")
    return bool(failures)


if __name__ == "__main__":
    raise SystemExit(main())
