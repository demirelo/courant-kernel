#!/usr/bin/env python3
"""Verify and time the 2D rigid-rotation and Y-diffusion finite-volume cases."""
import argparse
import ctypes as ct
from dataclasses import asdict, dataclass, replace
import json
import math
import os
from pathlib import Path
import runpy
import shlex
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SHARED = runpy.run_path(str(HERE.parent / "wave1/run.py"))
PDouble = SHARED["PDouble"]
MAG = 3e-13
DIGESTS = {
    "linear_advection_2d.c": "72d7067dba242860f1e7b21dc42226f746505e18f11501c31d12f83960abb636",
    "advection_diffusion_full_2d.c": "87e42f0ce97bc3082d26af8612f229c296fa78d16574f71fd47a1cffde918df8",
}
buffer, check, digest = (SHARED[key] for key in ("buffer", "check", "digest"))
METHODS = SHARED["METHODS"]


class Config(ct.Structure):
    _fields_ = [("cells_per_axis", ct.c_size_t), ("step_multiple", ct.c_size_t),
                ("angular_velocity", ct.c_double), ("y_diffusivity", ct.c_double),
                ("final_time", ct.c_double), ("cfl", ct.c_double)]


@dataclass(frozen=True)
class Case:
    name: str
    n: int
    radius: float = 0.2
    angular_velocity: float = 0.0
    y_diffusivity: float = 0.0
    final_time: float = math.tau
    step_multiple: int = 4
    frames: tuple = (0, 1, 2, 3, 4)
    sigma: float = 0.06
    cfl: float = 0.9

    def config(self):
        return Config(self.n, self.step_multiple, self.angular_velocity, self.y_diffusivity,
                      self.final_time, self.cfl)


ROTATION = Case("rotation", 32, angular_velocity=1.0)
SENSITIVITY = replace(ROTATION, name="rotation_radius_015", radius=0.15)
GAUSSIAN = Case("gaussian_y", 32, y_diffusivity=0.01, final_time=1.2,
                step_multiple=24, frames=(0, 1, 4, 12, 24))


def average_hump(n, radius, center_x, center_y, order):
    nodes, weights = np.polynomial.legendre.leggauss(order)
    locations = (np.arange(n)[:, None] + 0.5 + 0.5 * nodes[None, :]) / n
    x_sq = (locations - center_x) ** 2
    y_sq = (locations - center_y) ** 2
    q = np.zeros((n, n))
    for k in range(order):
        for l in range(order):
            r = np.sqrt(y_sq[:, l, None] + x_sq[None, :, k]) / radius
            q += (0.0625 * weights[k] * weights[l]) * (1.0 + np.cos(math.pi * np.minimum(r, 1.0)))
    return q


def periodized_gaussian_average(n, sigma):
    edge = np.linspace(0.0, 1.0, n + 1)
    scale = math.sqrt(2.0) * sigma
    integral = np.zeros(n)
    for image in range(-3, 4):
        values = np.array([math.erf((x - 0.5 - image) / scale) for x in edge])
        integral += values[1:] - values[:-1]
    return n * sigma * math.sqrt(math.pi / 2.0) * integral


def exact(case, t, order=40):
    n = case.n
    if case.angular_velocity:
        theta = case.angular_velocity * t
        return average_hump(n, case.radius, 0.5 - 0.25 * math.cos(theta),
                            0.5 - 0.25 * math.sin(theta), order)
    sigma_y = math.sqrt(case.sigma ** 2 + 2 * case.y_diffusivity * t)
    x = periodized_gaussian_average(n, case.sigma)
    y = periodized_gaussian_average(n, sigma_y) * (case.sigma / sigma_y)
    return y[:, None] * x[None, :]


def independent_reference(q, cfg, info):
    def euler(q):
        if cfg.angular_velocity == 0.0:
            north, south = np.roll(q, -1, axis=0), np.roll(q, 1, axis=0)
            return q + ((info.dt * cfg.y_diffusivity) / (info.dx * info.dx)) * (north - 2*q + south)

        def flux(q, axis, speed):
            west, east = np.roll(q, 1, axis=axis), np.roll(q, -1, axis=axis)
            left, right = q - west, east - q
            slope = np.where(np.sign(left) == np.sign(right),
                             np.sign(left) * np.minimum(abs(left), abs(right)), 0.0)
            left_state = q + 0.5 * slope
            right_state = np.roll(q - 0.5 * slope, -1, axis=axis)
            return speed * np.where(speed >= 0.0, left_state, right_state)

        centers = (np.arange(len(q)) + 0.5) * info.dx - 0.5
        v = cfg.angular_velocity * centers
        fx = flux(q, 1, -v[:, None])
        fy = flux(q, 0, v[None, :])
        return q - (info.dt / info.dx) * (fx - np.roll(fx, 1, axis=1) +
                                           fy - np.roll(fy, 1, axis=0))

    return 0.5 * q + 0.5 * euler(euler(q))


def stencil_audit(lib):
    q = np.random.default_rng(114).uniform(-1.0, 1.0, (7, 7))
    results = {}
    for method, name in enumerate(METHODS):
        differences = []
        for omega, diffusion in ((1.3, 0.0), (-0.87, 0.0), (0.0, 0.019)):
            cfg = Config(7, 1, omega, diffusion, 0.03, 0.9)
            p = SHARED["plan_create"](lib, method, cfg)
            info = lib.ck_fv2_plan_info(p)
            try:
                raw = buffer(q.ravel())
                check(lib.ck_fv2_advance(p, 1, raw, raw) == 0, "Stencil call failed")
                delta = np.max(np.abs(np.ctypeslib.as_array(raw).reshape(q.shape) -
                                      independent_reference(q, cfg, info)))
                differences.append(float(delta))
                check(lib.ck_fv2_advance(p, info.steps+1, raw, raw) == 1, "Oversized step accepted")
                check(lib.ck_fv2_solve(p, buffer([math.nan] * q.size), raw) == 3,
                      "Nonfinite input accepted")
            finally:
                lib.ck_fv2_plan_destroy(p)
        results[name] = max(differences)
        check(results[name] < 2e-15, "Solver disagrees with independent stencil")
    return results


def metrics(q, analytic):
    err = np.abs(q - analytic)
    return {"l1": float(np.mean(err)), "l2": float(np.sqrt(np.mean(err ** 2))),
            "linf": float(np.max(err)), "peak": float(np.max(q)),
            "mass": float(np.mean(q)), "energy": float(np.mean(q ** 2)),
            "min": float(np.min(q))}


def audit_case(lib, case):
    cfg = case.config()
    times = [case.final_time * k / case.step_multiple for k in case.frames]
    exact_fields = [exact(case, t) for t in times]
    q0 = exact_fields[0]
    q0_marginal = np.mean(q0, axis=0)
    analytic_mass = ((math.pi/4 - 1/math.pi) * case.radius**2 if case.angular_velocity
                     else math.tau * case.sigma**2)
    initial_mass = float(np.mean(q0))
    check(abs(initial_mass - analytic_mass) < 1e-8, f"{case.name} analytic mass quadrature")
    error_in_quadrature = 0.0
    if case.angular_velocity:
        refined = exact(case, 0.0, order=72)
        error_in_quadrature = float(np.max(abs(q0 - refined)))
        check(error_in_quadrature < 2e-7, f"{case.name} cell-average quadrature check")
    reports, solutions = {}, []
    for method, name in enumerate(METHODS):
        p = SHARED["plan_create"](lib, method, cfg)
        info = lib.ck_fv2_plan_info(p)
        check(info.steps % case.step_multiple == 0, "Snapshot times are off the step grid")
        try:
            q = buffer(q0.ravel())
            out = buffer([math.nan] * q0.size)
            frames, fields = [], []
            previous = 0
            frame_steps = info.steps // case.step_multiple
            for i, frame in enumerate(case.frames):
                check(lib.ck_fv2_advance(p, (frame-previous)*frame_steps, q, q) == 0,
                      f"{case.name} snapshot failed")
                previous = frame
                field = np.ctypeslib.as_array(q).reshape(q0.shape)
                fields.append(field.copy())
                row = metrics(field, exact_fields[i])
                row.update(time=times[i], steps=frame * frame_steps,
                           mass_drift=row["mass"] - initial_mass)
                check(abs(row["mass_drift"]) <= MAG, f"{case.name} mass drift")
                check(row["min"] >= -MAG and row["peak"] <= np.max(q0)+MAG,
                      f"{case.name} positivity or upper bound failed")
                if not case.angular_velocity:
                    row["max_x_marginal_drift"] = float(np.max(np.abs(np.mean(field, axis=0) -
                                                                        q0_marginal)))
                    check(row["max_x_marginal_drift"] <= MAG, "Y diffusion changed x-marginal")
                    if frames:
                        check(row["energy"] <= frames[-1]["energy"] + MAG, "Energy rose")
                    row["numerical_y_line"] = field[:, case.n//2].tolist()
                    row["analytic_y_line"] = exact_fields[i][:, case.n//2].tolist()
                else:
                    yy, xx = np.indices(q0.shape)
                    row["barycenter"] = [float(np.sum(field*(ix+0.5)) /
                                                (case.n*np.sum(field))) for ix in (xx, yy)]
                    row["analytic_center"] = [0.5-0.25*math.cos(times[i]),
                                              0.5-0.25*math.sin(times[i])]
                    check(max(abs(a-b) for a,b in zip(row["barycenter"], row["analytic_center"]))
                          < 0.036, "Rotation has incorrect arrival phase")
                    row["numerical_x_line"] = field[case.n//2, :].tolist()
                    row["analytic_x_line"] = exact_fields[i][case.n//2, :].tolist()
                frames.append(row)
            check(lib.ck_fv2_solve(p, buffer(q0.ravel()), out) == 0 and list(q) == list(out),
                  "Chunked and complete solves disagreed")
            reports[name] = {"steps": info.steps, "dt": info.dt, "frames": frames}
            solutions.append(fields)
        finally:
            lib.ck_fv2_plan_destroy(p)
    conformity = max(float(np.max(np.abs(a-b))) for a, b in zip(*solutions))
    check(conformity <= MAG, f"{case.name} component conformity")
    return {"config": asdict(case), "analytic_mass": analytic_mass, "initial_mass": initial_mass,
            "cell_average_quadrature_difference": error_in_quadrature,
            "max_ck_adapter_delta": conformity, **reports}


def time_case(lib, case, rounds, pairs):
    cfg = case.config()
    start = exact(case, 0.0)
    fields = [start, 0.2 + 0.73 * np.roll(start, 2, axis=0), 0.1 + 0.3 * start[::-1, :]]
    inputs = [buffer(q.ravel()) for q in fields]
    results = []
    for method in range(2):
        p = SHARED["plan_create"](lib, method, cfg)
        try:
            out = buffer([math.nan] * start.size)
            row = []
            for q in inputs[:2]:
                check(lib.ck_fv2_solve(p, q, out) == 0, "Baseline solve failed")
                row.append(list(out))
            results.append(row)
        finally:
            lib.ck_fv2_plan_destroy(p)
    check(all(np.max(np.abs(np.asarray(a) - np.asarray(b))) <= MAG for a, b in zip(*results)),
          "Alternate timing input is different across methods")
    return SHARED["time_pair"](lib, cfg, inputs, results, rounds, pairs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--rounds", type=int, default=20)
    parser.add_argument("--pairs", type=int, default=3)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.rounds < 2 or args.rounds % 2 or args.pairs < 1:
        parser.error("Use a positive even --rounds and a positive --pairs")
    cc = shlex.split(os.environ.get("CC", "cc"))
    local = sorted([*HERE.glob("*.c"), *ROOT.glob("solver/fv2*"), Path(__file__).resolve(),
                    HERE.parent / "wave1/run.py", HERE.parent / "fv/run.py"])
    hashes = {str(p.relative_to(ROOT)): digest(p.read_bytes()) for p in local}
    cases, orders, timings = {}, {}, {}
    with TemporaryDirectory(prefix="ck-fv2-") as tmp:
        files = [ROOT / "solver/fv2.c", *(HERE / f for f in ("adapter.c", "rotation.c", "diffusion.c"))]
        lib = SHARED["compile_library"](Path(tmp), args.source_dir, cc, "fv2", files, DIGESTS)
        SHARED["setup"](lib, "ck_fv2", Config)
        lib.ck_fv2_advance.argtypes = [ct.c_void_p, ct.c_size_t, PDouble, PDouble]
        lib.ck_fv2_advance.restype = ct.c_int
        lib.lanyon_accepts_y_only.argtypes = [ct.c_double]
        lib.lanyon_accepts_y_only.restype = ct.c_int
        validates_y_only = bool(lib.lanyon_accepts_y_only(GAUSSIAN.y_diffusivity))
        check(not validates_y_only, "Pinned parameter validator behavior changed")
        stencils = stencil_audit(lib)
        for base in (ROTATION, SENSITIVITY, GAUSSIAN):
            cases[base.name] = {}
            previous = None
            orders[base.name] = []
            sizes = (32, 64, 128)
            for n in sizes:
                case = replace(base, n=n)
                result = audit_case(lib, case)
                cases[base.name][n] = result
                last = result["ck"]["frames"][-1]
                order = None if previous is None else math.log2(previous / last["l1"])
                if order is not None:
                    floor = 0.8 if n == 64 and base.name == SENSITIVITY.name else 1.15
                    check(order > floor, f"{base.name} convergence order {order:.2f}")
                previous = last["l1"]
                orders[base.name].append({"cells_per_axis": n, "l1": last["l1"], "order_l1": order})
                print(base.name, n, result["ck"]["steps"], last["l1"], last["linf"], last["peak"],
                      result["max_ck_adapter_delta"], order, flush=True)
        if not args.verify_only:
            for case in (ROTATION, GAUSSIAN):
                result = time_case(lib, case, args.rounds, args.pairs)
                timings[case.name] = result
                print(case.name, {mode: (row["median_ns_per_solve"], row["paired_median_adapter_over_ck"])
                                  for mode, row in result.items()}, flush=True)
    check(hashes == {str(p.relative_to(ROOT)): digest(p.read_bytes()) for p in local},
          "Local source changed during run")
    report = {**SHARED["metadata"](cc, args.rounds, args.pairs), "source_hashes": hashes,
              "upstream_files_sha256": DIGESTS, "cases": cases, "convergence": orders,
              "constraint_tolerance": MAG, "lanyon_validator_accepts_y_only": validates_y_only,
              "max_stencil_oracle_differences": stencils, "timings": timings}
    if args.out:
        args.out.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
