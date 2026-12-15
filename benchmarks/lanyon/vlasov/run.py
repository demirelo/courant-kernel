#!/usr/bin/env python3
"""Run the fixed-field Vlasov transport checks and pinned flux probes."""

import argparse
from contextlib import contextmanager
import ctypes as ct
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import tempfile

import numpy as np

from pinned import VARIANTS, collect, tag
import reference as ref

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
FLAGS = ["-std=c11", "-O3", "-flto", "-fno-fast-math", "-ffp-contract=off", "-Wall", "-Wextra", "-Werror", "-pedantic"]
DP = ct.POINTER(ct.c_double)
U6, D6 = ct.c_size_t * 6, ct.c_double * 6
MASS_TOL = 1e-12
STATIONARY_TOL = 1e-12
CENTROID_TOL = 1e-11
CFL_NEAR_LIMIT = 0.5 * (1 - 1e-12)


class KernelError(RuntimeError):
    def __init__(self, message, kernel_status):
        super().__init__(message)
        self.kernel_status = kernel_status


def failed(error):
    report = {"pass": False, "status": "error", "error": str(error), "error_type": type(error).__name__}
    if isinstance(error, KernelError):
        report["kernel_status"] = error.kernel_status
    return report


def checked(function, *args):
    """Record a failed case without suppressing the rest of the study."""
    try:
        report = function(*args)
    except Exception as error:
        return failed(error)
    return {**report, "status": "pass" if report["pass"] else "fail"}


class Config(ct.Structure):
    _fields_ = [("spatial_dims", ct.c_uint), ("velocity_dims", ct.c_uint),
                ("periodic_space", ct.c_int), ("cells", U6), ("lower", D6), ("upper", D6),
                ("charge", ct.c_double), ("particle_mass", ct.c_double)]


class Report(ct.Structure):
    _fields_ = [("steps", ct.c_size_t), ("reached_time", ct.c_double),
                ("initial_mass", ct.c_double), ("final_mass", ct.c_double), ("outward", D6),
                ("min_state", ct.c_double), ("max_cfl", ct.c_double)]


def native_build(directory, compiler):
    path = directory / "vlasov.so"
    subprocess.run([compiler, *FLAGS, "-shared", "-fPIC", str(ROOT / "solver/vlasov.c"),
                    "-lm", "-o", str(path)], check=True)
    lib = ct.CDLL(str(path))
    pointer = ct.c_void_p
    functions = {
        "ck_vlasov_plan_create": (ct.c_int, [ct.POINTER(Config), DP, ct.POINTER(pointer)]),
        "ck_vlasov_plan_destroy": (None, [pointer]),
        "ck_vlasov_solve": (ct.c_int, [pointer, DP, ct.c_double, DP, ct.POINTER(Report)]),
        "ck_vlasov_euler": (ct.c_int, [pointer, DP, ct.c_double, DP, DP]),
    }
    for name, (result, args) in functions.items():
        fn = getattr(lib, name)
        fn.restype = result
        fn.argtypes = args
    return lib


def config(nx, nv, n, lo, hi, charge=2.0, mass=3.0, periodic=True):
    return Config(nx, nv, int(periodic), U6(*([n] * (nx + nv))), D6(*lo), D6(*hi), charge, mass)


@contextmanager
def plan(lib, cfg, electric):
    field = np.ascontiguousarray(electric, dtype=np.float64)
    pointer = ct.c_void_p()
    rc = lib.ck_vlasov_plan_create(ct.byref(cfg), field.ctypes.data_as(DP), ct.byref(pointer))
    if rc != 0:
        raise KernelError(f"Plan creation failed for {tag(cfg.spatial_dims, cfg.velocity_dims)}", rc)
    try:
        yield pointer
    finally:
        lib.ck_vlasov_plan_destroy(pointer)


def solve(lib, cfg, electric, start, time):
    with plan(lib, cfg, electric) as p:
        end, report = np.empty_like(start), Report()
        rc = lib.ck_vlasov_solve(p, start.ctypes.data_as(DP), time, end.ctypes.data_as(DP), ct.byref(report))
        if rc != 0:
            raise KernelError(f"Native solve failed at time {report.reached_time}", rc)
    n = cfg.spatial_dims + cfg.velocity_dims
    raw = {name: getattr(report, name) for name, _ in Report._fields_ if name != "outward"}
    raw["outward_by_axis"] = report.outward[:n]
    total_outward = math.fsum(raw["outward_by_axis"])
    balance = report.final_mass - report.initial_mass + total_outward
    raw["mass_balance_residual"] = balance
    raw["pass"] = (abs(balance) <= MASS_TOL * max(1, report.initial_mass) and report.min_state >= 0
                   and report.reached_time == time and report.max_cfl <= 0.5
                   and bool(np.all(np.isfinite(end))))
    return end, raw


def euler(lib, cfg, electric, start, dt):
    with plan(lib, cfg, electric) as p:
        end, outward = np.empty_like(start), D6()
        rc = lib.ck_vlasov_euler(p, start.ctypes.data_as(DP), dt, end.ctypes.data_as(DP), outward)
        if rc != 0:
            raise KernelError("Euler stage failed", rc)
    return end, np.array(outward[:cfg.spatial_dims + cfg.velocity_dims])


def mean_along(array, axis):
    other = tuple(i for i in range(array.ndim) if i != axis)
    return array.mean(axis=other)


def stage_case(lib, nx, nv):
    n = 8
    charge, mass = 2.0, 3.0
    lo, hi = ref.shift_box(nx, nv)
    cfg = config(nx, nv, n, lo, hi, charge=charge, mass=mass)
    h = (hi - lo) / n
    centers = [ref.centers(a, b, n) for a, b in zip(lo, hi)]
    index = (*(2, 3, 4)[:nx], *(4, 3, 4)[:nv])
    occupied = np.array([c[j] for c, j in zip(centers, index)])
    velocity = occupied[nx:]
    accelerations = np.array([0.67, -0.93, 0.81])[:nv]
    field_seed = 18703
    rng = np.random.default_rng(field_seed)
    electric = rng.uniform(-0.8, 0.8, size=(n,) * nx + (nv,)) * (mass / charge * accelerations)
    electric[index[:nx]] = mass / charge * accelerations
    start = np.zeros((n,) * (nx + nv))
    start[index] = 1.0
    streaming_rate = sum(np.max(np.abs(v)) / dx for v, dx in zip(centers[nx:nx + nx], h[:nx]))
    max_a = np.max(np.abs((charge / mass) * electric), axis=tuple(range(nx)))
    rate = float(streaming_rate + np.sum(max_a / h[nx:]))
    dt = (0.5 * (1 - 4e-15)) / rate
    expect = dt * np.concatenate((velocity[:nx], accelerations))
    tolerance = CENTROID_TOL * np.maximum(1.0, hi - lo)

    def displacement(array):
        marginals = [mean_along(array, j) for j in range(array.ndim)]
        centroids = [np.dot(c, m) / m.sum() for c, m in zip(centers, marginals)]
        return np.asarray(centroids) - occupied

    end, outward = euler(lib, cfg, electric, start, dt)
    observed = displacement(end)
    second, second_outward = euler(lib, cfg, electric, end, dt)
    rk_end, rk = solve(lib, cfg, electric, start, dt)
    expected_rk = 0.5 * start + 0.5 * second
    expected_outward = 0.5 * outward + 0.5 * second_outward
    rk_error = float(np.max(np.abs(rk_end - expected_rk)))
    outward_error = float(np.max(np.abs(np.asarray(rk["outward_by_axis"]) - expected_outward)))
    stage_mins = [float(end.min()), float(second.min())]
    stages_finite = bool(np.all(np.isfinite(end)) and np.all(np.isfinite(second)))
    near_limit = (rk["steps"] == 1 and CFL_NEAR_LIMIT <= rk["max_cfl"] <= 0.5 and rk["pass"]
                  and stages_finite and min(stage_mins) >= 0 and rk_error <= 1e-12
                  and outward_error <= MASS_TOL)
    result = {"dt": float(dt), "occupied_index": index, "occupied_velocity": velocity.tolist(),
              "acceleration": accelerations.tolist(), "field_seed": field_seed,
              "field_component_min": electric.reshape(-1, nv).min(axis=0).tolist(),
              "field_component_max": electric.reshape(-1, nv).max(axis=0).tolist(),
              "charge": charge, "mass": mass,
              "spacing": h.tolist(), "expected_displacement": expect.tolist(),
              "measured_displacement": observed.tolist(), "difference": (observed - expect).tolist(),
              "displacement_cells": np.abs(expect / h).tolist(), "tolerance": tolerance.tolist(),
              "outward_by_axis": outward.tolist(), "minimum": float(end.min()),
              "near_limit_rk_step": {"target_min_cfl": CFL_NEAR_LIMIT, "run": rk,
                                     "euler_stage_mins": stage_mins, "euler_stages_finite": stages_finite,
                                     "rk_replay_max_abs_error": rk_error,
                                     "outward_replay_max_abs_error": outward_error, "pass": near_limit},
              "pass": bool(np.all(np.abs(expect - observed) <= tolerance) and np.all(np.abs(expect / h) >= .01)
                           and np.all(outward == 0) and end.min() >= 0
                           and len(set(np.abs(velocity))) == nv and len(set(np.abs(accelerations))) == nv
                           and near_limit)}
    if nx > 1:
        transposed = electric.swapaxes(0, 1)
        changed, _ = euler(lib, cfg, transposed, start, dt)
        wrong = displacement(changed)
        detected = bool(np.any(np.abs(wrong - expect) > tolerance))
        result["field_index_negative_control"] = {"measured_displacement": wrong.tolist(), "detected": detected}
        result["pass"] = result["pass"] and detected
    if nx == nv == 3:
        swapped = electric[..., [1, 0, 2]]
        swapped_rate = streaming_rate + np.sum(max_a[[1, 0, 2]] / h[nx:])
        swapped_dt = min(dt, (0.5 * (1 - 4e-15)) / swapped_rate)
        changed, _ = euler(lib, cfg, swapped, start, swapped_dt)
        wrong = displacement(changed)
        swapped_expect = expect * (swapped_dt / dt)
        detected = bool(np.any(np.abs(wrong - swapped_expect) > tolerance))
        result["swapped_axes_negative_control"] = {"dt": float(swapped_dt),
                                                    "measured_displacement": wrong.tolist(),
                                                    "expected_without_swap": swapped_expect.tolist(),
                                                    "detected": detected}
        result["pass"] = result["pass"] and detected
    return result


def shift_case(lib, nx, nv, name, acceleration):
    n, time = 8, 0.125
    lo, hi = ref.shift_box(nx, nv)
    h = (hi - lo) / n
    volume = math.prod(h)
    charge = -2.0 if name == "negative" else 2.0
    mass = 3.0
    cfg = config(nx, nv, n, lo, hi, charge=charge, mass=mass)
    electric = np.broadcast_to(mass / charge * acceleration, (n,) * nx + (nv,))
    stationary = ref.shift(nx, nv, n, acceleration, 0)
    target = ref.shift(nx, nv, n, acceleration, time)
    fine_target = ref.shift(nx, nv, n, acceleration, time, order=24)
    end, report = solve(lib, cfg, electric, stationary, time)
    known_velocity = 0.5 * (hi[nx:] + lo[nx:])
    translation = np.concatenate((known_velocity[:nx] * time + 0.5 * acceleration[:nx] * time**2,
                                  acceleration * time))
    widths = hi - lo
    axis_gates = []
    for j, d in enumerate(translation):
        initial = mean_along(stationary, j)
        observed = mean_along(end, j)
        expected = mean_along(fine_target, j)
        error = float(np.mean(np.abs(observed - expected)) * math.prod(widths))
        baseline = float(np.mean(np.abs(initial - expected)) * math.prod(widths))
        relative_translation = abs(d) / h[j]
        if d == 0:
            passed = error <= STATIONARY_TOL * max(1, report["initial_mass"])
        else:
            passed = relative_translation >= 0.1 and error < baseline
        axis_gates.append({"axis": j, "translation": float(d), "translation_cells": float(relative_translation),
                           "marginal_l1": error, "stationary_control_l1": baseline, "pass": bool(passed)})
    error = float(np.sum(np.abs(end - fine_target)) * volume)
    baseline = float(np.sum(np.abs(stationary - fine_target)) * volume)
    quadrature_change = float(np.sum(np.abs(target - fine_target)) * volume)
    return {"shape": list(end.shape), "time": time, "charge": charge, "mass": mass,
            "lower": lo.tolist(), "upper": hi.tolist(), "acceleration": acceleration.tolist(),
            "ck_l1": error, "stationary_control_l1": baseline, "quadrature_l1_change": quadrature_change,
            "axis_gates": axis_gates, "run": report,
            "pass": report["pass"] and error < baseline and all(gate["pass"] for gate in axis_gates)}


def outflow(lib, sign, index):
    n = 8
    lo, hi = [-1.0, -1.0], [1.0, 1.0]
    cfg = config(1, 1, n, lo, hi, charge=1.0, mass=1.0, periodic=False)
    h, dt = 2 / n, 0.05
    start = np.zeros((n, n))
    start[index, index] = 1.0
    electric = np.full((n, 1), sign * 0.4)
    first, outward = euler(lib, cfg, electric, start, dt)
    expected = h * dt * np.array([abs(ref.centers(-1, 1, n)[index]), 0.4])
    end, run = solve(lib, cfg, electric, start, dt)
    return {"expected_first_stage_outward": expected.tolist(), "first_stage_outward": outward.tolist(),
            "run": run, "pass": bool(np.max(np.abs(outward - expected)) <= MASS_TOL
                                     and np.count_nonzero(first) == np.count_nonzero(end) == 1
                                     and run["pass"] and run["final_mass"] < run["initial_mass"])}


def invalid_input(lib):
    def create(cfg, field):
        p = ct.c_void_p()
        rc = lib.ck_vlasov_plan_create(ct.byref(cfg), field.ctypes.data_as(DP), ct.byref(p))
        lib.ck_vlasov_plan_destroy(p)
        return rc

    n, zero = 4, np.zeros((4, 1))
    low, high = [-1.0, -1.0], [1.0, 1.0]
    result = {"nonpositive_mass": create(config(1, 1, n, low, high, mass=0), zero),
              "nonfinite_field": create(config(1, 1, n, low, high), np.full_like(zero, np.nan)),
              "reversed_bounds": create(config(1, 1, n, high, low), zero),
              "dx_greater_than_dv": create(config(2, 1, n, low, high), zero)}
    good = config(1, 1, n, low, high)
    sentinel = np.full((n, n), -123.0)
    destination = sentinel.ctypes.data_as(DP)
    report = Report()
    with plan(lib, good, zero) as p:
        for name, value in (("negative_state", -1.0), ("nonfinite_state", np.inf)):
            initial = np.ones((n, n))
            initial[0, 0] = value
            result[name] = lib.ck_vlasov_solve(p, initial.ctypes.data_as(DP), 0.1, destination, ct.byref(report))
        initial = np.ones((n, n))
        result["cfl_above_limit"] = lib.ck_vlasov_euler(p, initial.ctypes.data_as(DP), 1.0, destination, D6())
    expected = {"nonpositive_mass": 1, "nonfinite_field": 1, "reversed_bounds": 1, "dx_greater_than_dv": 1,
                "negative_state": 4, "nonfinite_state": 4, "cfl_above_limit": 3}
    return {"status_codes": result, "pass": result == expected and bool(np.all(sentinel == -123.0))}


def well_grid(lib, n, time):
    h = 4 / n
    coords = ref.centers(-2, 2, n)
    electric = ref.well_force(coords)[:, None]
    initial = ref.well(n, 0, 12, 1)

    def evolve(sign):
        cfg = config(1, 1, n, [-2, -2], [2, 2], charge=sign, mass=1, periodic=False)
        try:
            return solve(lib, cfg, sign * electric, initial, time)
        except Exception as error:
            return None, failed(error)

    end, run = evolve(1)
    opposite, opposite_run = evolve(-1)
    result = {"run": run, "opposite_run": opposite_run}
    if end is None or opposite is None:
        return {**result, "pass": False, "status": "error"}, None
    base_reference = ref.well(n, time, 4, 48)
    fine_reference = ref.well(n, time, 8, 96) if n == 256 else base_reference
    error = float(np.sum(np.abs(end - fine_reference)) * h**2)
    drift = float(np.sum((end - initial) * ref.cell_average_energy(n)) /
                  np.sum(initial * ref.cell_average_energy(n)))
    symmetry = float(np.max(np.abs(end - opposite)))
    passed = run["pass"] and opposite_run["pass"] and symmetry <= 1e-12
    result.update({"ck_l1": error, "relative_energy_drift": drift, "charge_field_reversal_linf": symmetry,
                   "status": "pass" if passed else "fail", "pass": passed})
    if n == 256:
        result["reference_change_l1"] = float(np.sum(np.abs(fine_reference - base_reference)) * h**2)
    print(f"well n={n}: L1 {error:.6g}, relative energy drift {drift:.6g}", flush=True)
    return result, (initial, end, fine_reference)


def well_cases(lib):
    time, results, plot_fields = 0.5, {}, None
    h_max = float(ref.hamiltonian(-1.36, 0.71))
    for n in (32, 64, 128, 256):
        try:
            results[n], fields = well_grid(lib, n, time)
        except Exception as error:
            results[n], fields = failed(error), None
        if n == 256:
            plot_fields = fields
    drift_errors = [abs(result["relative_energy_drift"]) for result in results.values() if "relative_energy_drift" in result]
    field_errors = [result["ck_l1"] for result in results.values() if "ck_l1" in result]
    reference_difference = results[256].get("reference_change_l1")
    final_error, previous_error = results[256].get("ck_l1"), results[128].get("ck_l1")
    final_order = math.log2(previous_error / final_error) if final_error and previous_error else None
    gates = {"all_runs": all(result["pass"] for result in results.values()), "compact_support_h_lt_2": h_max < 2,
             "decreasing_energy_drift": len(drift_errors) == 4 and all(a > b for a, b in zip(drift_errors, drift_errors[1:])),
             "decreasing_l1": len(field_errors) == 4 and all(a > b for a, b in zip(field_errors, field_errors[1:])),
             "final_energy_drift_le_one_percent": abs(results[256].get("relative_energy_drift", math.inf)) <= 0.01,
             "final_order_ge_1_5": final_order is not None and final_order >= 1.5,
             "reference_change_le_one_percent_of_ck_error": reference_difference is not None
             and reference_difference <= 0.01 * final_error}
    return {"time": time, "initial_h_upper_bound": h_max, "resolution": results, "final_order": final_order,
            "base_reference": {"gauss_nodes_per_axis": 4, "backward_rk4_steps": 48},
            "refined_reference_n256": {"gauss_nodes_per_axis": 8, "backward_rk4_steps": 96},
            "reference_change_n256_l1": reference_difference, "gates": gates,
            "pass": all(gates.values()), "status": "pass" if all(gates.values()) else "fail"}, plot_fields


def phase_plot(output, initial, end, exact):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(10, 3.6), layout="constrained", sharex=True, sharey=True)
    for ax, field, heading in zip(axes, (initial, end, exact), ("Initial", "CK at t = 0.5", "Reference at t = 0.5")):
        image = ax.imshow(field.T, origin="lower", extent=(-2, 2, -2, 2), cmap="viridis", vmin=0, vmax=1)
        ax.set(title=heading, xlabel="Position x", xlim=(-1.6, -0.25), ylim=(-0.9, 1.1))
    axes[0].set_ylabel("Velocity v")
    fig.colorbar(image, ax=axes, label="Distribution f")
    fig.savefig(output, dpi=150)
    plt.close(fig)


def native_cases(lib):
    invalid = checked(invalid_input, lib)
    boundary = {"lower": checked(outflow, lib, -1, 0), "upper": checked(outflow, lib, 1, 7)}
    variants = {}
    for nx, nv in VARIANTS:
        speeds = np.array([0.66, 0.91, 0.74])[:nv]
        first_stage = checked(stage_case, lib, nx, nv)
        smooth = {label: checked(shift_case, lib, nx, nv, label, acc) for label, acc in
                  (("free_streaming", np.zeros(nv)), ("positive", speeds), ("negative", -speeds))}
        passed = first_stage["pass"] and all(case["pass"] for case in smooth.values())
        variants[tag(nx, nv)] = {"first_euler_stage": first_stage, "smooth": smooth,
                                 "pass": passed, "status": "pass" if passed else "fail"}
        print(f"{tag(nx, nv)}: native {'pass' if passed else 'fail'}", flush=True)
    well, plot_fields = well_cases(lib)
    return variants, boundary, invalid, well, plot_fields


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, help="verify pinned C files from this directory")
    parser.add_argument("--output", type=Path, help="write the JSON report")
    parser.add_argument("--phase-plot", type=Path, help="save a double-well phase plot")
    args = parser.parse_args()
    compiler = os.environ.get("CC", "cc")
    with tempfile.TemporaryDirectory(prefix="ck-vlasov-") as build_dir:
        directory = Path(build_dir)
        try:
            pinned = collect(directory, args.source_dir, compiler, FLAGS)
        except Exception as error:
            pinned = {tag(nx, nv): failed(error) for nx, nv in VARIANTS}
        try:
            lib = native_build(directory, compiler)
        except Exception as error:
            build_report = failed(error)
            variants, boundary, invalid, well, plot_fields = {}, {}, {}, {}, None
        else:
            build_report = {"pass": True, "status": "pass"}
            variants, boundary, invalid, well, plot_fields = native_cases(lib)
    try:
        version = subprocess.check_output([compiler, "--version"], text=True).splitlines()[0]
    except (OSError, subprocess.CalledProcessError):
        version = compiler
    native_pass = (build_report["pass"] and all(x["pass"] for x in variants.values()) and well["pass"] and invalid["pass"]
                   and all(x["pass"] for x in boundary.values()))
    report = {"compiler": version, "c_flags": FLAGS, "platform": platform.platform(), "native_build": build_report,
              "variants": variants, "boundary_outflow": boundary, "input_validation": invalid,
              "well": well, "pinned": pinned, "native_pass": native_pass,
              "pinned_pass": all(item["pass"] for item in pinned.values())}
    data = json.dumps(report, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(data)
    else:
        print(data, end="")
    if args.phase_plot and plot_fields is not None:
        phase_plot(args.phase_plot, *plot_fields)
    return 0 if report["native_pass"] and report["pinned_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
