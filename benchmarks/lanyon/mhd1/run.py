#!/usr/bin/env python3
"""Check the Brio–Wu finite-volume solver and pinned 1D MHD components."""

import argparse
import ctypes as ct
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import tempfile
import time
import urllib.request

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
FILENAME = "ideal_mhd_1d.c"
REVISION = "beeff1a31d5b738edb877b08d8a32ce390509cb2"
BLOB = "76ab98da8e864a5cef2328fe50d89feeaf7d69a4"
URL = f"https://raw.githubusercontent.com/lanyonai/IdealMHD/{REVISION}/implementations/{FILENAME}"
FLAGS = ["-std=c11", "-O3", "-flto", "-fno-fast-math", "-ffp-contract=off"]
GAMMA = 2.0
FIELDS = ["rho", "mx", "my", "mz", "Bx", "By", "Bz", "energy"]
TOLERANCE = 1e-12


class State(ct.Structure):
    _fields_ = [("u", ct.c_double * 8)]


class Config(ct.Structure):
    _fields_ = [("cells", ct.c_size_t), ("length", ct.c_double),
                ("gamma", ct.c_double), ("final_time", ct.c_double)]


class Report(ct.Structure):
    _fields_ = [("steps", ct.c_size_t), ("retries", ct.c_size_t),
                ("flattened", ct.c_size_t), ("reached_time", ct.c_double),
                ("min_density", ct.c_double), ("min_pressure", ct.c_double),
                ("max_accepted_cfl", ct.c_double), ("boundary_change", State)]


PS = ct.POINTER(State)
PD = ct.POINTER(ct.c_double)
PC = ct.POINTER(Config)
PP = ct.POINTER(ct.c_void_p)
PR = ct.POINTER(Report)


def build(tmp, source):
    if source:
        data = source.read_bytes()
    else:
        with urllib.request.urlopen(URL, timeout=30) as response:
            data = response.read()
    git_bytes = f"blob {len(data)}\0".encode() + data
    if hashlib.sha1(git_bytes).hexdigest() != BLOB:
        raise RuntimeError("Pinned C source Git blob mismatch")
    tmp.joinpath(FILENAME).write_bytes(data)
    output = tmp / "mhd1.so"
    compiler = os.environ.get("CC", "cc")
    command = [compiler, *FLAGS, "-Wall", "-Wextra", "-Werror", "-pedantic", "-shared",
               "-fPIC", "-I", str(ROOT / "solver"), "-isystem", str(tmp),
               str(ROOT / "solver/mhd1.c"), str(HERE / "upstream_adapter.c"),
               "-lm", "-o", str(output)]
    subprocess.run(command, check=True)
    lib = ct.CDLL(str(output))
    signatures = {
        "ck_mhd1_plan_create": (ct.c_int, [PC, PP]),
        "mhd1_flux_limiter_create": (ct.c_int, [PC, PP]),
        "ck_mhd1_plan_destroy": (None, [ct.c_void_p]),
        "ck_mhd1_solve": (ct.c_int, [ct.c_void_p, PS, PS, PR]),
        "ck_mhd1_flux_speed": (ct.c_int, [PS, ct.c_double, PS, PD, PD]),
        "mhd1_lf_waves": (None, [PS, PS, PS, PS, ct.c_double, PS, PS]),
        "mhd1_minmod": (None, [PS, PS, PS, ct.c_double, PS, PS]),
        "mhd1_pinned_reconstruction": (None, [PS, PS, PS, ct.c_double, PS, PS]),
        "mhd1_pinned_state_probe": (None, [PS, ct.c_double, PS, PD]),
        "mhd1_pinned_interface_probe": (None, [PS, PS, ct.c_double, PD, PS, PS]),
    }
    for key, (result, args) in signatures.items():
        fn = getattr(lib, key)
        fn.restype = result
        fn.argtypes = args
    version = subprocess.check_output([compiler, "--version"], text=True).splitlines()[0]
    return lib, {"compiler": version, "flags": FLAGS, "platform": platform.platform(),
                 "source_url": URL, "source_git_blob": BLOB,
                 "source_sha256": hashlib.sha256(data).hexdigest()}


def pack(rho, pressure, velocity, field):
    velocity, field = np.asarray(velocity), np.asarray(field)
    kinetic = 0.5 * np.sum(velocity * velocity, axis=-1) * rho
    magnetic = 0.5 * np.sum(field * field, axis=-1)
    energy = pressure / (GAMMA - 1) + kinetic + magnetic
    return np.concatenate((np.asarray(rho)[..., None], rho[..., None] * velocity, field,
                           energy[..., None]), axis=-1)


def primitive_fields(q):
    rho, m, field, energy = q[..., 0], q[..., 1:4], q[..., 4:7], q[..., 7]
    velocity = m / rho[..., None]
    v_sq = np.einsum("...i,...i->...", velocity, velocity)
    b_sq = np.einsum("...i,...i->...", field, field)
    p = (GAMMA - 1) * (energy - 0.5 * (rho * v_sq + b_sq))
    return rho, m, field, energy, velocity, p, b_sq


def oracle(q):
    rho, m, field, energy, v, p, b_sq = primitive_fields(q)
    vx, bx = v[..., 0], field[..., 0]
    total_p = p + b_sq / 2
    momentum = m * vx[..., None] - field * bx[..., None]
    momentum[..., 0] += total_p
    induction = field * vx[..., None] - v * bx[..., None]
    energy_flux = (energy + total_p) * vx - bx * np.einsum("...i,...i->...", v, field)
    flux = np.concatenate((m[..., :1], momentum, induction, energy_flux[..., None]), axis=-1)
    sound_sq = GAMMA * p / rho
    mag_sq = b_sq / rho
    disc = (sound_sq + mag_sq)**2 - 4 * sound_sq * bx**2 / rho
    speed = np.abs(vx) + np.sqrt((sound_sq + mag_sq + np.sqrt(disc)) / 2)
    return flux, speed, p


def c_state(q):
    return State((ct.c_double * 8)(*q))


def field_ptr(q):
    return q.ctypes.data_as(PS)


def brio_wu(n):
    x = (np.arange(n) + 0.5) / n
    field = np.zeros((n, 3))
    field[:, 0] = 0.75
    field[:, 1] = np.where(x < 0.5, 1.0, -1.0)
    return pack(np.where(x < 0.5, 1.0, 0.125), np.where(x < 0.5, 1.0, 0.1),
                np.zeros_like(field), field)


def solve(lib, q, stop, creator="ck_mhd1_plan_create"):
    cfg = Config(len(q), 1, GAMMA, stop)
    output = np.full_like(q, np.nan)
    plan = ct.c_void_p()
    rc = getattr(lib, creator)(ct.byref(cfg), ct.byref(plan))
    if rc:
        raise RuntimeError(f"{creator} failed with status {rc}")
    report = Report()
    try:
        begin = time.perf_counter()
        rc = lib.ck_mhd1_solve(plan, field_ptr(q), field_ptr(output), ct.byref(report))
        elapsed = time.perf_counter() - begin
    finally:
        lib.ck_mhd1_plan_destroy(plan)
    if rc:
        raise RuntimeError(f"MHD1 n={len(q)} t={report.reached_time} failed with status {rc}")
    assert report.reached_time == stop
    assert report.min_density > 0 and report.min_pressure > 0
    assert 0 < report.max_accepted_cfl <= 0.45
    boundary = np.array(report.boundary_change.u)
    measured_change = np.mean(output - q, axis=0)
    residual = measured_change - boundary
    assert np.max(np.abs(residual)) <= 1e-10
    result = {name: getattr(report, name) for name, _ in Report._fields_
              if name != "boundary_change"}
    if creator == "ck_mhd1_plan_create":
        result["solve_wall_seconds"] = elapsed
    result.update({"measured_change": measured_change.tolist(), "boundary_change": boundary.tolist(),
                   "conservation_residual": residual.tolist()})
    return output, result


def cases(lib, quick):
    counts = [256, 512, 1024, 2048]
    reference_n = 4096 if quick else 16384
    fields, reports = {}, {}
    for n in [*counts, reference_n]:
        q = brio_wu(n)
        result, report = solve(lib, q, 0.1)
        assert abs(float(result[:, 0].mean()) - 0.5625) <= 1e-10
        assert np.array_equal(result[:, 4], q[:, 4])
        assert np.array_equal(result[:, [3, 6]], q[:, [3, 6]])
        report["mass"] = float(result[:, 0].mean())
        report["fixed_field_max_abs_change"] = np.max(np.abs(result[:, [3, 4, 6]] -
                                                              q[:, [3, 4, 6]]), axis=0).tolist()
        fields[n], reports[n] = result, report
        print(f"n={n}: {report['steps']} steps, {report['solve_wall_seconds']:.3f} s", flush=True)
    for n in counts:
        restricted = fields[reference_n].reshape(n, -1, 8).mean(axis=1)
        report = reports[n]
        numerical, ref = fields[n], restricted
        errors = np.mean(np.abs(selected_fields(numerical) - selected_fields(ref)), axis=0)
        report["l1_rho_pressure_By"] = errors.tolist()
    first, last = reports[counts[0]], reports[counts[-1]]
    assert np.all(np.array(last["l1_rho_pressure_By"]) < first["l1_rho_pressure_By"])
    for small, big in zip(counts, counts[1:]):
        reports[big]["previous_grid_order_rho_pressure_By"] = np.log2(
            np.array(reports[small]["l1_rho_pressure_By"]) / reports[big]["l1_rho_pressure_By"]).tolist()
    hybrid, shared = solve(lib, brio_wu(1024), 0.1, "mhd1_flux_limiter_create")
    ref = fields[reference_n].reshape(1024, -1, 8).mean(axis=1)
    shared["l1_rho_pressure_By"] = np.mean(np.abs(selected_fields(hybrid) - selected_fields(ref)),
                                              axis=0).tolist()
    shared["max_abs_conserved_difference_from_ck"] = np.max(np.abs(hybrid - fields[1024]), axis=0).tolist()
    assert max(shared["max_abs_conserved_difference_from_ck"]) <= 1e-9
    return {"reference_cells": reference_n, "n": reports, "flux_limiter_substitution_n1024": shared}, fields


def selected_fields(q):
    rho, _, b, _, _, p, _ = primitive_fields(q)
    return np.column_stack((rho, p, b[:, 1]))


def normalized_summary(actual, expected):
    observed, reference = np.asarray(actual), np.asarray(expected)
    finite = np.isfinite(observed)
    scale = np.maximum(1, np.abs(reference))
    difference = np.abs(observed - reference) / scale
    return {"max_normalized_error": float(difference[finite].max()) if finite.any() else None,
            "values_over_tolerance": int(np.count_nonzero((difference > TOLERANCE) | ~finite)),
            "nonfinite_values": int(np.count_nonzero(~finite))}


def signed_speed_summary(actual, expected):
    report = normalized_summary(actual, expected)
    actual, expected = np.asarray(actual), np.asarray(expected)
    delta = actual - expected
    tol = TOLERANCE * np.maximum(1, np.abs(expected))
    report["below"] = int(np.count_nonzero(delta < -tol))
    report["above"] = int(np.count_nonzero(delta > tol))
    return report


def random_states(rng, shape):
    rho = rng.uniform(0.2, 2, shape)
    p = rng.uniform(0.2, 2, shape)
    velocity = rng.uniform(-1, 1, (*shape, 3))
    field = rng.uniform(-1, 1, (*shape, 3))
    field[..., 0] = 0.75
    return pack(rho, p, velocity, field)


def limiter_oracle(west, cell, east):
    first, second = cell - west, east - cell
    return np.where(np.sign(first) == np.sign(second),
                    np.sign(first) * np.minimum(np.abs(first), np.abs(second)), 0)


def probes(lib):
    rng = np.random.default_rng(41793)
    sample = random_states(rng, (256, 2))
    q = np.concatenate((sample, brio_wu(2)[None, ...]), axis=0)
    f, speed, pressure = oracle(q)
    alpha = speed.max(axis=1)
    jump_f = np.diff(f, axis=1)[:, 0, :]
    diffusion = alpha[:, None] * np.diff(q, axis=1)[:, 0, :]
    refs = {"flux": f, "state_speed": speed, "pressure": pressure,
            "interface_speed": alpha, "left_fluctuation": (jump_f - diffusion) / 2,
            "right_fluctuation": (jump_f + diffusion) / 2}
    native = {key: np.empty_like(value) for key, value in refs.items()}
    pinned = {key: np.empty_like(value) for key, value in refs.items() if key != "pressure"}
    for i, pair in enumerate(q):
        states, ck_fluxes = [c_state(v) for v in pair], [State(), State()]
        for j, (s, cf) in enumerate(zip(states, ck_fluxes)):
            pf, cs, ps, cp = State(), ct.c_double(), ct.c_double(), ct.c_double()
            assert lib.ck_mhd1_flux_speed(s, GAMMA, cf, ct.byref(cs), ct.byref(cp)) == 0
            lib.mhd1_pinned_state_probe(s, GAMMA, pf, ct.byref(ps))
            native["flux"][i, j], pinned["flux"][i, j] = cf.u, pf.u
            native["state_speed"][i, j], pinned["state_speed"][i, j] = cs.value, ps.value
            native["pressure"][i, j] = cp.value
        native["interface_speed"][i] = native["state_speed"][i].max()
        raw, cm, cplus, pm, pplus = ct.c_double(), State(), State(), State(), State()
        lib.mhd1_lf_waves(*states, *ck_fluxes, native["interface_speed"][i], cm, cplus)
        lib.mhd1_pinned_interface_probe(*states, GAMMA, ct.byref(raw), pm, pplus)
        pinned["interface_speed"][i] = raw.value
        native["left_fluctuation"][i], native["right_fluctuation"][i] = cm.u, cplus.u
        pinned["left_fluctuation"][i], pinned["right_fluctuation"][i] = pm.u, pplus.u

    triplets = random_states(rng, (256, 3))
    west, cell, east = triplets.swapaxes(0, 1)
    slope = limiter_oracle(west, cell, east)
    limits = np.stack((cell - slope / 2, cell + slope / 2), axis=1)
    limit_reports = {}
    for fn in ("mhd1_minmod", "mhd1_pinned_reconstruction"):
        computed = np.empty_like(limits)
        for i, stencil in enumerate(triplets):
            lo, hi = State(), State()
            getattr(lib, fn)(*(c_state(v) for v in stencil), GAMMA, lo, hi)
            computed[i, 0], computed[i, 1] = lo.u, hi.u
        limit_reports[fn] = normalized_summary(computed, limits)
    native_report = {key: normalized_summary(v[:-1], refs[key][:-1]) for key, v in native.items()}
    pinned_report = {key: (signed_speed_summary if "speed" in key else normalized_summary)(
        v[:-1], refs[key][:-1]) for key, v in pinned.items()}
    assert all(value["values_over_tolerance"] == 0 for value in native_report.values())
    assert all(value["values_over_tolerance"] == 0 for value in limit_reports.values())
    assert pinned_report["flux"]["values_over_tolerance"] == 0
    assert pinned_report["interface_speed"]["values_over_tolerance"] > 0
    def safe(x):
        return np.where(np.isfinite(x), x, None).tolist()

    counterexample = {"left_and_right_conserved_state": q[-1].tolist(),
                      "state_speed_standard": refs["state_speed"][-1].tolist(),
                      "state_speed_pinned": safe(pinned["state_speed"][-1]),
                      "interface_speed_standard": float(alpha[-1]),
                      "interface_speed_pinned": safe(pinned["interface_speed"][-1]),
                      "left_fluctuation_standard": refs["left_fluctuation"][-1].tolist(),
                      "left_fluctuation_pinned": safe(pinned["left_fluctuation"][-1]),
                      "right_fluctuation_standard": refs["right_fluctuation"][-1].tolist(),
                      "right_fluctuation_pinned": safe(pinned["right_fluctuation"][-1])}
    return {"pairs": 256, "seed": 41793, "tolerance": TOLERANCE,
            "native": native_report, "pinned": pinned_report,
            "limiter_nonzero_slopes": int(np.count_nonzero(slope)), "limiter_checks": limit_reports,
            "brio_wu_initial_interface": counterexample}


def oracle_faces(q):
    ghost = np.vstack((q[0], q, q[-1]))
    h = limiter_oracle(ghost[:-2], q, ghost[2:]) / 2
    left, right = q - h, q + h
    rleft, rright = primitive_fields(left)[-2], primitive_fields(right)[-2]
    flatten = (left[:, 0] <= 0) | (right[:, 0] <= 0) | (rleft <= 0) | (rright <= 0)
    left[flatten] = q[flatten]
    right[flatten] = q[flatten]
    fl, al, _ = oracle(left)
    fr, ar, _ = oracle(right)
    maximum = np.maximum(ar[:-1], al[1:])[:, None]
    faces = np.vstack((fl[:1], (fr[:-1] + fl[1:] - maximum * (left[1:] - right[:-1])) / 2, fr[-1:]))
    return faces, float(max(al.max(), ar.max())), int(np.count_nonzero(flatten))


def independent_step(lib):
    # Preserve positive but barely supported gas pressure in the middle cell.
    # The By slope makes its right trace inadmissible and requires flattening.
    rho = np.array([1.0, 0.8, 0.6, 0.6, 0.9, 1.2, 1.1])
    p = np.array([0.3, 0.9, 0.01, 1.0, 0.6, 0.5, 0.8])
    vx = np.array([-0.1, 0.03, 0.06, 0.06, 0.2, 0.4, 0.5])
    by = np.array([-0.2, 0.1, 0.4, 0.9, 1, 0.3, -0.15])
    q = pack(rho, p, np.column_stack((vx, vx / 2, -vx / 3)),
             np.column_stack((np.full(7, 0.75), by, vx * 0.03)))
    dt = 1e-4
    faces0, speed0, flats0 = oracle_faces(q)
    stage = q - dt * len(q) * np.diff(faces0, axis=0)
    faces1, speed1, flats1 = oracle_faces(stage)
    target = 0.5 * (q + stage - dt * len(q) * np.diff(faces1, axis=0))
    balance = 0.5 * dt * (faces0[0] - faces0[-1] + faces1[0] - faces1[-1])
    result, report = solve(lib, q, dt)
    assert report["steps"] == 1 and report["retries"] == 0
    assert report["flattened"] == flats0 + flats1 > 0
    assert math.isclose(report["max_accepted_cfl"], dt * len(q) * max(speed0, speed1), rel_tol=1e-13)
    err = float(np.max(np.abs(result - target)))
    boundary_error = float(np.max(np.abs(np.array(report["boundary_change"]) - balance)))
    assert err <= TOLERANCE and boundary_error <= TOLERANCE
    assert np.count_nonzero(balance) == 7
    uniform = np.tile(q[0], (7, 1))
    preserved, _ = solve(lib, uniform, 0.02)
    assert np.array_equal(uniform, preserved)
    rc = rejection_cases(lib, q)
    return {"max_abs_one_step_error": err, "max_abs_boundary_balance_error": boundary_error,
            "flattened": report["flattened"], "nonzero_boundary_components": int(np.count_nonzero(balance)),
            "uniform_state_bitwise_preserved": True, "invalid_input_error_codes": rc}


def rejection_cases(lib, q):
    cfg, plan = Config(len(q), 1, GAMMA, 1e-4), ct.c_void_p()
    assert lib.ck_mhd1_plan_create(ct.byref(cfg), ct.byref(plan)) == 0
    rc = {}
    try:
        for name, field, value, expected in [("varying_Bx", 4, 0.74, 1),
                                               ("negative_density", 0, -1, 3),
                                               ("negative_pressure", 7, -1, 3),
                                               ("nonfinite_state", 2, math.inf, 4)]:
            bad, destination = q.copy(), np.full_like(q, 9.0)
            bad[1, field] = value
            report = Report()
            rc[name] = lib.ck_mhd1_solve(plan, field_ptr(bad), field_ptr(destination), ct.byref(report))
            assert rc[name] == expected and np.all(destination == 9.0)
        aliased, report = q.copy(), Report()
        assert lib.ck_mhd1_solve(plan, field_ptr(aliased), field_ptr(aliased), ct.byref(report)) == 0
        good, _ = solve(lib, q, 1e-4)
        assert np.array_equal(aliased, good)
    finally:
        lib.ck_mhd1_plan_destroy(plan)
    return rc


def retry_check(lib):
    # A reproducible stress case selected for a negative first Euler pressure.
    rng = np.random.default_rng(9820)
    for _ in range(381):
        rho = 10**rng.uniform(-2, 1, 7)
        p = 10**rng.uniform(-6, 1, 7)
        v = rng.uniform(-4, 4, (7, 3))
        b = rng.uniform(-3, 3, (7, 3))
    b[:, 0] = 0.75
    q = pack(rho, p, v, b)
    faces, speed, _ = oracle_faces(q)
    dt = 0.35 / (len(q) * speed)
    rejected = q - dt * len(q) * np.diff(faces, axis=0)
    p_bad = float(primitive_fields(rejected)[-2].min())
    assert p_bad < 0
    rolled_back, report = solve(lib, q, dt)
    a, first = solve(lib, q, dt / 2)
    b, second = solve(lib, a, dt / 2)
    assert report["steps"] == 2 and report["retries"] == 1
    assert first["steps"] == second["steps"] == 1
    replay_error = float(np.max(np.abs(rolled_back - b)))
    boundary_error = float(np.max(np.abs(np.array(report["boundary_change"]) -
                                          np.add(first["boundary_change"], second["boundary_change"]))))
    assert replay_error <= TOLERANCE and boundary_error <= TOLERANCE
    return {"seed": 9820, "draw_index": 380, "full_step_dt": dt, "rejected_min_pressure": p_bad,
            "accepted_steps": report["steps"], "retries": report["retries"],
            "max_abs_two_half_step_difference": replay_error,
            "max_abs_two_half_step_boundary_difference": boundary_error}


def wave_positions(q):
    n = len(q)
    centers = (np.arange(n) + 0.5) / n
    faces = np.arange(1, n) / n
    rho, pressure, by = selected_fields(q).T

    def head(window, rho_initial, threshold, find_first):
        indices = np.flatnonzero((centers >= window[0]) & (centers <= window[1]) &
                                 (np.abs(rho - rho_initial) > threshold))
        return float(centers[indices[0 if find_first else -1]])

    def steepest_fall(window, values):
        indices = np.flatnonzero((faces >= window[0]) & (faces <= window[1]))
        return float(faces[indices[np.argmin(np.diff(values)[indices])]])

    return {"left_fast_head": head((0.26, 0.38), 1, 0.001, True),
            "left_compound_transition": steepest_fall((0.44, 0.54), by),
            "contact": steepest_fall((0.54, 0.60), rho),
            "right_slow_shock": steepest_fall((0.60, 0.70), pressure),
            "right_fast_head": head((0.83, 0.93), 0.125, 0.0001, False)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="read and verify local pinned C source")
    parser.add_argument("--output", type=Path, help="write JSON results")
    parser.add_argument("--profile", type=Path, help="write the 1024-cell profile as CSV")
    parser.add_argument("--quick", action="store_true", help="use a 4096-cell reference for a smoke check")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="ck-mhd1-") as d:
        lib, meta = build(Path(d), args.source)
        probe_results = probes(lib)
        checks = {"independent_step": independent_step(lib), "retry": retry_check(lib)}
        brio, fields = cases(lib, args.quick)
    brio["setup"] = {"length": 1, "initial_jump": 0.5, "gamma": GAMMA,
                     "mu0": 1, "time": 0.1, "boundary": "outflow", "target_cfl": 0.35,
                     "max_stage_cfl": 0.45, "initial_states": brio_wu(2).tolist()}
    heads = oracle(brio_wu(2))[1]
    brio["undisturbed_state_fast_head_positions"] = [0.5 - float(heads[0]) * 0.1,
                                                    0.5 + float(heads[1]) * 0.1]
    for n, q in fields.items():
        brio["n"][n]["wave_positions"] = wave_positions(q)
    report = {"build": meta, "field_order": FIELDS, "probe_results": probe_results,
              "checks": checks, "brio_wu": brio}
    if args.profile:
        data = fields[1024]
        x = (np.arange(len(data)) + 0.5) / len(data)
        p = primitive_fields(data)[-2]
        np.savetxt(args.profile, np.column_stack((x, data, p)), fmt="%.17g", delimiter=",",
                   header=",".join(["cell_center", *FIELDS, "pressure"]), comments="")
    data = json.dumps(report, indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(data)
    else:
        print(data, end="")


if __name__ == "__main__":
    main()
