"""Check small MHD2 cases and add diagnostics from the frozen results."""

import argparse
import ctypes as ct
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from probe import compile_shared, reference, scaled_error, states
from run import CH, FLAGS, GAMMA, HERE, ROOT, Config, OBSERVER, PTR, Report, configure, pressure, require

OK, INADMISSIBLE, STEP_FAILED = 0, 3, 5
RHO, ENERGY, PSI = 0, 7, 8
TOLERANCE = 1e-12


def build(folder):
    lib = configure(compile_shared(folder, ROOT / "solver/mhd2_audit.c", "mhd2_audit"))
    for name in ("ck_mhd2_audit_physical", "ck_mhd2_audit_face"):
        call = getattr(lib, name)
        call.argtypes = [PTR, ct.c_int, ct.POINTER(ct.c_double), PTR]
        call.restype = None
    lib.ck_mhd2_audit_attempts.argtypes = [PTR, ct.c_double, PTR, ct.POINTER(Report)]
    lib.ck_mhd2_audit_attempts.restype = ct.c_int
    return lib


def pack(rho, vel, magnetic, thermal, psi=0.0):
    rho = np.asarray(rho)
    total = thermal / (GAMMA - 1) + 0.5 * (rho * np.sum(vel**2, axis=-1) + np.sum(magnetic**2, axis=-1))
    return np.concatenate((rho[..., None], rho[..., None] * vel, magnetic,
                           total[..., None], np.broadcast_to(psi, rho.shape)[..., None]), axis=-1)


def admissible(q):
    return np.all(q[..., RHO] > 0) and np.all(pressure(q) > 0) and np.all(np.isfinite(q))


def reference_rhs(q):
    """Use explicit periodic interface arrays and the independent NumPy flux."""
    n = len(q)
    rhs, max_speeds, flattened = np.zeros_like(q), [], 0
    for coordinate, axis in enumerate((1, 0)):
        a = q - np.roll(q, 1, axis=axis)
        b = np.roll(q, -1, axis=axis) - q
        slope = np.where(np.sign(a) == np.sign(b), np.sign(a) * np.minimum(np.abs(a), np.abs(b)), 0)
        low, high = q - 0.5 * slope, q + 0.5 * slope
        bad = (low[..., RHO] <= 0) | (high[..., RHO] <= 0) | (pressure(low) <= 0) | (pressure(high) <= 0)
        flattened += np.count_nonzero(bad)
        low[bad] = high[bad] = q[bad]
        right = np.roll(low, -1, axis=axis)
        left = high
        fl, al = reference(left.reshape(-1, 9), coordinate, CH)
        fr, ar = reference(right.reshape(-1, 9), coordinate, CH)
        speed = np.maximum(al, ar)[:, None]
        flux = (0.5 * (fl + fr) - 0.5 * speed * (right - left).reshape(-1, 9)).reshape(q.shape)
        rhs += (np.roll(flux, 1, axis=axis) - flux) * n
        max_speeds.append(float(np.max(speed)))
    return rhs, n * sum(max_speeds), int(flattened)


def reference_step(q, dt):
    rhs, c0, flats0 = reference_rhs(q)
    first = q + dt * rhs
    first_pressure = float(np.min(pressure(first)))
    if not admissible(first):
        return None, {"trigger": "first Euler positivity", "first_min_pressure": first_pressure}
    rhs1, c1, flats1 = reference_rhs(first)
    result = {"stage_cfl": dt * c1, "max_cfl": dt * max(c0, c1),
              "first_min_pressure": first_pressure, "flattened": flats0 + flats1}
    if dt * c1 > 0.45:
        return None, {**result, "trigger": "second-stage Courant sum"}
    second = first + dt * rhs1
    final = 0.5 * q + 0.5 * second
    if not (admissible(second) and admissible(final)):
        return None, {**result, "trigger": "second Euler positivity"}
    return final, result


def execute(lib, q, t, workers=1, watch=False):
    sentinel = -456.0
    out = np.full_like(q, sentinel)
    report = Report()
    report.steps = 177
    cfg = Config(len(q), workers, t)
    times = []

    @OBSERVER
    def observe(_step, time, _q, _n, _context):
        times.append(time)

    arguments = (ct.byref(cfg), PTR(q.ctypes.data), PTR(out.ctypes.data), ct.byref(report))
    status = lib.ck_mhd2_solve_observed(*arguments, observe, None) if watch else lib.ck_mhd2_solve(*arguments)
    data = {key: getattr(report, key) for key, _ in Report._fields_}
    data["status"] = status
    if watch:
        data["accepted_times"] = times
    if status != OK:
        data["output_unmodified"] = bool(np.all(out == sentinel))
        data["report_unmodified"] = report.steps == 177
    return out, data


def probes(lib):
    rng = np.random.default_rng(41793)
    reports = {}
    for axis, name in enumerate(("x", "y")):
        pairs = np.ascontiguousarray(states(rng)[:, :2])
        fl, al = reference(pairs[:, 0], axis, CH)
        fr, ar = reference(pairs[:, 1], axis, CH)
        ref_speed = np.maximum(al, ar)
        jump = ref_speed[:, None] * (pairs[:, 1] - pairs[:, 0])
        exact = np.stack((0.5 * (fr - fl - jump), 0.5 * (fr - fl + jump)), axis=1)
        computed = np.empty_like(exact)
        speeds = np.empty_like(ref_speed)
        for i, pair in enumerate(pairs):
            speed = ct.c_double()
            lib.ck_mhd2_audit_face(PTR(pair.ctypes.data), axis, ct.byref(speed), PTR(computed[i].ctypes.data))
            speeds[i] = speed.value
        left_error, right_error = np.max(scaled_error(computed, exact), axis=(0, 2))
        speed_error = float(np.max(scaled_error(speeds, ref_speed)))
        require(max(left_error, right_error, speed_error) <= TOLERANCE, f"Native {name} LF probe disagrees")
        reports[name] = {"pairs": len(pairs), "native_lf_speed_scaled_max": speed_error,
                         "native_left_fluctuation_scaled_max": float(left_error),
                         "native_right_fluctuation_scaled_max": float(right_error),
                         "native_interface_speeds_above_cleaning": int(np.count_nonzero(speeds > CH))}

    # With zero magnetic field and psi, the bound equals |u_i| + sqrt(gamma * p/rho).
    velocity = np.array([4.0, -5.0, 0.6])
    q = pack(1.0, velocity, np.zeros(3), 3.0)
    for axis, name in enumerate(("x", "y")):
        s, flux = ct.c_double(), np.empty(9)
        lib.ck_mhd2_audit_physical(PTR(q.ctypes.data), axis, ct.byref(s), PTR(flux.ctypes.data))
        exact_speed = abs(velocity[axis]) + math.sqrt(5)
        exact_momentum_flux = velocity[axis] * velocity + 3 * np.eye(3)[axis]
        expected = np.r_[velocity[axis], exact_momentum_flux, np.zeros(3), (q[ENERGY] + 3) * velocity[axis], 0]
        error = float(np.max(scaled_error(flux, expected)))
        require(s.value > CH and abs(s.value - exact_speed) <= TOLERANCE and error <= TOLERANCE,
                "Hand-computed fast speed or ordinary flux disagrees")
        reports[name]["zero_field_fast_case"] = {"native_speed": s.value, "expected_speed": exact_speed,
                                                 "flux_scaled_max": error}
    return reports


def flattening_and_step(lib):
    n = 5
    q = np.broadcast_to(pack(1.0, np.zeros(3), np.zeros(3), 1.0), (n, n, 9)).copy()
    # The middle cell is admissible, but its high x trace has negative pressure.
    q[2, 1:4, 1] = [0.0, 1.0, 2.0]
    q[2, 1:4, ENERGY] = [1.5, 0.51, 2.15]
    # Exercise y, out-of-plane and cleaning fluxes without removing the flattening case.
    q[0, 0] = pack(1.0, np.array([2.5, -3.0, 0.3]), np.array([0.3, -0.2, 0.1]), 0.9, 0.025)
    dt = 0.001
    expected, oracle = reference_step(q, dt)
    a, serial = execute(lib, q, dt)
    b, parallel = execute(lib, q, dt, workers=8)
    require(all(run["status"] == OK and run["steps"] == 1 and run["retries"] == 0
                and run["flattened"] == oracle["flattened"] > 0 for run in (serial, parallel)),
            "Solver did not flatten the expected number of traces")
    error = float(np.max(scaled_error(b, expected)))
    drift = float(np.max(np.abs(np.mean(b - q, axis=(0, 1)))))
    require(error <= TOLERANCE and drift <= TOLERANCE and np.array_equal(a, b),
            "Independent SSPRK2 step, partition equality or conservation failed")
    return {"dt": dt, "independent_step_scaled_max": error, "conserved_mean_max_drift": drift,
            "serial": serial, "parallel": parallel, "independent": oracle}


def psi_case(amplitude):
    q = np.broadcast_to(pack(1.0, np.zeros(3), np.zeros(3), 1.0), (5, 5, 9)).copy()
    q[:, 2, PSI] = amplitude
    return q


def retry_case(lib, q, reason):
    _, c0, _ = reference_rhs(q)
    dt = 0.35 / c0
    current, time = q, 0.0
    rejected, accepted = [], []
    while time < dt:
        rate = reference_rhs(current)[1]
        remaining = dt - time
        interval = min(remaining, 0.35 / rate)
        for _ in range(13):
            following, info = reference_step(current, interval)
            if following is not None:
                break
            rejected.append({"start": time, "dt": interval, **info})
            interval *= 0.5
        require(following is not None and len(accepted) < 10, "Independent retry replay stalled")
        time = dt if interval == remaining else time + interval
        accepted.append({"time": time, "dt": interval, **info})
        current = following

    require(rejected and rejected[0]["trigger"] == reason, f"Fixture did not trigger {reason}")
    require(accepted[0]["time"] == 0.5 * dt, "First accepted interval was not halved")
    out, progress = execute(lib, q, dt, workers=8, watch=True)
    require(progress["status"] == OK, "Retry did not complete")
    expected_times = [0, *(item["time"] for item in accepted)]
    require(progress["retries"] == len(rejected) and progress["steps"] == len(accepted)
            and np.allclose(progress["accepted_times"], expected_times, atol=1e-15, rtol=0),
            "Driver did not accept the expected retried intervals")
    require(progress["max_stage_cfl"] <= 0.45, "Accepted CFL exceeded 0.45")
    gap = float(np.max(scaled_error(out, current)))
    require(gap <= TOLERANCE, "Retry result disagrees with independent replay")
    return {"full_interval": dt, "rejected_attempts": rejected, "accepted_intervals": accepted,
            "native": progress, "independent_replay_scaled_max": gap}


def retry_cap_and_input(lib):
    q = psi_case(1e6)
    dt = 0.35 / reference_rhs(q)[1]
    half = dt * 2**-12
    _, final_try = reference_step(q, half)
    require(final_try.get("trigger") == "first Euler positivity", "Retry-limit case lacks negative pressure")
    out, report = execute(lib, q, dt)
    require(report["status"] == STEP_FAILED and report["output_unmodified"] and report["report_unmodified"],
            "Public API did not preserve its outputs at the retry limit")
    private_report = Report()
    code = lib.ck_mhd2_audit_attempts(PTR(q.ctypes.data), dt, PTR(out.ctypes.data), ct.byref(private_report))
    require(code == STEP_FAILED and private_report.steps == 0 and private_report.retries == 12,
            "Private report did not record exactly 12 retries")
    result = {"status": code, "steps": private_report.steps, "retries": private_report.retries,
              "last_retry_dt": half, "last_attempt": final_try, "public": report}
    rejected = {}
    for label, energy in (("zero_pressure", 0.0), ("negative_pressure", -1.0)):
        q = psi_case(0.0)
        q[2, 2, ENERGY] = energy
        _, report = execute(lib, q, 0.01)
        require(report["status"] == INADMISSIBLE and report["output_unmodified"] and report["report_unmodified"],
                f"Public API did not reject {label}")
        rejected[label] = report
    return result, rejected


def archived_diagnostics():
    path = HERE / "results.json"
    evidence = path.read_bytes()
    result = json.loads(evidence)
    require(not result["gates_pass"] and "half-turn symmetry" in result["cases"][-1]["gate_failures"],
            "Expected frozen primary half-turn failure is absent")
    require(all(case["source_hashes"][name] == hashlib.sha256((ROOT / "solver" / name).read_bytes()).hexdigest()
                for case in result["cases"] for name in ("mhd2.c", "mhd2.h", "mhd2_flux.h")),
            "Current native solver differs from frozen source digests")
    keys = ("n", "psi_l1", "psi_linf", "centered_div_b_l1", "centered_div_b_linf", "glm_last_dt",
            "glm_centered_residual_l1", "glm_centered_residual_linf", "max_stage_cfl", "gate_failures")
    cases = []
    for case in result["cases"]:
        scale = CH**2 * case["centered_div_b_l1"]
        cases.append({**{key: case[key] for key in keys}, "endpoint_glm_scale_l1": scale,
                      "diagnostic_to_endpoint_scale": case["glm_centered_residual_l1"] / scale})
    return {"frozen_sha256": hashlib.sha256(evidence).hexdigest(), "primary_gates_pass": result["gates_pass"],
            "glm_residual": "(psi_T - psi_prev)/dt + (c_h^2/2)*(D_h B_T + D_h B_prev)",
            "diagnostic_scale": "c_h^2 * mean(abs(D_h B_T))", "cases": cases}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    options = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="ck-mhd2-audit-") as temp:
        lib = build(Path(temp))
        psi = psi_case(0.0)
        psi[..., ENERGY] = 9.0
        dt = 0.35 / reference_rhs(psi)[1]
        psi[:, 2, PSI] = (0.945 * math.sqrt(18)) / (2.5 * dt)
        cap, invalid = retry_cap_and_input(lib)
        checks = {"native_probes": probes(lib), "independent_step": flattening_and_step(lib),
                  "pressure_retry": retry_case(lib, psi_case(40.0), "second Euler positivity"),
                  "cfl_retry": retry_case(lib, psi, "second-stage Courant sum"),
                  "retry_cap": cap, "invalid_pressure": invalid}
    compiler = subprocess.check_output([os.environ.get("CC", "clang"), "--version"], text=True).splitlines()[0]
    evidence = {"compiler": compiler, "flags": FLAGS, "small_case_checks": checks,
                "archived_diagnostics": archived_diagnostics()}
    options.output.write_text(json.dumps(evidence, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
