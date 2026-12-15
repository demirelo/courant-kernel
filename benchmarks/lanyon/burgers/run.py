#!/usr/bin/env python3
"""Check and benchmark the local nonlinear finite-volume Burgers solvers."""
import argparse
import ctypes as ct
from dataclasses import dataclass
import hashlib
import json
import math
import os
from pathlib import Path
import runpy
import shlex
import statistics
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SHARED = runpy.run_path(str(HERE.parent / "wave1/run.py"))
PDouble = SHARED["PDouble"]
buffer, check, digest = (SHARED[key] for key in ("buffer", "check", "digest"))
METHODS = SHARED["METHODS"]
PIN = "dd9b081228ea598daa1a097726a84246f94c075d"
SOURCE = "inviscid_burgers_1d.c"
SOURCE_SHA = "f045ea7f2355527cf8c3f38f5d922c3b120d9a586959ab8d31e6d3f416789f43"
BLOB_SHA = "65d41a190456f818357605918dd62dd8d69457a4"
URL = f"https://raw.githubusercontent.com/lanyonai/BurgersEquation/{PIN}/implementations/{SOURCE}"
TOL = 1e-11


class Config(ct.Structure):
    _fields_ = [("cells", ct.c_size_t), ("length", ct.c_double), ("speed_bound", ct.c_double),
                ("final_time", ct.c_double), ("cfl", ct.c_double), ("periodic", ct.c_int)]


@dataclass(frozen=True)
class Case:
    name: str
    periodic: bool
    t: float
    min_order: float


CASES = [
    Case("sine_pre_shock", True, 0.08, 1.4),
    Case("sine_shocked", True, 0.30, 0.65),
    Case("pulse_shock_before_fan", False, 0.25, 0.65),
    Case("pulse_shock_after_fan", False, 0.75, 0.65),
]


def config(case, n):
    return Config(n, 1.0, 1.0, case.t, 0.3, int(case.periodic))


def sine_initial(n):
    # Exact average of sin(2πx) on a uniform cell.
    x = (np.arange(n) + 0.5) / n
    return np.sin(math.tau * x) * (math.sin(math.pi / n) / (math.pi / n))


def pulse_average(n, t):
    foot = 0.25
    shock = 0.5 + 0.5 * t if t <= 0.5 else 0.25 + math.sqrt(t / 2.0)
    fan_end = min(foot + t, shock)
    q = np.zeros(n)
    for i in range(n):
        lo, hi = i / n, (i+1) / n
        if t > 0.0:
            a, b = max(lo, foot), min(hi, fan_end)
            if b > a:
                q[i] += ((b-foot)**2 - (a-foot)**2) / (2 * t)
        q[i] += max(0.0, min(hi, shock) - max(lo, fan_end))
    return q * n


def sine_entropy_average(n, t):
    k = math.tau
    k_t = k * t
    # X(ξ) has positive derivative from 0 to this turning point.
    # For x≤.5 its inverse on this branch gives the left entropy state.
    turn = 0.5 if k_t <= 1 else math.acos(-1.0 / k_t) / k

    def primitive(x):
        lo, hi = 0.0, turn
        for _ in range(58):
            m = 0.5 * (lo + hi)
            if m + t * math.sin(k * m) < x:
                lo = m
            else:
                hi = m
        phase = k * (0.5 * (lo + hi))
        return -math.cos(phase) / k + 0.5 * t * math.sin(phase) ** 2

    def integral(left, right):
        result = 0.0
        if left < 0.5:
            result += primitive(min(right, 0.5)) - primitive(left)
        if right > 0.5:
            result -= primitive(1.0 - max(left, 0.5)) - primitive(1.0 - right)
        return result

    return np.array([n * integral(i/n, (i+1)/n) for i in range(n)])


def phases(case, n):
    if case.periodic:
        shock = 0.5 if case.t > 1.0 / math.tau else None
        return sine_initial(n), sine_entropy_average(n, case.t), shock
    t = case.t
    shock = 0.5 + t/2 if t <= 0.5 else 0.25 + math.sqrt(t/2)
    return pulse_average(n, 0.0), pulse_average(n, t), shock


def variation(q, periodic):
    interior = float(np.sum(np.abs(np.diff(q))))
    return interior + (abs(float(q[-1] - q[0])) if periodic else 0.0)


def inspect(lib, method, case, n):
    initial, expected, shock = phases(case, n)
    p = SHARED["plan_create"](lib, method, config(case, n))
    info = lib.ck_burgers_plan_info(p)
    check(info.steps == math.ceil(case.t * n / 0.3), "Incorrect fixed timestep")
    try:
        raw = buffer(initial)
        field = np.ctypeslib.as_array(raw)
        initial_tv = previous_tv = variation(field, case.periodic)
        previous_energy = 0.5 * float(np.mean(field**2))
        lower, upper = float(np.min(field)), float(np.max(field))
        mass = float(np.mean(field))
        boundary_sum = 0.0
        max_rise = max_energy_rise = max_excess = max_mass_error = 0.0
        steps_with_energy_rise = 0
        for step in range(info.steps):
            check(lib.ck_burgers_step(p, raw, raw) == 0, f"{case.name} failed at step {step+1}")
            boundary_sum += lib.ck_burgers_boundary_mass(p)
            now_tv = variation(field, case.periodic)
            energy = 0.5 * float(np.mean(field**2))
            max_rise = max(max_rise, now_tv - previous_tv)
            energy_rise = energy - previous_energy
            max_energy_rise = max(max_energy_rise, energy_rise)
            steps_with_energy_rise += energy_rise > 0.0
            max_mass_error = max(max_mass_error, abs(float(np.mean(field)) - mass - boundary_sum))
            max_excess = max(max_excess, lower - float(np.min(field)), float(np.max(field)) - upper)
            previous_tv, previous_energy = now_tv, energy

        whole = buffer([math.nan] * n)
        check(lib.ck_burgers_solve(p, buffer(initial), whole) == 0 and list(whole) == list(raw),
              "Complete solve and individual steps differ")
        check(abs(lib.ck_burgers_boundary_mass(p) - boundary_sum) <= TOL,
              "Per-step and full-solve boundary integrals differ")
        errors = np.abs(field - expected)
        located_shock = (int(np.argmax(field[:-1] - field[1:])) + 1) / n if shock else None
        shock_error = abs(located_shock - shock) * n if shock else None
        report = {"steps": info.steps, "dt": info.dt, "initial_tv": initial_tv, "final_tv": previous_tv,
                  "l1": float(np.mean(errors)), "l2": float(np.sqrt(np.mean(errors**2))),
                  "linf": float(np.max(errors)), "analytic_shock": shock, "numerical_shock": located_shock,
                  "shock_error_cell_widths": shock_error, "max_step_tv_rise": max_rise,
                  "max_step_energy_rise": max_energy_rise, "steps_with_energy_rise": steps_with_energy_rise,
                  "max_boundary_adjusted_mass_error": max_mass_error,
                  "integrated_boundary_flux": boundary_sum, "max_box_violation": max_excess,
                  "initial_mass": mass, "final_mass": float(np.mean(field)),
                  "analytic_final_mass": float(np.mean(expected)), "final_samples": list(field),
                  "analytic_final_samples": list(expected)}
        return report
    finally:
        lib.ck_burgers_plan_destroy(p)


def independent_euler(q, cfg, info):
    a = np.r_[q[-1] if cfg.periodic else q[0], q]
    b = np.r_[q, q[0] if cfg.periodic else q[-1]]
    back, ahead = np.diff(a), np.diff(b)
    slope = np.where(np.sign(back) == np.sign(ahead),
                     np.sign(back) * np.minimum(abs(back), abs(ahead)), 0.0)
    left, right = q - 0.5 * slope, q + 0.5 * slope
    l = np.r_[right[-1] if cfg.periodic else q[0], right]
    r = np.r_[left, left[0] if cfg.periodic else q[-1]]
    f = 0.25 * (l*l + r*r) - 0.5 * np.maximum(abs(l), abs(r)) * (r-l)
    return q - (info.dt / info.dx) * np.diff(f), f[0] - f[-1]


def stencil(lib):
    cases = [np.array([0.81, 0.52, 0.07, 0, 0, -0.1, -0.4, -0.1]),
             np.array([0, 0, 0, -0.42, 0.29, 1.0, 0.51, 0.33])]
    results = {}
    for method, name in enumerate(METHODS):
        stencil_delta = mass_delta = largest_boundary_flux = 0.0
        for q in cases:
            for periodic in (0, 1):
                p = SHARED["plan_create"](lib, method, Config(len(q), 1.3, 1.0, 0.027, 0.3, periodic))
                info = lib.ck_burgers_plan_info(p)
                try:
                    s1, b1 = independent_euler(q, Config(len(q), 1.3, 1.0, 0.027, 0.3, periodic), info)
                    s2, b2 = independent_euler(s1, Config(len(q), 1.3, 1.0, 0.027, 0.3, periodic), info)
                    want = 0.5*q + 0.5*s2
                    want_mass = 0.5 * info.dt * (b1+b2)
                    out = buffer([math.nan] * len(q))
                    check(lib.ck_burgers_step(p, buffer(q), out) == 0, "Stencil call failed")
                    stencil_delta = max(stencil_delta, float(np.max(abs(np.array(out) - want))))
                    mass_delta = max(mass_delta, abs(want_mass - lib.ck_burgers_boundary_mass(p)))
                    largest_boundary_flux = max(largest_boundary_flux, abs(want_mass))
                    check(abs(info.dx * sum(np.array(out) - q) - want_mass) < 2e-15,
                          "Independent nonzero boundary mass failed")
                    expect_out, expect_mass = list(out), lib.ck_burgers_boundary_mass(p)
                    check(lib.ck_burgers_step(p, buffer([math.inf] * len(q)), out) == 3 and
                          list(out) == expect_out and lib.ck_burgers_boundary_mass(p) == expect_mass,
                          "Nonfinite errors changed output or report")
                finally:
                    lib.ck_burgers_plan_destroy(p)
        check(stencil_delta < 2e-15 and mass_delta < 2e-15 and largest_boundary_flux > 0.001,
              f"{name} independent stencil audit failed")
        results[name] = {"max_difference": stencil_delta, "max_boundary_mass_difference": mass_delta,
                         "max_boundary_mass": largest_boundary_flux}
    return results


def gate(results):
    faults, orders = [], {}
    worst_difference = 0.0
    for case in CASES:
        rows = results[case.name]
        orders[case.name] = {}
        for n, methods in rows.items():
            ck, adapted = (methods[name] for name in METHODS)
            delta = max(abs(a-b) for a, b in zip(ck["final_samples"], adapted["final_samples"]))
            worst_difference = max(worst_difference, delta)
            methods["max_ck_adapter_delta"] = delta
            for name, row in ((METHODS[0], ck), (METHODS[1], adapted)):
                for metric in ("max_step_tv_rise", "max_boundary_adjusted_mass_error", "max_box_violation"):
                    if row[metric] > TOL:
                        faults.append(f"{case.name}/{n}/{name}: {metric} exceeds 1e-11")
                if n >= 128 and (row["l1"] >= 0.04 or (row["shock_error_cell_widths"] or 0.0) > 3):
                    faults.append(f"{case.name}/{n}/{name}: analytic error or shock accuracy")
        for name in METHODS:
            coarse_l1 = rows[128][name]["l1"]
            fine_l1 = rows[512][name]["l1"]
            order = math.log(coarse_l1 / fine_l1, 4) if fine_l1 > 0 else None
            orders[case.name][name] = order
            if fine_l1 >= 1e-10 and order < case.min_order:
                faults.append(f"{case.name}/{name}: observed order below {case.min_order}")
    return faults, orders, worst_difference


def time_case(lib, case, rounds, pairs):
    cfg = config(case, 128)
    q, _, _ = phases(case, 128)
    inputs = [buffer(x) for x in (q, 0.27 + 0.41 * np.roll(q, 4), 0.15 + 0.3 * q[::-1])]
    expected = []
    for method in (0, 1):
        p = SHARED["plan_create"](lib, method, cfg)
        try:
            out = buffer([math.nan] * len(q))
            row = []
            for raw in inputs[:2]:
                check(lib.ck_burgers_solve(p, raw, out) == 0, "Baseline solve failed")
                row.append(list(out))
            expected.append(row)
        finally:
            lib.ck_burgers_plan_destroy(p)
    check(all(np.max(abs(np.array(a) - np.array(b))) <= 1e-10 for a, b in zip(*expected)),
          "Timing fields differ by more than 1e-10")
    samples = SHARED["time_pair"](lib, cfg, inputs, expected, rounds, pairs)
    for mode in samples.values():
        ratios = [row["lanyon_adapter_ns"] / row["ck_ns"] for row in mode["samples"]]
        quartiles = statistics.quantiles(ratios, n=4, method="inclusive")
        mode["paired_adapter_over_ck_iqr"] = [quartiles[0], quartiles[2]]
    return samples


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--rounds", type=int, default=20)
    parser.add_argument("--pairs", type=int, default=8)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.rounds < 2 or args.rounds % 2 or args.pairs < 1:
        parser.error("Use a positive even --rounds and a positive --pairs")
    cc = shlex.split(os.environ.get("CC", "cc"))
    results, timings = {}, {}
    files = sorted([*HERE.glob("*.c"), *ROOT.glob("solver/burgers*"), Path(__file__).resolve(),
                    HERE.parent / "wave1/run.py", HERE.parent / "fv/run.py"])
    hashes = {str(p.relative_to(ROOT)): digest(p.read_bytes()) for p in files}
    with TemporaryDirectory(prefix="ck-burgers-") as tmp:
        directory = Path(tmp)
        if args.source_dir:
            data = (args.source_dir / SOURCE).read_bytes()
        else:
            with urlopen(URL, timeout=30) as response:
                data = response.read()
        git_object = f"blob {len(data)}\0".encode() + data
        check(digest(data) == SOURCE_SHA and hashlib.sha1(git_object).hexdigest() == BLOB_SHA,
              "Pinned Burgers source hashes did not match")
        verified = directory / "verified"
        verified.mkdir()
        (verified / SOURCE).write_bytes(data)
        src = [ROOT / "solver/burgers.c", HERE / "adapter.c", HERE / "timing.c"]
        lib = SHARED["compile_library"](directory, verified, cc, "burgers", src, {SOURCE: SOURCE_SHA})
        SHARED["setup"](lib, "ck_burgers", Config)
        lib.ck_burgers_step.argtypes = [ct.c_void_p, PDouble, PDouble]
        lib.ck_burgers_step.restype = ct.c_int
        lib.ck_burgers_boundary_mass.argtypes = [ct.c_void_p]
        lib.ck_burgers_boundary_mass.restype = ct.c_double
        stencils = stencil(lib)
        for case in CASES:
            results[case.name] = {}
            for n in (64, 128, 256, 512):
                methods = {name: inspect(lib, method, case, n) for method, name in enumerate(METHODS)}
                results[case.name][n] = methods
                ck = methods["ck"]
                print(case.name, n, ck["steps"], ck["l1"], ck["shock_error_cell_widths"],
                      ck["max_step_tv_rise"], ck["max_step_energy_rise"], flush=True)
        faults, convergence, worst_difference = gate(results)
        if not args.verify_only and not faults and worst_difference <= 1e-10:
            for case in CASES:
                timing = time_case(lib, case, args.rounds, args.pairs)
                timings[case.name] = timing
                print(case.name, {mode: row["paired_median_adapter_over_ck"]
                                  for mode, row in timing.items()}, flush=True)

    check(hashes == {str(p.relative_to(ROOT)): digest(p.read_bytes()) for p in files},
          "Local source changed during run")
    summary = {**SHARED["metadata"](cc, args.rounds, args.pairs), "upstream_pin": PIN,
               "upstream_source": URL, "upstream_sha256": SOURCE_SHA, "upstream_blob_sha1": BLOB_SHA,
               "source_hashes": hashes, "tolerance": TOL, "max_ck_adapter_delta": worst_difference,
               "cases": results, "convergence_128_to_512": convergence, "max_stencil_errors": stencils,
               "failures": faults, "timings": timings}
    if args.out:
        args.out.write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    if faults:
        raise SystemExit("\n".join(faults))


if __name__ == "__main__":
    main()
