"""Verify viscous Burgers accuracy, stage diagnostics, public probes and translations."""

import argparse
import ctypes as ct
from fractions import Fraction
import json
import math
from pathlib import Path
import struct
from tempfile import TemporaryDirectory

import numpy as np

import fixtures
import native
import reference


FIELD_TOL = 1e-11
MEAN_TOL = 1e-12
PHYSICAL_TOL = 1e-11
RATIONAL_TOL = 1e-12
GUARDED = ("generated", "iso_guarded", "full_guarded")
RAW = ("iso_raw", "full_raw")
MINIMUM_ORDER = 1.5


def config(n, b):
    cfg = native.config(n, b)
    nu, bound = Fraction(1, 64), abs(Fraction(b)) + Fraction(1, 4)
    steps = math.ceil(Fraction(1, 4) * (3 * bound * n + 2 * nu * n**2) / Fraction(9, 10))
    native.require(cfg.n == n and cfg.steps == steps and cfg.dt == fixtures.TIME / steps
                   and cfg.viscosity == float(nu) and cfg.speed_bound == float(bound), "Incorrect fixed timing schedule")
    return cfg


def exact_bound(cfg):
    dt, nu, speed = map(Fraction.from_float, (cfg.dt, cfg.viscosity, cfg.speed_bound))
    value = dt * (3 * speed * cfg.n + 2 * nu * cfg.n**2)
    native.require(dt >= 0 and nu > 0 and speed >= 0 and 0 <= value <= 1, "The exact stored step bound fails")
    return [value.numerator, value.denominator]


def max_gap(a, b):
    return float(np.max(abs(a - b)))


def tv(q):
    return float(np.abs(q - np.roll(q, 1)).sum())


def plain_solve(lib, provider, cfg, initial, *, sentinel=np.nan, observer=None):
    out, stats = np.full_like(initial, sentinel), native.Stats()
    start = native.field_sha256(initial)
    solve = getattr(lib, native.PROVIDERS[provider])
    callback = native.Observer() if observer is None else observer
    status = solve(ct.byref(cfg), native.pointer(initial), native.pointer(out), ct.byref(stats), callback, None)
    native.require(native.field_sha256(initial) == start, f"{provider} changed its input")
    return status, out, stats


def verify_work(stats, cfg):
    native.require(stats.steps == cfg.steps and stats.rhs_evaluations == 2 * cfg.steps
                   and math.isfinite(stats.time) and abs(stats.time - cfg.steps * cfg.dt) < 1e-14,
                   "Native work or time differs from the fixed schedule")
    native.require(stats.boundary_mass == stats.first_stage_flux == stats.second_stage_flux == 0.0,
                   "Periodic solve reported boundary transport")


def execute(lib, provider, cfg, initial, oracle=None, *, plain=False, strict_sign=0):
    exact_bound(cfg)
    n, steps = cfg.n, cfg.steps
    native.require(initial.shape == (n,) and initial.dtype == np.float64 and initial.flags.c_contiguous,
                   "Initial data do not use one contiguous float64 periodic line")
    lower, upper = float(initial.min()), float(initial.max())
    native.require(math.isfinite(lower) and math.isfinite(upper) and max(abs(lower), abs(upper)) <= cfg.speed_bound,
                   "Initial data violate their finite speed bound")
    min_signed_cell = lower if strict_sign > 0 else -upper if strict_sign < 0 else None
    initial_hash, initial_mean, initial_tv = native.field_sha256(initial), float(initial.mean()), tv(initial)
    base_tv, euler_tv = initial_tv, initial_tv
    out, stats = np.full_like(initial, np.nan), native.Stats()
    phases = {phase: {"count": 0, "max_mean_drift": 0.0, "max_range_excess": 0.0, "max_tv_growth": 0.0,
                      "max_reference_gap": None if oracle is None else 0.0} for phase in (1, 2, 3)}
    errors = []
    count, zero_faces, observed_final = 0, 0, None

    @native.StageObserver
    def observe(step, phase, data, cells, _context):
        nonlocal count, observed_final, base_tv, euler_tv, zero_faces, min_signed_cell
        try:
            ordinal = (0, 0) if count == 0 else ((count - 1) // 3 + 1, (count - 1) % 3 + 1)
            native.require(cells == n and bool(data) and (step, phase) == ordinal and step <= steps,
                           f"Wrong observed step/phase {step}/{phase}")
            count += 1
            q = np.ctypeslib.as_array(data, (n,))
            low, high = float(q.min()), float(q.max())
            native.require(math.isfinite(low) and math.isfinite(high), f"{provider} returned a nonfinite stage")
            if min_signed_cell is not None:
                min_signed_cell = min(min_signed_cell, low if strict_sign > 0 else -high)
                native.require(min_signed_cell > 0, "The timing path did not retain a strictly signed cell bound")
            if phase == 1 or (phase == 3 and step < steps) or phase == 0:
                if not strict_sign:
                    zero_faces += reference.zero_pair_count(q)
            if phase == 0:
                native.require(native.field_sha256(q) == initial_hash, "Initial observation changed input data")
                return 0
            row = phases[phase]
            row["count"] += 1
            row["max_mean_drift"] = max(row["max_mean_drift"], abs(float(q.mean()) - initial_mean))
            row["max_range_excess"] = max(row["max_range_excess"], lower - low, high - upper)
            current_tv = tv(q)
            bound = base_tv if phase == 1 else euler_tv if phase == 2 else min(base_tv, 0.5 * (base_tv + euler_tv))
            row["max_tv_growth"] = max(row["max_tv_growth"], current_tv - bound, current_tv - initial_tv)
            if phase in (1, 2):
                euler_tv = current_tv
            else:
                base_tv = current_tv
            if oracle is not None:
                row["max_reference_gap"] = max(row["max_reference_gap"], max_gap(q, oracle[step - 1, phase - 1]))
            if phase == 3 and step == steps:
                observed_final = native.field_sha256(q)
            return 0
        except Exception as error:
            errors.append(error)
            return 1

    solve = getattr(lib, native.OBSERVED_PROVIDERS[provider])
    status = solve(ct.byref(cfg), native.pointer(initial), native.pointer(out), ct.byref(stats), observe, None)
    if errors:
        raise errors[0]
    native.require(status == 0 and count == 1 + 3 * steps, f"{provider} returned {status} or missed stage data")
    verify_work(stats, cfg)
    out_hash = native.field_sha256(out)
    native.require(out_hash == observed_final and native.field_sha256(initial) == initial_hash,
                   f"{provider} changed the input or did not write the observed endpoint")
    drift, excess, growth = (max(row[key] for row in phases.values())
                             for key in ("max_mean_drift", "max_range_excess", "max_tv_growth"))
    max_reference = None if oracle is None else max(row["max_reference_gap"] for row in phases.values())
    native.require(drift <= MEAN_TOL and max(excess, growth) <= PHYSICAL_TOL,
                   f"{provider} exceeded mean, range or TV limits: {phases}")
    native.require(max_reference is None or max_reference <= FIELD_TOL, f"{provider} disagrees with face flux oracle")
    plain_hash = None
    if plain:
        raw_status, raw_out, work = plain_solve(lib, provider, cfg, initial)
        native.require(raw_status == 0 and np.array_equal(raw_out.view(np.uint64), out.view(np.uint64)),
                       f"Plain and observed {provider} endpoints differ in binary64 bits")
        verify_work(work, cfg)
        native.require(work.time == stats.time, "Plain and observed solve times differ")
        plain_hash = native.field_sha256(raw_out)
    return {"initial_sha256": initial_hash, "final_sha256": out_hash, "plain_sha256": plain_hash,
            "plain_observed_bits_match": True if plain else None, "max_range_excess": excess, "max_mean_drift": drift,
            "max_tv_growth": growth, "initial_tv": initial_tv, "final_tv": tv(out), "zero_pair_faces": zero_faces,
            "min_signed_cell": min_signed_cell, "max_reference_field_gap": max_reference, "phase_checks": phases,
            "observed_frames": count, "steps": steps, "rhs_evaluations": stats.rhs_evaluations}, out


def oracle_zero_faces(initial, states):
    return (reference.zero_pair_count(initial) + sum(reference.zero_pair_count(x) for x in states[:, 0])
            + sum(reference.zero_pair_count(x) for x in states[:-1, 2]))


def methods(lib, initial, cfg, providers, oracle=None, *, plain=False, strict_sign=0):
    rows, fields = {}, {}
    for provider in providers:
        rows[provider], fields[provider] = execute(lib, provider, cfg, initial, oracle, plain=plain, strict_sign=strict_sign)
    gaps = {k: max_gap(fields["generated"], q) for k, q in fields.items() if k != "generated"}
    for prefix in ("iso", "full"):
        raw, guard = f"{prefix}_raw", f"{prefix}_guarded"
        if raw in fields and guard in fields:
            gaps[f"{raw}_vs_guarded"] = max_gap(fields[raw], fields[guard])
            native.require(np.array_equal(fields[raw].view(np.uint64), fields[guard].view(np.uint64)),
                           f"Guard changed {prefix} solution bits on a nonzero-face run")
    native.require(max(gaps.values()) <= FIELD_TOL, f"Viscous implementations differ: {gaps}")
    return {"n": cfg.n, "dt": cfg.dt, "steps": cfg.steps, "time": cfg.dt * cfg.steps, "viscosity": cfg.viscosity,
            "speed_bound": cfg.speed_bound, "step_bound": exact_bound(cfg), "providers": rows, "max_final_gaps": gaps}, fields


def rational_inputs():
    for n in (1, 2, 3, 5):
        for label, value in (("zero", 0), ("positive_constant", Fraction(1, 4)), ("negative_constant", Fraction(-1, 4))):
            yield label, [Fraction(value)] * n, Fraction(1, 64), Fraction(1, 64), Fraction(3, 4)
    for n in (2, 3, 5):
        yield "signed", fixtures.signed_rational(n), Fraction(1, 64), Fraction(1, 64), Fraction(3, 4)
    for n in (3, 5):
        yield "pulse", [Fraction(1, 2)] + [Fraction(0)] * (n - 1), Fraction(1, 64), Fraction(1, 64), Fraction(1, 2)
    for n, dt, nu, bound in ((1, 1, Fraction(1, 8), Fraction(1, 4)), (2, Fraction(1, 2), Fraction(1, 16), Fraction(1, 4)),
                             (4, Fraction(1, 2), Fraction(1, 64), Fraction(1, 8))):
        yield "equality", [bound * (-1)**i for i in range(n)], Fraction(dt), nu, bound
    for n in (1, 2):
        yield "pure_averaging", [Fraction(0)] * n, Fraction(32, n**2), Fraction(1, 64), Fraction(0)


def rational_cases(lib):
    rows = []
    for name, q, dt, nu, speed in rational_inputs():
        n = len(q)
        cfg = native.Config(n, 1, float(dt), float(nu), float(speed))
        states, slopes, zero_faces = reference.rational_step(q, dt, nu)
        if name in ("equality", "pure_averaging"):
            native.require(exact_bound(cfg) == [1, 1], "The equality fixture missed the exact CFL endpoint")
        if name in ("zero", "positive_constant", "negative_constant", "pure_averaging"):
            native.require(all(stage == q for stage in states), "A constant failed the rational update")
        if name == "signed" and n >= 3:
            native.require(slopes[0] > 0, "Signed fixture has no active minmod slopes")
        if n <= 2:
            native.require(slopes == (0, 0), "Repeated neighbors produced a rational slope")
        if name == "pulse":
            native.require(zero_faces[0] > 0, "Pulse fixture has no initial zero pair")
        for previous, current in zip((q, states[0], q), states, strict=True):
            native.require(sum(current) == sum(q) and min(q) <= min(current) <= max(current) <= max(q)
                           and reference.periodic_tv(current) <= reference.periodic_tv(previous),
                           "Independent rational update failed an invariant")
        expected = np.asarray([states], dtype=np.float64)
        selected = GUARDED if any(zero_faces) else (*GUARDED, *RAW)
        result, _ = methods(lib, np.asarray(q, dtype=np.float64), cfg, selected, expected, plain=True)
        native.require(all(r["max_reference_field_gap"] <= RATIONAL_TOL for r in result["providers"].values()),
                       "Native stages fail the exact rational witness")
        mutations = {}
        if name == "signed" and n == 5:
            for mutation in ("viscosity_sign", "viscosity_factor", "dx_power", "seam", "slope"):
                wrong = np.asarray([reference.rational_step(q, dt, nu, mutation)[0]], dtype=np.float64)
                mutations[mutation] = max_gap(wrong, expected)
            native.require(min(mutations.values()) > 1e-4, "A wrong coefficient or stencil escaped the witness")
        rows.append({**result, "name": name, "initial_rational": [[x.numerator, x.denominator] for x in q],
                     "nonzero_slopes": list(slopes), "zero_pair_faces": list(zero_faces), "mutations": mutations,
                     "oracle_sha256": [native.field_sha256(x) for x in expected[0]]})
    return rows


def bits(x):
    return struct.pack("<d", x).hex()


def probe_expected(dx_left, dx_right, previous, center, following, left, right, nu):
    x_left, x_right, previous, center, following, left, right, nu = map(
        Fraction, (dx_left, dx_right, previous, center, following, left, right, nu))
    a, b = center - previous, following - center
    slope = min(a, b) if a > 0 and b > 0 else max(a, b) if a < 0 and b < 0 else 0
    alpha, jump = max(abs(left), abs(right)), right - left
    flux_jump = (right * right - left * left) / 2
    grad = jump / (x_right - x_left)
    return {"trace_left": center - slope / 2, "trace_right": center + slope / 2, "flux": center**2 / 2,
            "minus": (flux_jump - alpha * jump) / 2, "plus": (flux_jump + alpha * jump) / 2,
            "interface_state": (left + right) / 2, "gradient": grad, "viscous_flux": nu * grad}


def public_probes(lib):
    smallest = math.ulp(0.0)
    probes = {"ascending": (0.125, 0.25, -0.5, 0.0, 0.25, -0.375, 0.25),
              "descending_seam": (0.875, 1.125, 0.5, 0.25, -0.125, 0.5, -0.25),
              "extremum": (0.0, 0.5, -0.125, 0.5, 0.125, 0.5, 0.25),
              "negative_constant": (0.125, 0.25, -0.25, -0.25, -0.25, -0.25, -0.25),
              "one_zero": (0.0, 0.5, -0.25, 0.0, 0.25, -0.25, -0.0),
              "both_zero": (0.875, 1.125, 0.0, 0.0, 0.0, 0.0, -0.0)}
    for label, tiny in (("subnormal", smallest), ("tiny", 1e-300)):
        for suffix, left, right in (("up", -tiny, tiny), ("down", tiny, -tiny),
                                    ("one_positive", 0.0, tiny), ("one_negative", -tiny, -0.0)):
            probes[f"{label}_{suffix}"] = (0.875, 1.125, 0.0, 0.0, 0.0, left, right)
    rows, validators = [], {}
    nu = fixtures.VISCOSITY
    for family in ("iso", "full"):
        guards = (f"{family}_raw", f"{family}_guarded")
        for provider in guards:
            validity = [native.probe(lib, provider, nu_value, *probes["ascending"])["parameter_valid"]
                        for nu_value in (-nu, 0.0, nu)]
            native.require(validity == [False, False, True], f"{provider} does not require positive viscosity")
            validators[provider] = validity
        tiny_signed_zeros = set()
        for name, p in probes.items():
            expected = {key: float(value) for key, value in probe_expected(*p, nu).items()}
            actual = {provider: native.probe(lib, provider, nu, *p) for provider in guards}
            for provider, result in actual.items():
                native.require(result["parameter_valid"], f"{provider} rejected positive viscosity")
                for key, value in expected.items():
                    observed = result[key]
                    if name == "both_zero" and provider.endswith("_raw") and key in ("minus", "plus"):
                        native.require(math.isnan(observed), f"{provider} did not reproduce the raw zero-pair NaN")
                        continue
                    tolerance = max(4 * math.ulp(value), 2e-15 * abs(value))
                    native.require(math.isfinite(observed) and abs(observed - value) <= tolerance,
                                   f"{provider}: {name} {key} was {observed}, expected {value}")
            equivalent = all(bits(actual[guards[0]][key]) == bits(actual[guards[1]][key]) for key in expected)
            native.require(equivalent == (name != "both_zero"), f"{family} zero guard changed an ineligible pair")
            if name.startswith(("subnormal_", "tiny_")):
                tiny_signed_zeros.update(bits(actual[guards[0]][k]) for k in ("minus", "plus") if actual[guards[0]][k] == 0)
            rows.append({"family": family, "name": name, "viscosity": nu, "inputs": list(p), "expected": expected,
                         "nonzero_pair_bits_match": equivalent if name != "both_zero" else None,
                         "raw_zero_pair_nan": name == "both_zero",
                         "providers": {provider: {key: ("NaN" if isinstance(value, float) and math.isnan(value) else value)
                                                  for key, value in result.items()} for provider, result in actual.items()},
                         "split_bits": {provider: [bits(result[key]) if math.isfinite(result[key]) else "NaN"
                                                   for key in ("minus", "plus")] for provider, result in actual.items()}})
        native.require(tiny_signed_zeros == {bits(0.0), bits(-0.0)}, f"{family} tiny probes missed one signed zero")
    return {"parameter_values": [-nu, 0.0, nu], "parameter_valid": validators, "cases": rows}


def rollback_checks(lib):
    rows = []
    sentinel = -0.8125

    @native.Observer
    def abort(step, _current, _stage, _stats, _context):
        return int(step > 0)

    initial = np.asarray(fixtures.signed_rational(5), dtype=np.float64)
    nonfinite = initial.copy()
    nonfinite[2] = np.nan
    good = native.Config(5, 1, 1/64, 1/64, 3/4)
    unstable = native.Config(5, 1, 1., 1/64, 3/4)
    nextafter = native.Config(2, 1, math.nextafter(0.5, math.inf), 1/16, 1/4)
    at_bound = np.asarray([0.25, -0.25])
    invalid_nu = native.Config(5, 1, 1/64, 0., 3/4)
    wrong_bound = native.Config(5, 1, 1/64, 1/64, 1/2)
    cases = [("unstable", unstable, initial, 2, None, (*GUARDED, *RAW)),
             ("one_ulp_above_bound", nextafter, at_bound, 2, None, (*GUARDED, *RAW)),
             ("invalid_viscosity", invalid_nu, initial, 1, None, (*GUARDED, *RAW)),
             ("invalid_speed_bound", wrong_bound, initial, 1, None, (*GUARDED, *RAW)),
             ("nonfinite_input", good, nonfinite, 4, None, (*GUARDED, *RAW)),
             ("observer_abort", good, initial, 5, abort, (*GUARDED, *RAW))]
    for n in (1, 3, 5):
        zero = np.zeros(n, dtype=np.float64)
        cases.append(("raw_zero", native.Config(n, 1, 1/64, 1/64, 0.), zero, 4, None, RAW))
        if n > 1:
            pulse = zero.copy()
            pulse[0] = 1/2
            cases.append(("raw_pulse", native.Config(n, 1, 1/64, 1/64, 1/2), pulse, 4, None, RAW))
    for label, cfg, data, expected, observer, providers in cases:
        zero_faces = reference.zero_pair_count(data) if label.startswith("raw_") else None
        native.require(zero_faces is None or zero_faces > 0, "Missing zero-pair witness for rollback")
        for provider in providers:
            status, out, stats = plain_solve(lib, provider, cfg, data, sentinel=sentinel, observer=observer)
            unchanged = bool(np.array_equal(out.view(np.uint64), np.full(cfg.n, sentinel).view(np.uint64)))
            native.require(status == expected and unchanged, f"{provider} {label} failed rollback: status={status}")
            rows.append({"name": label, "provider": provider, "n": cfg.n, "status": status, "output_unchanged": unchanged,
                         "input_sha256": native.field_sha256(data), "initial_zero_pair_faces": zero_faces,
                         "steps": stats.steps, "rhs_evaluations": stats.rhs_evaluations})
    return rows


def convergence(cases):
    rows, failures = [], []
    for name in fixtures.BACKGROUNDS:
        group = [r for r in cases if r["name"] == name]
        for provider in (*GUARDED, *RAW):
            matched = [r for r in group if provider in r["providers"]]
            if not matched and provider in RAW:
                continue
            errors = [r["mean_absolute_errors"][provider] for r in matched]
            orders = [math.log2(a / b) if a > 0 and b > 0 else None for a, b in zip(errors, errors[1:])]
            increasing_accuracy = len(errors) == len(fixtures.GRIDS) and all(a > b > 0 for a, b in zip(errors, errors[1:]))
            passed = increasing_accuracy and orders[-1] >= MINIMUM_ORDER
            rows.append({"name": name, "provider": provider, "grids": [r["n"] for r in matched], "errors": errors,
                         "orders": orders, "decreasing": increasing_accuracy, "passed": passed})
            if not passed:
                failures.append(f"{name} {provider} convergence")
    return rows, failures


def run_suite(lib):
    probe_rows = public_probes(lib)
    exact_rows = rational_cases(lib)
    rollback_rows = rollback_checks(lib)
    cases = []
    for name, b in fixtures.BACKGROUNDS.items():
        for n in fixtures.GRIDS:
            cfg = config(n, b)
            initial, initial_checks = fixtures.analytic(n, b, 0.0)
            analytic, analytic_checks = fixtures.analytic(n, b, fixtures.TIME)
            analytic_mean = math.fsum(analytic) / n
            native.require(abs(analytic_mean - b) <= MEAN_TOL and abs(math.fsum(initial) / n - b) <= MEAN_TOL,
                           "Analytic fixture does not preserve its declared mean")
            oracle = reference.trajectory(initial, cfg.steps, cfg.dt, cfg.viscosity)
            zero_faces = oracle_zero_faces(initial, oracle)
            native.require(b == 0 or zero_faces == 0, "A signed analytic fixture has a zero-speed face")
            eligible = GUARDED if zero_faces else (*GUARDED, *RAW)
            row, fields = methods(lib, initial, cfg, eligible, oracle, plain=True, strict_sign=b)
            cases.append({**row, "name": name, "b": b, "oracle_zero_pair_faces": zero_faces,
                          "initial_range": [float(initial.min()), float(initial.max())],
                          "initial_analytic": initial_checks, "final_analytic": analytic_checks,
                          "analytic_sha256": native.field_sha256(analytic), "analytic_mean": analytic_mean,
                          "mean_absolute_errors": {provider: float(np.mean(abs(field - analytic)))
                                                   for provider, field in fields.items()}})
    rates, failures = convergence(cases)
    observations = [row for case in (*cases, *exact_rows) for row in case["providers"].values()]
    return {"passed": not failures, "gate_failures": failures,
            "field_tolerance": FIELD_TOL, "mean_tolerance": MEAN_TOL, "physical_tolerance": PHYSICAL_TOL,
            "rational_tolerance": RATIONAL_TOL, "minimum_order": MINIMUM_ORDER,
            "case_count": len(cases), "rational_case_count": len(exact_rows), "observed_solve_count": len(observations),
            "observed_frame_count": sum(o["observed_frames"] for o in observations), "cases": cases,
            "rational_cases": exact_rows, "public_probes": probe_rows, "rollback": rollback_rows, "convergence": rates}


def preflight_timing(lib):
    rows, seen_inputs = [], set()
    for n in fixtures.TIMING_GRIDS:
        for name in fixtures.TIMING_NAMES:
            b = fixtures.BACKGROUNDS[name]
            cfg = config(n, b)
            initial = fixtures.timing_initial(name, n)
            oracle = reference.trajectory(initial, cfg.steps, cfg.dt, cfg.viscosity)
            baseline = None
            for variant in fixtures.VARIANTS:
                shift = fixtures.timing_shift(variant)
                data = fixtures.timing_initial(name, n, variant)
                input_digest = native.field_sha256(data)
                native.require(input_digest not in seen_inputs and np.array_equal(data, np.roll(initial, shift)),
                               "Timing inputs do not have distinct periodic shifts")
                seen_inputs.add(input_digest)
                expected = np.roll(oracle, shift, axis=2)
                comparison, fields = methods(lib, data, cfg, ("generated", *RAW), expected, plain=True,
                                             strict_sign=1 if b > 0 else -1)
                if baseline is None:
                    native.require(variant == 0, "Timing baseline must use translation zero")
                    baseline = fields
                hashes = {provider: native.field_sha256(out) for provider, out in fields.items()}
                original_hashes = {provider: native.field_sha256(out) for provider, out in baseline.items()}
                undone = {provider: fixtures.undo_translation(out, variant) for provider, out in fields.items()}
                undone_hashes = {provider: native.field_sha256(out) for provider, out in undone.items()}
                translation_gaps = {provider: max_gap(out, baseline[provider]) for provider, out in undone.items()}
                native.require(max(translation_gaps.values()) <= FIELD_TOL, "The periodic translation changed a solution")
                for provider in RAW:
                    rows.append({"name": name, "b": b, "n": n, "variant": variant, "provider": provider, "shift": shift,
                                 "dt": cfg.dt, "time": cfg.dt * cfg.steps, "viscosity": cfg.viscosity,
                                 "speed_bound": cfg.speed_bound, "steps": cfg.steps, "rhs_evaluations": 2 * cfg.steps,
                                 "observed_frames": 1 + 3 * cfg.steps, "initial_sha256": input_digest,
                                 "ck_sha256": hashes["generated"], "public_sha256": hashes[provider],
                                 "undo_ck_sha256": undone_hashes["generated"], "undo_public_sha256": undone_hashes[provider],
                                 "baseline_ck_sha256": original_hashes["generated"],
                                 "baseline_public_sha256": original_hashes[provider],
                                 "max_gap": comparison["max_final_gaps"][provider],
                                 "max_generated_translation_gap": translation_gaps["generated"],
                                 "max_public_translation_gap": translation_gaps[provider],
                                 **{f"{prefix}_{diagnostic}": comparison["providers"][path][diagnostic]
                                    for prefix, path in (("generated", "generated"), ("public", provider))
                                    for diagnostic in ("max_mean_drift", "max_range_excess", "max_tv_growth",
                                                       "min_signed_cell", "max_reference_field_gap")}})
    native.require(len(seen_inputs) == 100 and len(rows) == 200, "Incomplete timing input coverage")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    image = parser.add_mutually_exclusive_group()
    image.add_argument("--source", type=Path, help="Directory that holds both pinned C files")
    image.add_argument("--library", type=Path, help="Existing strict native library")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--preflight", type=Path, help="Optional output for all 200 untimed comparisons")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="ck-viscous-verify-") as build:
        path, metadata = native.build(build, args.source) if args.library is None else (
            args.library, {"library_sha256": native.sha256(args.library)})
        lib = native.open_library(path)
        result = {**run_suite(lib), "build": metadata}
        with args.output.open("x") as evidence:
            json.dump(result, evidence, indent=2, allow_nan=False)
            evidence.write("\n")
        if result["passed"] and args.preflight is not None:
            rows = preflight_timing(lib)
            with args.preflight.open("x") as evidence:
                json.dump(rows, evidence, indent=2, allow_nan=False)
                evidence.write("\n")
    print(f"{'PASS' if result['passed'] else 'FAIL'}: {result['case_count']} analytic cases, "
          f"{result['rational_case_count']} rational cases, {result['observed_frame_count']} observed frames")
    return int(not result["passed"])


if __name__ == "__main__":
    raise SystemExit(main())
