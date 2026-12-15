"""Verify complete periodic advection solves, public edge cases and timing inputs."""

import argparse
import ctypes as ct
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import platform
import struct
from tempfile import TemporaryDirectory

import numpy as np

import fixtures
import native
import reference


FIELD_TOL = 1e-11
PHYSICAL_TOL = 1e-12
RATIONAL_TOL = 1e-12


def velocity_of(cfg):
    return tuple(cfg.velocity)


def config(n, velocity):
    cfg = native.config(n, velocity)
    native.require(cfg.n == n and cfg.steps == n and cfg.dt == fixtures.TIME / n and velocity_of(cfg) == velocity,
                   f"The native configuration differs from the fixed {n}³ accuracy schedule")
    return cfg


def courant_sum(cfg):
    speed = sum(abs(Fraction.from_float(x)) for x in velocity_of(cfg))
    exact = cfg.n * Fraction.from_float(cfg.dt) * speed
    native.require(cfg.dt > 0.0 and 0 <= exact <= Fraction(1, 3), "The stored Courant sum exceeds 1/3")
    return [exact.numerator, exact.denominator]


def max_gap(a, b):
    return float(np.max(abs(a - b)))


def plain_solve(lib, provider, cfg, initial, *, sentinel=np.nan, observer=None):
    output = np.full_like(initial, sentinel)
    before = native.field_sha256(initial)
    stats = native.Stats()
    solve = getattr(lib, native.PROVIDERS[provider])
    callback = native.Observer() if observer is None else observer
    status = solve(ct.byref(cfg), native.pointer(initial), native.pointer(output), ct.byref(stats), callback, None)
    native.require(native.field_sha256(initial) == before, f"{provider} modified caller-owned input")
    return status, output, stats


def verify_work(stats, cfg):
    native.require(stats.steps == cfg.steps and stats.rhs_evaluations == 2 * cfg.steps
                   and math.isfinite(stats.time) and abs(stats.time - cfg.steps * cfg.dt) < 1e-14,
                   "Native work or time differs from the requested schedule")
    native.require(stats.boundary_mass == stats.first_stage_flux == stats.second_stage_flux == 0.0,
                   "The periodic solve reported boundary transfer")


def execute(lib, provider, cfg, initial, oracle=None, *, plain=False):
    """Check finiteness, mass, range and optional independent values at all three phases."""
    n = cfg.n
    courant_sum(cfg)
    native.require(initial.shape == (n, n, n) and initial.dtype == np.float64 and initial.flags.c_contiguous,
                   "Initial field must be an x-fast float64 cube")
    lower, upper = float(initial.min()), float(initial.max())
    native.require(math.isfinite(lower) and math.isfinite(upper), "Initial field is nonfinite")
    identity = not any(velocity_of(cfg))
    initial_mean = float(initial.mean())
    initial_hash = native.field_sha256(initial)
    out, stats = np.full_like(initial, np.nan), native.Stats()
    phases = {phase: {"count": 0, "max_mean_drift": 0.0, "max_range_excess": 0.0,
                      "max_reference_gap": None if oracle is None else 0.0} for phase in (1, 2, 3)}
    errors = []
    count = 0
    observed_final = None

    @native.StageObserver
    def observe(step, phase, data, cells, _context):
        nonlocal count, observed_final
        try:
            ordinal = (0, 0) if count == 0 else ((count - 1) // 3 + 1, (count - 1) % 3 + 1)
            native.require(cells == n**3 and bool(data) and (step, phase) == ordinal and step <= cfg.steps,
                           f"Unexpected observed phase {step}/{phase}")
            count += 1
            q = np.ctypeslib.as_array(data, (n**3,)).reshape(n, n, n)
            if phase == 0 or identity:
                native.require(native.field_sha256(q) == initial_hash, f"{provider} changed identity data at {step}/{phase}")
            if phase == 0:
                return 0
            phase_data = phases[phase]
            phase_data["count"] += 1
            low, high = float(q.min()), float(q.max())
            native.require(math.isfinite(low) and math.isfinite(high), f"{provider} produced nonfinite data at {step}/{phase}")
            phase_data["max_range_excess"] = max(phase_data["max_range_excess"], lower - low, high - upper)
            phase_data["max_mean_drift"] = max(phase_data["max_mean_drift"], abs(float(q.mean()) - initial_mean))
            if oracle is not None:
                expected = oracle[step - 1, phase - 1]
                phase_data["max_reference_gap"] = max(phase_data["max_reference_gap"], max_gap(q, expected))
            if phase == 3 and step == cfg.steps:
                observed_final = native.field_sha256(q)
            return 0
        except Exception as error:
            errors.append(error)
            return 1

    solve = getattr(lib, native.OBSERVED_PROVIDERS[provider])
    status = solve(ct.byref(cfg), native.pointer(initial), native.pointer(out), ct.byref(stats), observe, None)
    if errors:
        raise errors[0]
    native.require(status == 0 and count == 1 + 3 * cfg.steps, f"{provider} returned {status} or omitted states")
    verify_work(stats, cfg)
    output_hash = native.field_sha256(out)
    native.require(output_hash == observed_final and native.field_sha256(initial) == initial_hash,
                   f"{provider} altered its input or did not write the final observed state")
    max_range = max(row["max_range_excess"] for row in phases.values())
    max_drift = max(row["max_mean_drift"] for row in phases.values())
    max_reference = None if oracle is None else max(row["max_reference_gap"] for row in phases.values())
    native.require(max(max_range, max_drift) <= PHYSICAL_TOL, f"{provider} violated mass or range: {phases}")
    native.require(max_reference is None or max_reference <= FIELD_TOL, f"{provider} disagrees with upwind fluxes: {phases}")
    plain_hash = None
    if plain:
        code, unobserved, work = plain_solve(lib, provider, cfg, initial)
        native.require(code == 0 and np.array_equal(unobserved.view(np.uint64), out.view(np.uint64)),
                       f"Plain and instrumented {provider} outputs differ in binary64 bits")
        verify_work(work, cfg)
        native.require(work.time == stats.time, f"Plain {provider} used different work")
        plain_hash = native.field_sha256(unobserved)
    return {"initial_sha256": initial_hash, "final_sha256": output_hash, "plain_sha256": plain_hash,
            "plain_observed_bits_match": True if plain else None, "max_range_excess": max_range,
            "max_mean_drift": max_drift, "max_reference_field_gap": max_reference, "phase_checks": phases,
            "observed_frames": count, "steps": stats.steps, "rhs_evaluations": stats.rhs_evaluations}, out


def methods(lib, initial, cfg, providers, *, oracle=None, plain=False):
    evidence, fields = {}, {}
    for provider in providers:
        evidence[provider], fields[provider] = execute(lib, provider, cfg, initial, oracle, plain=plain)
    gaps = {key: max_gap(value, fields["generated"]) for key, value in fields.items() if key != "generated"}
    if "guarded" in fields and "raw" in fields:
        gaps["raw_vs_guarded"] = max_gap(fields["raw"], fields["guarded"])
    native.require(max(gaps.values()) <= FIELD_TOL, f"Native implementations differ by {gaps}")
    return {"n": cfg.n, "dt": cfg.dt, "steps": cfg.steps, "time": cfg.steps * cfg.dt, "velocity_xyz": list(velocity_of(cfg)),
            "courant_sum": courant_sum(cfg), "providers": evidence, "max_final_gaps": gaps}, fields


def eligible(velocity):
    return ("generated", "guarded", "raw") if all(velocity) else ("generated", "guarded")


def rational_cases(lib):
    rows = []
    for n in (1, 2, 3, 5):
        for name in ("forward", "reverse", "partial"):
            speed = fixtures.VELOCITIES[name]
            velocity = tuple(map(Fraction, speed))
            q = fixtures.rational_initial(n)
            scale = Fraction(1, 16)
            cfg = native.Config(n, 1, float(scale / n), native.Velocity(*speed))
            native.require(cfg.dt * n == float(scale), "The rational stencil did not use native scale 1/16")
            exact, slopes, seams = reference.rational_step(q, scale, velocity)
            for x in exact:
                native.require(sum(x.flat) == sum(q.flat) and min(q.flat) <= min(x.flat) <= max(x.flat) <= max(q.flat),
                               "The independent rational state lost mass or left the initial range")
            for coordinate, speed in enumerate(velocity):
                native.require((not speed or n < 3 or all(s[coordinate] > 0 for s in slopes))
                               and (speed and n >= 3 or all(s[coordinate] == 0 for s in slopes)),
                               "Rational slope control has incorrect active directions")
                native.require(not speed or n < 2 or all(s[coordinate] > 0 for s in seams),
                               "Rational stencil has inactive seams")
            oracle = np.array(exact, dtype=np.float64)[None, ...]
            evidence, fields = methods(lib, q.astype(np.float64), cfg, eligible(velocity), oracle=oracle, plain=True)
            native.require(all(p["max_reference_field_gap"] <= RATIONAL_TOL for p in evidence["providers"].values()),
                           "Native method differs from the exact rational stages")
            mutations = {}
            if n == 5 and name in ("forward", "reverse"):
                for mutation in ("speed_sign", "seam", "slope"):
                    wrong = reference.rational_step(q, scale, velocity, mutation)[0][-1].astype(np.float64)
                    mutations[mutation] = max_gap(wrong, fields["generated"])
                native.require(min(mutations.values()) > 1e-4, f"Rational negative control is weak: {mutations}")
            rows.append({**evidence, "velocity": name, "requested_scale": [1, 16], "nonzero_slopes_xyz": slopes,
                         "active_seams_xyz": seams, "oracle_sha256": [native.field_sha256(x) for x in oracle[0]],
                         "mutation_gaps": mutations})
    return rows


def bits(value):
    return struct.pack(">d", value).hex()


def public_probes(lib):
    probe = lib.ck_advection_cube_public_fluctuations
    rows = []
    endpoints = ((-0.875, 0.875), (0.875, -0.875), (-0.625, -0.125), (0.0, -0.75), (-0.75, -0.0))
    speeds = (("ordinary_positive", 0.5), ("ordinary_negative", -0.5),
              ("positive_zero", 0.0), ("negative_zero", -0.0),
              ("subnormal_positive", math.ulp(0.0)), ("subnormal_negative", -math.ulp(0.0)),
              ("tiny_positive", 1e-300), ("tiny_negative", -1e-300))
    for axis in range(3):
        for label, a in speeds:
            velocity = list(fixtures.VELOCITIES["forward"])
            velocity[axis] = a
            params = native.Velocity(*velocity)
            nonzero_outputs = 0
            for left, right in endpoints:
                expected = [min(a, 0.0) * (right - left), max(a, 0.0) * (right - left)]
                result = []
                for guard in (0, 1):
                    minus, plus = ct.c_double(), ct.c_double()
                    probe(axis, guard, params, left, right, ct.byref(minus), ct.byref(plus))
                    result.append([minus.value, plus.value])
                raw, guarded = result
                if a == 0.0:
                    native.require(all(math.isnan(x) for x in raw) and all(x == 0.0 for x in guarded),
                                   f"Incorrect raw/guarded zero-speed behavior for axis {axis}")
                    raw = ["NaN", "NaN"]
                    raw_bits = None
                else:
                    raw_bits = list(map(bits, raw))
                    tolerance = max(4 * math.ulp(a), abs(a) * 2e-15)
                    native.require(raw_bits == list(map(bits, guarded)) and all(math.isfinite(x) for x in raw),
                                   f"Guard changed nonzero public bits: axis {axis}, speed {a}")
                    native.require(all(abs(x - y) <= tolerance for x, y in zip(raw, expected, strict=True)),
                                   f"Signed public fluctuation differs: axis {axis}, speed {a}")
                    nonzero_outputs += sum(x != 0.0 for x in raw)
                rows.append({"axis": axis, "case": label, "velocity_xyz": velocity, "speed_bits": bits(a),
                             "pair": [left, right], "raw": raw, "guarded": guarded, "raw_bits": raw_bits,
                             "guarded_bits": list(map(bits, guarded)), "oracle": expected})
            if a != 0.0:
                native.require(nonzero_outputs > 0, f"Nonzero-speed witness underflowed on every sample: {label}")
    return rows


def rollback_checks(lib):
    n = 5
    initial = fixtures.mixed_initial(n)
    sentinel = -0.8125
    isolated = []
    for i in (0, 1, 2, None):
        velocity = [a if i is not None and j != i else 0.0 for j, a in enumerate(fixtures.VELOCITIES["forward"])]
        cfg = native.Config(n, 1, 1 / (16 * n), native.Velocity(*velocity))
        raw_status, raw_out, _ = plain_solve(lib, "raw", cfg, initial, sentinel=sentinel)
        native.require(raw_status == 4 and np.all(raw_out == sentinel), "Raw zero velocity did not fail with rollback")
        oracle = reference.trajectory(initial, 1, cfg.dt * n, tuple(velocity))
        evidence, output = execute(lib, "guarded", cfg, initial, oracle, plain=True)
        isolated.append({"isolated_zero_axis": i, "velocity_xyz": velocity, "raw_status": raw_status,
                         "raw_output_unchanged": True, "guarded_status": 0, "guarded_sha256": native.field_sha256(output),
                         "guarded_max_reference_gap": evidence["max_reference_field_gap"]})

    rollback = []
    speed = native.Velocity(*fixtures.VELOCITIES["forward"])
    good = native.Config(n, 1, 1 / (16 * n), speed)
    bad_cfl = native.Config(n, 1, 1 / (4 * n), speed)
    invalid = initial.copy()
    invalid[0, 0, 0] = np.nan

    @native.Observer
    def abort(step, _current, _stage, _stats, _context):
        return int(step > 0)

    for provider in ("generated", "guarded", "raw"):
        for name, cfg, state, observer, want in (("nonfinite_input", good, invalid, None, 4),
                                                 ("unstable_cfl", bad_cfl, initial, None, 2),
                                                 ("observer_abort", good, initial, abort, 5)):
            status, result, _ = plain_solve(lib, provider, cfg, state, sentinel=sentinel, observer=observer)
            native.require(status == want and np.all(result == sentinel), f"{provider} failed {name} rollback: {status}")
            rollback.append({"provider": provider, "case": name, "status": status, "output_unchanged": True})
    return {"isolated_zero": isolated, "rollback": rollback}


def convergence(cases):
    findings = {}
    failures = []
    for name, velocity in fixtures.VELOCITIES.items():
        if not any(velocity):
            continue
        findings[name] = {}
        for field, minimum_order in (("mixed", 1.3), ("patch", 0.35)):
            subset = [row for row in cases if row["velocity"] == name and row["name"] == field]
            native.require([row["n"] for row in subset] == list(fixtures.GRIDS), "Convergence grid coverage differs")
            findings[name][field] = {}
            for provider in eligible(velocity):
                vals = [row["mean_absolute_errors"][provider] for row in subset]
                orders = [math.log2(a / b) if a > 0 and b > 0 else None for a, b in zip(vals[:-1], vals[1:], strict=True)]
                decreasing = vals[0] > vals[1] > vals[2] > 0.
                passed = decreasing and orders[-1] is not None and orders[-1] >= minimum_order
                findings[name][field][provider] = {"errors": vals, "orders": orders, "last_refinement_order": orders[-1],
                                                   "minimum_last_order": minimum_order, "decreasing": decreasing, "passed": passed}
                if not passed:
                    failures.append({"velocity": name, "name": field, "provider": provider,
                                     "errors": vals, "orders": orders, "minimum_last_order": minimum_order})
    return findings, failures


def run_suite(lib):
    """Check every eligible path at both Euler phases and the final blend."""
    probes = public_probes(lib)
    rollback = rollback_checks(lib)
    rational = rational_cases(lib)
    cases = []
    for n in fixtures.GRIDS:
        for label, velocity in fixtures.VELOCITIES.items():
            cfg = config(n, velocity)
            for name, initializer in fixtures.FIELDS.items():
                initial = initializer(n)
                if name == "mixed":
                    native.require(1 / 8 <= float(initial.min()) <= float(initial.max()) <= 7 / 8, "Mixture out of range")
                else:
                    native.require(float(initial.mean()) == 1 / 64 and float(initial.min()) == 0.0
                                   and float(initial.max()) == 1.0, "Initial patch area or exterior is incorrect")
                oracle = reference.trajectory(initial, cfg.steps, cfg.dt * n, velocity)
                evidence, outputs = methods(lib, initial, cfg, eligible(velocity), oracle=oracle, plain=True)
                del oracle
                analytic = fixtures.analytic_final(name, n, velocity)
                native.require(abs(float(analytic.mean()) - float(initial.mean())) <= PHYSICAL_TOL,
                               "Analytic translation did not conserve the initial mean")
                errs = {provider: float(np.mean(abs(field - analytic))) for provider, field in outputs.items()}
                if not any(velocity):
                    native.require(all(gap == 0.0 for gap in errs.values()), "Zero-velocity analytic identity failed")
                cases.append({**evidence, "name": name, "velocity": label, "initial_range": [float(initial.min()), float(initial.max())],
                              "mean_absolute_errors": errs, "analytic_sha256": native.field_sha256(analytic),
                              "analytic_mean": float(analytic.mean())})
    rates, failures = convergence(cases)
    providers = [p for row in (*cases, *rational) for p in row["providers"].values()]
    return {"passed": not failures, "gate_failures": failures, "case_count": len(cases), "rational_case_count": len(rational),
            "cases": cases, "rational_cases": rational, "public_probes": probes, **rollback, "convergence": rates,
            "native_solve_count": 2 * len(providers), "observed_solve_count": len(providers),
            "observed_frame_count": sum(p["observed_frames"] for p in providers),
            "field_tolerance": FIELD_TOL, "physical_tolerance": PHYSICAL_TOL, "rational_tolerance": RATIONAL_TOL}


def timing_fixture(lib, name, n, variant, velocity_name):
    initial = fixtures.timing_initial(name, n, variant)
    cfg = config(n, fixtures.VELOCITIES[velocity_name])
    provider = fixtures.TIMING_PROVIDERS[velocity_name]
    return methods(lib, initial, cfg, ("generated", provider))


def timing_row(name, n, variant, velocity_name, provider, evidence, outputs, baseline):
    native.require(provider == fixtures.TIMING_PROVIDERS[velocity_name], "Wrong public provider for velocity")
    generated, public = (evidence["providers"][key] for key in ("generated", provider))
    undo_ck = fixtures.undo_translation(outputs["generated"], variant)
    undo_public = fixtures.undo_translation(outputs[provider], variant)
    ck_gap, public_gap = max_gap(undo_ck, baseline["generated"]), max_gap(undo_public, baseline[provider])
    native.require(max(ck_gap, public_gap) <= FIELD_TOL, f"Translation differs for {name}/{n}/{variant}/{velocity_name}")
    return {"name": name, "n": n, "variant": variant, "velocity": velocity_name,
            "velocity_xyz": list(fixtures.VELOCITIES[velocity_name]), "provider": provider,
            "shift_xyz": list(fixtures.timing_shift(variant)), "initial_sha256": generated["initial_sha256"],
            "ck_sha256": generated["final_sha256"], "public_sha256": public["final_sha256"],
            "undo_ck_sha256": native.field_sha256(undo_ck), "undo_public_sha256": native.field_sha256(undo_public),
            "baseline_ck_sha256": native.field_sha256(baseline["generated"]),
            "baseline_public_sha256": native.field_sha256(baseline[provider]),
            "max_gap": evidence["max_final_gaps"][provider], "max_generated_translation_gap": ck_gap,
            "max_public_translation_gap": public_gap, "steps": generated["steps"], "rhs_evaluations": generated["rhs_evaluations"],
            "observed_frames": generated["observed_frames"], "generated_max_mean_drift": generated["max_mean_drift"],
            "public_max_mean_drift": public["max_mean_drift"], "generated_max_range_excess": generated["max_range_excess"],
            "public_max_range_excess": public["max_range_excess"]}


def preflight_timing(lib):
    """Check all 24 shifts and the warm-up per comparison without timing."""
    rows = []
    for n in fixtures.TIMING_GRIDS:
        for name in fixtures.FIELDS:
            for velocity, provider in fixtures.TIMING_PROVIDERS.items():
                baseline_evidence, baseline = timing_fixture(lib, name, n, 0, velocity)
                seen = set()
                for variant in fixtures.VARIANTS:
                    evidence, fields = ((baseline_evidence, baseline) if variant == 0
                                        else timing_fixture(lib, name, n, variant, velocity))
                    initial_hash = evidence["providers"]["generated"]["initial_sha256"]
                    native.require(initial_hash not in seen, f"Repeated timing input {name}/{n}/{velocity}/{variant}")
                    seen.add(initial_hash)
                    rows.append(timing_row(name, n, variant, velocity, provider, evidence, fields, baseline))
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="verified public pin source path")
    parser.add_argument("--cc", default=os.environ.get("CC", "clang"))
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--preflight", action="store_true", help="also run every translated input without timing")
    args = parser.parse_args(argv)
    native.require(not args.output.exists(), f"Archive exists: {args.output}")
    scripts = [Path(__file__).with_name(name) for name in ("verify.py", "fixtures.py", "reference.py")]
    hashes = {path.name: native.sha256(path) for path in scripts}
    with TemporaryDirectory(prefix="ck-advection-cube-") as folder:
        library, build = native.build(folder, args.source, args.cc)
        lib = native.open_library(library)
        report = run_suite(lib)
        if report["passed"] and args.preflight:
            report["preflight"] = preflight_timing(lib)
        native.require(native.sha256(library) == build["library_sha256"] and native.sources() == build["sources_sha256"],
                       "Native library or sources changed during verification")
    native.require({path.name: native.sha256(path) for path in scripts} == hashes, "Verification scripts changed during replay")
    report.update(build=build, python=platform.python_version(), numpy=np.__version__, script_sha256=hashes)
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    if not report["passed"]:
        print(f"{len(report['gate_failures'])} failed convergence gates. Saved all results in {args.output}")
        return 1
    print(f"Verified {report['case_count']} accuracy cases and {report['rational_case_count']} rational cases")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
