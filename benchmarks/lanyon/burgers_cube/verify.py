"""Verify periodic three-dimensional Burgers solves and timing inputs."""

import argparse
import ctypes as ct
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import platform
import tempfile

import numpy as np

import fixtures
import native
import reference


FIELD_TOL = 1e-11
PHYSICAL_TOL = 1e-12
RATIONAL_TOL = 1e-12
TIME_STEPS = {"0.30": (3, 1), "0.1": (1, 1), "0.025": (1, 4)}


def config(n, time):
    cfg = native.config(n, time)
    multiplier, divisor = TIME_STEPS[time]
    native.require(n * multiplier % divisor == 0 and cfg.steps == n * multiplier // divisor,
                   f"Incorrect integer schedule for {n}³ at {time}")
    native.require(cfg.n == n and cfg.dt == float(time) / cfg.steps and cfg.speed_bound == 1.0,
                   "Native fixture time step or bound differs")
    return cfg


def stability_ratio(cfg):
    ratio = 3 * cfg.n * Fraction.from_float(cfg.dt) * Fraction.from_float(cfg.speed_bound)
    native.require(0 < ratio <= Fraction(1, 3), "The exact stored Courant sum exceeds 1/3")
    return ratio


def max_gap(a, b):
    return float(np.max(np.abs(a - b)))


def execute(lib, provider, cfg, initial, *, independent=False, capture=False, positive=False):
    """Check each actual Euler state and RK blend, with optional independent recurrence."""
    n, steps = cfg.n, cfg.steps
    stability_ratio(cfg)
    native.require(initial.shape == (n, n, n) and initial.dtype == np.float64 and initial.flags.c_contiguous,
                   "Initial field must use x-fast contiguous float64 cube storage")
    lower, upper = float(initial.min()), float(initial.max())
    native.require(math.isfinite(lower) and math.isfinite(upper) and max(abs(lower), abs(upper)) <= cfg.speed_bound,
                   "Initial state violates the speed bound")
    native.require(not positive or lower >= 1 / 8, "The positive mixture must start above the prescribed lower bound")
    out = np.full_like(initial, np.nan)
    stats = native.Stats()
    initial_hash = native.field_sha256(initial)
    initial_mean = float(initial.mean())
    expected, reference_stage = initial, initial
    count, previous = 0, None
    errors = []
    snapshots = [] if capture else None
    by_phase = {phase: {"count": 0, "max_mean_drift": 0.0, "max_range_excess": 0.0,
                        "minimum": lower, "maximum": upper, "max_reference_gap": 0.0} for phase in (1, 2, 3)}

    @native.StageObserver
    def observe(step, phase, data, cells, _context):
        nonlocal count, previous, expected, reference_stage
        try:
            ordinal = (0, 0) if count == 0 else ((count - 1) // 3 + 1, (count - 1) % 3 + 1)
            native.require(cells == n**3 and bool(data) and (step, phase) == ordinal and step <= steps,
                           f"Unexpected observer record at step {step}, phase {phase}")
            count += 1
            q = np.ctypeslib.as_array(data, (n**3,)).reshape(n, n, n)
            if phase == 0:
                native.require(native.field_sha256(q) == initial_hash, "Observed initial data differ")
                return 0
            row = by_phase[phase]
            low, high = float(q.min()), float(q.max())
            native.require(math.isfinite(low) and math.isfinite(high), f"Nonfinite native state at {step}/{phase}")
            row["count"] += 1
            row["minimum"] = min(row["minimum"], low)
            row["maximum"] = max(row["maximum"], high)
            row["max_range_excess"] = max(row["max_range_excess"], lower - low, high - upper)
            row["max_mean_drift"] = max(row["max_mean_drift"], abs(float(q.mean()) - initial_mean))
            if independent:
                if phase == 1:
                    reference_stage = reference.euler(expected, n * cfg.dt)
                elif phase == 2:
                    reference_stage = reference.euler(reference_stage, n * cfg.dt)
                else:
                    expected = 0.5 * expected + 0.5 * reference_stage
                    reference_stage = expected
                row["max_reference_gap"] = max(row["max_reference_gap"], max_gap(q, reference_stage))
            if capture:
                snapshots.append(q.copy())
            if phase == 3 and step == steps:
                previous = native.field_sha256(q)
            return 0
        except Exception as error:
            errors.append(error)
            return 1

    fun = getattr(lib, native.OBSERVED_PROVIDERS[provider])
    status = fun(ct.byref(cfg), native.pointer(initial), native.pointer(out), ct.byref(stats), observe, None)
    if errors:
        raise errors[0]
    native.require(status == 0 and count == 1 + 3 * steps and stats.steps == steps and stats.rhs_evaluations == 2 * steps,
                   f"{provider} returned {status} or reported different work")
    native.require(math.isfinite(stats.time) and abs(stats.time - steps * cfg.dt) < 1e-14,
                   "Native solve used a different schedule")
    native.require(stats.boundary_mass == stats.first_stage_flux == stats.second_stage_flux == 0.0,
                   "The periodic solve reported a boundary transfer")
    output_hash = native.field_sha256(out)
    native.require(previous == output_hash and initial_hash == native.field_sha256(initial),
                   "The solve changed the input or the caller-owned output differs from the final callback")
    physical = max(max(row["max_range_excess"], row["max_mean_drift"]) for row in by_phase.values())
    gap = max(row["max_reference_gap"] for row in by_phase.values())
    native.require(physical <= PHYSICAL_TOL, f"{provider} exceeded mass or range tolerance: {by_phase}")
    native.require(gap <= FIELD_TOL, f"{provider} disagrees with independent flux differences: {by_phase}")
    minimum_trace = min(lower, *(row["minimum"] for row in by_phase.values())) if positive else None
    # A minmod face trace lies between its center value and the adjacent cell average.
    native.require(not positive or minimum_trace >= 1 / 8 - PHYSICAL_TOL,
                   f"{provider} does not have a positive bound on all reconstructed traces")
    return {"initial_sha256": initial_hash, "final_sha256": output_hash, "phase_checks": by_phase,
            "max_reference_field_gap": gap if independent else None,
            "max_range_excess": max(row["max_range_excess"] for row in by_phase.values()),
            "max_mean_drift": max(row["max_mean_drift"] for row in by_phase.values()),
            "steps": stats.steps, "rhs_evaluations": stats.rhs_evaluations, "observed_frames": count,
            "time": stats.time, "trace_lower_bound": minimum_trace}, out, snapshots


def methods(lib, initial, cfg, *, raw=False, capture=False, independent=True):
    providers = ("generated", "guarded", "raw") if raw else ("generated", "guarded")
    rows, outputs, frames = {}, {}, {}
    for provider in providers:
        rows[provider], outputs[provider], frames[provider] = execute(
            lib, provider, cfg, initial, independent=independent and provider == "generated", capture=capture, positive=raw)
    comparisons = {key: max_gap(value, outputs["generated"]) for key, value in outputs.items() if key != "generated"}
    if raw:
        comparisons["raw_vs_guarded"] = max_gap(outputs["raw"], outputs["guarded"])
    native.require(max(comparisons.values()) <= FIELD_TOL, f"Different native final fields: {comparisons}")
    ratio = stability_ratio(cfg)
    data = {"n": cfg.n, "dt": cfg.dt, "steps": cfg.steps, "time": cfg.dt * cfg.steps,
            "courant_sum": [ratio.numerator, ratio.denominator], "providers": rows, "max_final_gaps": comparisons}
    return data, outputs, frames


def line_solve(lib, initial, cube_cfg):
    cfg = native.LineConfig(cube_cfg.n, 1.0, 1.0, 0.30, 0.10, 1)
    plan, out = ct.c_void_p(), np.empty_like(initial)
    native.require(lib.ck_burgers_plan_create(ct.byref(cfg), ct.byref(plan)) == 0, "Line solver plan failed")
    try:
        info = lib.ck_burgers_plan_info(plan)
        native.require(info.steps == cube_cfg.steps and info.dt == cube_cfg.dt, "Line and cube use different schedules")
        native.require(lib.ck_burgers_solve(plan, native.pointer(initial), native.pointer(out)) == 0, "Line solve failed")
        return out
    finally:
        lib.ck_burgers_plan_destroy(plan)


def public_probes(lib):
    probe = lib.ck_burgers_cube_public_fluctuations
    rows = []
    pairs = ((0.0, 0.0), (-0.0, -0.0), (-0.0, 0.0), (0.0, -0.0),
             (0.625, 0.625), (-0.375, -0.375), (0.0, 0.75), (-0.25, 0.0), (-0.375, 0.5), (0.75, -0.375))
    for axis in range(3):
        for left, right in pairs:
            l, r = Fraction(left), Fraction(right)
            speed = max(abs(l), abs(r))
            jump, physical = r - l, (r**2 - l**2) / 2
            oracle = [float((physical - speed * jump) / 2), float((physical + speed * jump) / 2)]
            outputs = []
            for guarded in (False, True):
                minus, plus = ct.c_double(), ct.c_double()
                probe(axis, int(guarded), left, right, ct.byref(minus), ct.byref(plus))
                values = [minus.value, plus.value]
                if speed == 0 and not guarded:
                    native.require(all(math.isnan(value) for value in values), "Raw two-zero interface did not return NaNs")
                    result = ["NaN", "NaN"]
                else:
                    native.require(all(math.isfinite(value) and abs(value - target) <= RATIONAL_TOL
                                       for value, target in zip(values, oracle, strict=True)), "Public LF fluctuation differs")
                    result = values
                outputs.append(values)
                rows.append({"axis": axis, "pair": [left, right], "guarded": guarded, "outputs": result, "oracle": oracle})
            if speed > 0:
                native.require(np.array_equal(np.asarray(outputs[0]).view(np.uint64), np.asarray(outputs[1]).view(np.uint64)),
                               "Guard changed bits on a valid nonzero-speed public pair")
    cfg = native.Config(3, 1, 1 / 48, 1.0)
    initial, out, stats = np.zeros((3, 3, 3)), np.full((3, 3, 3), 0.5625), native.Stats()
    status = getattr(lib, native.PROVIDERS["raw"])(ct.byref(cfg), native.pointer(initial), native.pointer(out),
                                                   ct.byref(stats), native.Observer(), None)
    native.require(status == 4 and bool(np.all(out == 0.5625)), "Raw zero solve did not reject without writing")
    return {"pairs": rows, "raw_zero_solve_status": status, "raw_zero_output_unchanged": True}


def rational_cases(lib):
    rows = []
    for n in (1, 2, 3, 5):
        q = fixtures.rational_initial(n)
        ratio = Fraction(1, 16)
        cfg = native.Config(n, 1, float(ratio / n), 1.0)
        native.require(cfg.dt * n == float(ratio), "Native rational stage scale differs from 1/16")
        exact, slopes, seams = reference.rational_step(q, ratio)
        native.require(n <= 2 or all(count > 0 for stage in slopes for count in stage), "Rational slopes inactive")
        native.require(n <= 1 or all(count > 0 for stage in seams for count in stage), "Rational seams inactive")
        native.require(n >= 3 or all(count == 0 for stage in slopes for count in stage), "Repeated neighbors gave a slope")
        expected = [field.astype(np.float64) for field in exact]
        evidence, solutions, frames = methods(lib, q.astype(np.float64), cfg, capture=True)
        gaps = {key: [max_gap(a, b) for a, b in zip(value, expected, strict=True)] for key, value in frames.items()}
        native.require(all(max(stage_gaps) <= RATIONAL_TOL for stage_gaps in gaps.values()), f"Rational field differs: {gaps}")
        mutations = {}
        if n == 5:
            for mutation in ("sign", "neighbor", "volume"):
                incorrect = reference.rational_step(q, ratio, mutation)[0][-1].astype(np.float64)
                mutations[mutation] = max_gap(incorrect, solutions["generated"])
            native.require(min(mutations.values()) > 1e-4, f"Weak rational negative control {mutations}")
        rows.append({**evidence, "requested_scale": [ratio.numerator, ratio.denominator],
                     "nonzero_slopes": slopes, "active_seams": seams, "phase_errors": gaps,
                     "oracle_sha256": [native.field_sha256(q) for q in expected], "mutation_gaps": mutations})
    return rows


def timing_fixture(lib, name, n, variant):
    initial = fixtures.timing_initial(name, n, variant)
    if name == "mixed":
        native.require(1 / 8 <= float(initial.min()) <= float(initial.max()) <= 7 / 8, "Positive mixture out of range")
    else:
        native.require(float(initial.mean()) == 1 / 64 and float(initial.min()) == 0.0 and float(initial.max()) == 1.0,
                       "Unit patch has incorrect area or exterior")
    return methods(lib, initial, config(n, "0.1"), raw=name == "mixed", independent=False)[:2]


def timing_row(name, n, variant, provider, evidence, outputs, baseline):
    native.require(provider == "guarded" or (provider == "raw" and name == "mixed"), "Invalid timing comparison")
    generated = evidence["providers"]["generated"]
    public = evidence["providers"][provider]
    undo_ck = fixtures.undo_translation(outputs["generated"], variant)
    undo_public = fixtures.undo_translation(outputs[provider], variant)
    ck_gap, public_gap = max_gap(undo_ck, baseline["generated"]), max_gap(undo_public, baseline[provider])
    native.require(max(ck_gap, public_gap) <= FIELD_TOL, f"Translation replay differs for {name}/{n}/{variant}/{provider}")
    check = generated["trace_lower_bound"], public["trace_lower_bound"]
    minimum = min(check) if name == "mixed" else None
    return {"name": name, "n": n, "variant": variant, "provider": provider,
            "shift_xyz": list(fixtures.timing_shift(variant)), "initial_sha256": generated["initial_sha256"],
            "ck_sha256": generated["final_sha256"], "public_sha256": public["final_sha256"],
            "undo_ck_sha256": native.field_sha256(undo_ck), "undo_public_sha256": native.field_sha256(undo_public),
            "baseline_ck_sha256": native.field_sha256(baseline["generated"]),
            "baseline_public_sha256": native.field_sha256(baseline[provider]),
            "max_gap": evidence["max_final_gaps"][provider], "max_generated_translation_gap": ck_gap,
            "max_public_translation_gap": public_gap, "minimum_trace": minimum,
            "generated_minimum_trace": check[0], "public_minimum_trace": check[1],
            "steps": generated["steps"], "rhs_evaluations": generated["rhs_evaluations"],
            "observed_frames": generated["observed_frames"],
            "generated_max_mean_drift": generated["max_mean_drift"], "public_max_mean_drift": public["max_mean_drift"],
            "generated_max_range_excess": generated["max_range_excess"], "public_max_range_excess": public["max_range_excess"]}


def check_timing_input(lib, name, n, variant, provider, baseline=None):
    """Validate one translation. A supplied baseline maps provider name to unshifted output."""
    evidence, fields = timing_fixture(lib, name, n, variant)
    if baseline is None:
        baseline = fields if variant == 0 else timing_fixture(lib, name, n, 0)[1]
    return timing_row(name, n, variant, provider, evidence, fields, baseline)


def preflight_timing(lib):
    """Audit every scheduled input and run each actual solver once per input."""
    rows = []
    for n in fixtures.TIMING_GRIDS:
        for name in ("mixed", "patch"):
            baseline_evidence, baseline = timing_fixture(lib, name, n, 0)
            providers = ("guarded", "raw") if name == "mixed" else ("guarded",)
            seen = set()
            for variant in fixtures.VARIANTS:
                evidence, fields = (baseline_evidence, baseline) if variant == 0 else timing_fixture(lib, name, n, variant)
                initial_hash = evidence["providers"]["generated"]["initial_sha256"]
                native.require(initial_hash not in seen, f"Duplicate timing input for {name} at {n}³")
                seen.add(initial_hash)
                for provider in providers:
                    rows.append(timing_row(name, n, variant, provider, evidence, fields, baseline))
    return rows


def run_suite(lib):
    """Run the accuracy protocol on the supplied library without timing any solve."""
    probes = public_probes(lib)
    rational = rational_cases(lib)
    cases = []

    def run(name, initial, cfg, *, raw=False, target=None):
        evidence, outputs, _ = methods(lib, initial, cfg, raw=raw)
        row = {"case": name, **evidence, "initial_range": [float(initial.min()), float(initial.max())]}
        if target is not None:
            row["reference_sha256"] = native.field_sha256(target)
            row["mean_absolute_errors"] = {key: float(np.mean(abs(out - target))) for key, out in outputs.items()}
        cases.append(row)
        return row, outputs

    for n in fixtures.GRIDS:
        line_cfg = config(n, "0.30")
        x_only = fixtures.harmonic(n, 1, 0, 0)
        line = line_solve(lib, np.ascontiguousarray(x_only[0, 0]), line_cfg)
        for axis, frequencies, expected in (("x", (1, 0, 0), line[None, None, :]),
                                             ("y", (0, 1, 0), line[None, :, None]),
                                             ("z", (0, 0, 1), line[:, None, None])):
            row, outputs = run(f"line_{axis}", fixtures.harmonic(n, *frequencies), line_cfg)
            line_gaps = {key: max_gap(value, expected) for key, value in outputs.items()}
            native.require(max(line_gaps.values()) <= FIELD_TOL, f"Line reduction failed for {axis}/{n}")
            row["max_line_gaps"] = line_gaps

        q8, q16 = (reference.characteristic_average(n, 0.025, order) for order in (8, 16))
        quadrature_gap = max_gap(q8, q16)
        native.require(quadrature_gap < FIELD_TOL, f"Characteristic reference failed doubled-order check at {n}")
        row, _ = run("smooth_diagonal", fixtures.harmonic(n, 1, 1, 1), config(n, "0.025"), target=q16)
        row["quadrature_orders"] = [8, 16]
        row["max_quadrature_refinement_gap"] = quadrature_gap
        cfg = config(n, "0.1")
        stationary = fixtures.harmonic(n, 1, 1, -2)
        run("stationary_diagonal", stationary, cfg, target=stationary)

        mixed, signed, patch = fixtures.mixed_initial(n), fixtures.mixed_initial(n, signed=True), fixtures.patch_initial(n)
        native.require(1 / 8 <= float(mixed.min()) <= float(mixed.max()) <= 7 / 8
                       and float(signed.min()) < 0 < float(signed.max()) and float(patch.mean()) == 1 / 64,
                       "Initial fixture violates its prescribed range or patch volume")
        run("mixed", mixed, cfg, raw=True)
        run("mixed_signed", signed, cfg)
        run("patch", patch, cfg)

    for name, value in (("zero", 0.), ("constant_positive", 0.625), ("constant_negative", -0.375)):
        initial = np.full((16, 16, 16), value)
        _, outputs = run(name, initial, config(16, "0.1"), raw=value > 0.)
        native.require(all(np.array_equal(out, initial) for out in outputs.values()), f"Failed to preserve {name}")

    seam = np.zeros((5, 5, 5))
    seam[-1, -1, -1], seam[0, 0, 0], seam[0, -1, 0] = 0.75, -0.5, 0.25
    _, seam_outputs = run("signed_corner_seam", seam, native.Config(5, 1, 1 / 80, 1.0))
    native.require(max_gap(seam_outputs["generated"], seam) > 1e-3, "Corner seam did not exercise transport")

    rates = {}
    for name in ("smooth_diagonal", "stationary_diagonal"):
        errors = [row["mean_absolute_errors"] for row in cases if row["case"] == name]
        rates[name] = {}
        for provider in ("generated", "guarded"):
            vals = [error[provider] for error in errors]
            native.require(vals[0] > vals[1] > vals[2] > 0, f"Nondecreasing {name} errors for {provider}: {vals}")
            orders = [math.log2(a / b) for a, b in zip(vals[:-1], vals[1:], strict=True)]
            native.require(orders[-1] >= 1.3, f"{name}/{provider} final order too low: {orders[-1]}")
            rates[name][provider] = {"errors": vals, "refinement_orders": orders, "last_refinement_order": orders[-1]}
    summaries = [p for row in (*cases, *rational) for p in row["providers"].values()]
    return {"passed": True, "case_count": len(cases), "rational_case_count": len(rational), "cases": cases,
            "rational_cases": rational, "public_probes": probes, "convergence": rates,
            "native_solve_count": len(summaries), "observed_frame_count": sum(p["observed_frames"] for p in summaries),
            "field_tolerance": FIELD_TOL, "physical_tolerance": PHYSICAL_TOL, "rational_tolerance": RATIONAL_TOL}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="verified public pin source path")
    parser.add_argument("--library", type=Path, help="use an existing library for exact build parity")
    parser.add_argument("--cc", default=os.environ.get("CC", "clang"))
    parser.add_argument("--output", type=Path, required=True, help="new JSON output path")
    parser.add_argument("--preflight", action="store_true", help="also audit every scheduled timing input without timing")
    args = parser.parse_args()
    native.require(not args.output.exists(), f"Archive exists: {args.output}")
    with tempfile.TemporaryDirectory(prefix="ck-burgers-cube-") as folder:
        library, build = native.build(folder, args.source, args.cc) if args.library is None else (args.library, None)
        library_hash = native.sha256(library)
        lib = native.open_library(library)
        report = run_suite(lib)
        if args.preflight:
            report["preflight"] = preflight_timing(lib)
        native.require(native.sha256(library) == library_hash, "The native library changed during verification")
        if build is not None:
            native.require(native.sources() == build["sources_sha256"], "A native source changed during verification")
    script_hashes = {Path(__file__).with_name(name).name: native.sha256(Path(__file__).with_name(name))
                     for name in ("verify.py", "fixtures.py", "reference.py")}
    report.update(build=build, library_sha256=library_hash, python=platform.python_version(), numpy=np.__version__,
                  script_sha256=script_hashes)
    with args.output.open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(f"Verified {report['case_count']} accuracy cases and {report['rational_case_count']} rational cases")


if __name__ == "__main__":
    main()
