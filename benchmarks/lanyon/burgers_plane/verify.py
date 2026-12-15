#!/usr/bin/env python3
"""Verify the complete generated and public planar Burgers finite-volume solves."""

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

import audit
import fixtures
import native
import reference


def _methods(lib, initial, cfg, *, raw=False):
    n = cfg.n
    ratio = Fraction.from_float(cfg.dt) * Fraction.from_float(cfg.speed_bound) * (2 * n)
    native.require(0 < ratio <= Fraction(1, 3), "Plan violates the exact two-dimensional stability bound")
    generated, final_field, snapshots = audit.execute(lib, "generated", cfg, initial, capture=True, positive=raw)
    public, public_field, guarded_snapshots = audit.execute(lib, "guarded", cfg, initial, compare=snapshots,
                                                           capture=raw, positive=raw)
    by_method = {"generated": generated, "guarded": public}
    outputs = {"generated": final_field, "guarded": public_field}
    if raw:
        metadata, outputs["raw"], raw_snapshots = audit.execute(lib, "raw", cfg, initial, compare=snapshots,
                                                                 capture=True, positive=True)
        gap = float(np.max(abs(raw_snapshots - guarded_snapshots)))
        native.require(gap <= audit.FIELD_TOL, "Raw and guarded public solvers exceeded stage comparison limit")
        by_method["raw"] = {**metadata, "max_guarded_field_gap": gap}
    return {"n": n, "dt": cfg.dt, "time": cfg.dt * cfg.steps,
            "two_dimensional_cfl": [ratio.numerator, ratio.denominator],
            "periodic_x": bool(cfg.periodic_x), "periodic_y": bool(cfg.periodic_y),
            "providers": by_method}, outputs, snapshots


def check_timing_input(lib, name, n, variant, provider):
    """Check both matched timing paths and every stage before collecting durations."""
    native.require(provider in ("guarded", "raw") and (provider != "raw" or name == "mixed"),
                   "Timing preflight requires a public provider valid for the fixture")
    initial = fixtures.timing_initial(name, n, variant)
    if name == "mixed":
        native.require(1/8 <= float(initial.min()) <= float(initial.max()) <= 7/8,
                       "Positive mixed timing fixture escaped [1/8, 7/8]")
    else:
        native.require(abs(float(initial.mean()) - 0.75 / 16) <= 1e-15 and np.any(initial == 0.0),
                       "Square patch has the wrong area or no zero exterior")
    cfg = native.config(n, "0.1")
    positive = provider == "raw"
    ck, _, snapshots = audit.execute(lib, "generated", cfg, initial, independent=False, capture=True, positive=positive)
    public, _, _ = audit.execute(lib, provider, cfg, initial, independent=False, compare=snapshots, positive=positive)
    minimum = min(ck["minimum_trace"], public["minimum_trace"]) if positive else None
    return {"initial_sha256": ck["initial_sha256"], "ck_sha256": ck["final_sha256"],
            "public_sha256": public["final_sha256"], "max_gap": public["max_cross_field_gap"],
            "minimum_trace": minimum, "steps": cfg.steps, "rhs_evaluations": 2 * cfg.steps,
            "observed_frames": ck["observed_frames"], "generated_minimum_trace": ck["minimum_trace"],
            "public_minimum_trace": public["minimum_trace"]}


def line_solve(lib, initial, plane_cfg):
    cfg = native.LineConfig(plane_cfg.n, 1.0, 1.0, 0.30, 0.15, 1)
    out, plan = np.empty_like(initial), ct.c_void_p()
    native.require(lib.ck_burgers_plan_create(ct.byref(cfg), ct.byref(plan)) == 0, "Line solver plan failed")
    try:
        info = lib.ck_burgers_plan_info(plan)
        native.require(info.steps == plane_cfg.steps and info.dt == plane_cfg.dt, "Line and plane schedules differ")
        native.require(lib.ck_burgers_solve(plan, native.pointer(initial), native.pointer(out)) == 0,
                       "Native Burgers line solver failed")
        return out
    finally:
        lib.ck_burgers_plan_destroy(plan)


def public_probes(lib):
    probe = lib.ck_burgers_plane_public_fluctuations
    probes = []
    for axis in (0, 1):
        for left, right in ((0.0, 0.0), (-0.0, -0.0), (0.0, -0.0), (0.625, 0.625), (-0.375, -0.375),
                            (0.0, 0.75), (-0.25, 0.0), (-0.375, 0.5), (0.75, -0.375)):
            scale = max(abs(left), abs(right))
            flux_change = 0.5 * (right**2 - left**2)
            jump = right - left
            exact = (0.5 * (flux_change - scale * jump), 0.5 * (flux_change + scale * jump))
            for guard in (0, 1):
                minus, plus = ct.c_double(), ct.c_double()
                probe(axis, guard, left, right, ct.byref(minus), ct.byref(plus))
                result = (minus.value, plus.value)
                raw_double_zero = not guard and scale == 0.0
                if raw_double_zero:
                    native.require(all(math.isnan(x) for x in result), "Raw (0,0) probe did not report NaNs")
                else:
                    native.require(max(abs(a - b) for a, b in zip(exact, result, strict=True)) <= 1e-15,
                                   f"Public fluctuation differs at ({axis},{left},{right}): {result}")
                probes.append({"axis": axis, "guarded": bool(guard), "pair": [left, right],
                               "outputs": ["NaN", "NaN"] if raw_double_zero else list(result),
                               "oracle": list(exact)})

    cfg = native.config(4, "0.03125")
    initial, out = np.zeros((4, 4)), np.full((4, 4), 0.5625)
    stats = native.Stats()
    status = lib.ck_burgers_plane_public_raw_solve(ct.byref(cfg), native.pointer(initial), native.pointer(out),
                                                  ct.byref(stats), native.Observer(), None)
    native.require(status == 4 and np.all(out == 0.5625), "Raw zero control failed to reject without writing")
    return {"fluctuation_probes": probes, "raw_zero_solve_status": status, "raw_zero_output_unchanged": True}


def rational_cases(lib):
    matrix = [[1, 3, 5, -2], [2, 4, 0, -3], [4, -1, -3, 2], [-2, -4, 2, 3]]
    cases = []
    for name, periodic, positive in (("signed_periodic", (True, True), False),
                                      ("signed_open_x", (False, True), False),
                                      ("positive_periodic", (True, True), True)):
        q = [[Fraction(1, 2) + Fraction(x, 16) if positive else Fraction(x, 8) for x in line] for line in matrix]
        initial = np.array(q, dtype=np.float64)
        cfg = native.config(4, "0.03125", periodic)
        scale = Fraction.from_float(cfg.dt) * cfg.n
        stage1, final, flux, slopes, wraps = reference.rational_step(q, scale, periodic)
        native.require(all(count > 0 for stage in slopes for count in stage)
                       and all(count > 0 for axis, count in enumerate(wraps[0]) if periodic[axis]),
                       f"Inactive slope or wraparound comparison in {name}")
        evidence, fields, snapshot = _methods(lib, initial, cfg, raw=positive)
        stage_gap = float(np.max(abs(snapshot[0, 0] - np.array(stage1, dtype=np.float64))))
        gaps = {key: float(np.max(abs(value - np.array(final, dtype=np.float64)))) for key, value in fields.items()}
        exact_transfer = Fraction.from_float(cfg.dt) * sum(flux) / (2 * cfg.n)
        transfer_gaps = {provider: abs(float(exact_transfer) - result["boundary_mass"])
                         for provider, result in evidence["providers"].items()}
        native.require(max(stage_gap, *gaps.values(), *transfer_gaps.values()) <= 2e-14,
                       f"{name} rational comparison failed")
        mutation_gaps = {}
        if name == "signed_periodic":
            for mutation in ("sign", "neighbor", "volume"):
                _, wrong, *_ = reference.rational_step(q, scale, periodic, mutation)
                defect = float(np.max(abs(np.array(wrong, dtype=np.float64) - fields["generated"])))
                native.require(defect > 1e-4, f"Rational witness failed to detect {mutation} defect")
                mutation_gaps[mutation] = defect
        cases.append({"case": name, **evidence, "oracle_final_sha256": native.field_sha256(np.array(final, dtype=np.float64)),
                      "stage1_error": stage_gap, "final_errors": gaps, "transfer_errors": transfer_gaps,
                      "exact_cumulative_transfer": [exact_transfer.numerator, exact_transfer.denominator],
                      "nonzero_slopes_by_stage": slopes, "active_wraps_by_stage": wraps, "mutation_gaps": mutation_gaps})
    return cases


def run_suite(lib):
    """Run the complete PRD suite against an already loaded, matched library."""
    probes = public_probes(lib)
    rational = rational_cases(lib)
    cases = []

    def run(name, initial, time, periodic=(True, True), *, raw=False, reference_field=None):
        cfg = native.config(initial.shape[0], time, periodic)
        data, output, _ = _methods(lib, initial, cfg, raw=raw)
        row = {"case": name, **data, "initial_range": [float(initial.min()), float(initial.max())]}
        if reference_field is not None:
            row["mean_absolute_errors"] = {key: float(np.mean(abs(value - reference_field)))
                                           for key, value in output.items()}
        cases.append(row)
        return row, output

    for n in fixtures.GRIDS:
        cfg = native.config(n, "0.30")
        along_x = fixtures.harmonic(n, 1, 0)
        initial_line = np.ascontiguousarray(along_x[0])
        solved_line = line_solve(lib, initial_line, cfg)
        for axis, initial, expected in (("x", along_x, solved_line[None, :]),
                                        ("y", fixtures.harmonic(n, 0, 1), solved_line[:, None])):
            row, output = run(f"line_{axis}", initial, "0.30")
            gaps = {key: float(np.max(abs(value - expected))) for key, value in output.items()}
            native.require(max(gaps.values()) <= 1e-11, f"Line reduction failed for {axis}/{n}: {gaps}")
            row["max_line_gaps"] = gaps

        q8 = fixtures.smooth_diagonal(n, 0.04, 8)
        q16 = fixtures.smooth_diagonal(n, 0.04, 16)
        quadrature_gap = float(np.max(abs(q8 - q16)))
        native.require(quadrature_gap <= 3e-13, f"Diagonal quadrature refinement failed at {n}")
        smooth, _ = run("smooth_diagonal", fixtures.harmonic(n, 1, 1), "0.04", reference_field=q16)
        smooth["max_quadrature_refinement_gap"] = quadrature_gap
        stationary = fixtures.harmonic(n, 1, -1)
        run("stationary_diagonal", stationary, "0.1", reference_field=stationary)

        positive = fixtures.mixed_initial(n)
        signed = fixtures.mixed_initial(n, signed=True)
        patch = fixtures.patch_initial(n)
        native.require(1/8 <= float(positive.min()) <= float(positive.max()) <= 7/8
                       and float(signed.min()) < 0 < float(signed.max())
                       and abs(float(patch.mean()) - 0.75 / 16) <= 1e-15,
                       f"Mixed or patch fixture failed initial conditions at {n}")
        run("mixed", positive, "0.1", raw=True)
        run("mixed_signed", signed, "0.1")
        run("patch", patch, "0.1")
        for mode, periodic in (("open_xy", (False, False)), ("open_x", (False, True)), ("open_y", (True, False))):
            for sign in (-1, 1):
                profile = fixtures.monotone_open_initial(n, periodic, sign)
                label = f"{mode}_{'gain' if sign < 0 else 'loss'}"
                row, _ = run(label, profile, "0.1", periodic)
                native.require(all(-sign * result["boundary_mass"] > 1e-3
                                   and -sign * result["mass_change"] > 1e-3
                                   for result in row["providers"].values()),
                               f"{label} missing prescribed transfer sign at {n}")

    for name, value, periodic in (("zero", 0.0, (True, True)),
                                  ("constant_negative_open_x", -0.375, (False, True)),
                                  ("constant_positive_open_y", 0.625, (True, False))):
        initial = np.full((32, 32), value)
        _, output = run(name, initial, "0.1", periodic, raw=value > 0)
        native.require(all(np.array_equal(field, initial) for field in output.values()), f"Failure to preserve {name}")

    rates = {}
    for case, minimum_order in (("smooth_diagonal", 1.4), ("stationary_diagonal", 1.3)):
        errors = [row["mean_absolute_errors"] for row in cases if row["case"] == case]
        rates[case] = {}
        for provider in ("generated", "guarded"):
            values = [row[provider] for row in errors]
            order = math.log2(values[-2] / values[-1])
            native.require(values[0] > values[1] > values[2] > 0 and order >= minimum_order,
                           f"{provider}/{case} convergence gate failed with {values} and order {order}")
            rates[case][provider] = {"errors": values, "last_refinement_order": order}

    variant_checks = {}
    for n in (64, 128):
        for name in ("mixed", "patch"):
            hashes = {native.field_sha256(fixtures.timing_initial(name, n, variant)) for variant in range(128)}
            native.require(len(hashes) == 128, f"Timing variants repeat for {name}/{n}")
            variant_checks[f"{name}-{n}"] = len(hashes)
    providers = [provider for row in (*cases, *rational) for provider in row["providers"].values()]
    return {"case_count": len(cases), "rational_case_count": len(rational), "cases": cases,
            "native_solve_count": len(providers), "observed_frame_count": sum(p["observed_frames"] for p in providers),
            "rational_cases": rational, "public_probes": probes, "convergence": rates,
            "unique_timing_input_counts": variant_checks}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="Path to the pinned upstream C source")
    parser.add_argument("--cc", default=os.environ.get("CC", "clang"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    native.require(not args.output.exists(), f"Archive already exists: {args.output}")
    with tempfile.TemporaryDirectory(prefix="ck-burgers-plane-") as temp:
        library, build = native.build(temp, args.source, args.cc)
        result = run_suite(native.open_library(library))
        native.require(build["sources_sha256"] == native.sources(), "A source changed during verification")
        native.require(build["library_sha256"] == native.sha256(library), "The library changed during verification")
    result.update({"build": build, "python": platform.python_version(), "numpy": np.__version__,
                   "physical_tolerance": audit.PHYSICAL_TOL, "field_tolerance": audit.FIELD_TOL})
    with args.output.open("x") as stream:
        stream.write(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(f"Verified {result['case_count']} fixtures, {result['rational_case_count']} rational cases "
          f"and {result['native_solve_count']} native solves")


if __name__ == "__main__":
    main()
