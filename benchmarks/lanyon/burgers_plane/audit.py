"""Validate each observed native stage and the complete caller-owned output."""

import ctypes as ct
import math

import numpy as np

import native
import reference


PHYSICAL_TOL = 1e-11
FIELD_TOL = 1e-10


def execute(lib, provider, cfg, initial, *, independent=True, capture=False, compare=None, positive=False):
    """Audit one solve and optionally compare every stored stage with a peer solve."""
    n, steps = cfg.n, cfg.steps
    periodic = (bool(cfg.periodic_x), bool(cfg.periodic_y))
    native.require(initial.shape == (n, n) and initial.dtype == np.float64 and initial.flags.c_contiguous,
                   "Initial field must be an x-fast square binary64 array")
    lower, upper = float(initial.min()), float(initial.max())
    native.require(math.isfinite(lower) and math.isfinite(upper) and max(abs(lower), abs(upper)) <= cfg.speed_bound,
                   "Initial field exceeds finite speed bound")
    native.require(not positive or lower >= 1/8, "Strictly positive fixture lower bound missing")
    output = np.full_like(initial, np.nan)
    stats = native.Stats()
    initial_hash = native.field_sha256(initial)
    snapshots = np.empty((steps, 2, n, n)) if capture else None
    reference_q = initial
    previous = initial
    count = 0
    cumulative = 0.0
    dx, dt = 1 / n, cfg.dt
    initial_mass = float(initial.mean())
    minimum_trace = math.inf
    metrics = dict(max_range_excess=0.0, max_mass_residual=0.0, max_euler_mass_residual=0.0,
                   max_stage_flux_gap=0.0, max_reference_field_gap=0.0, max_cross_field_gap=0.0)
    failure = []

    def check_range(q):
        low, high = float(q.min()), float(q.max())
        native.require(math.isfinite(low) and math.isfinite(high), "Native stage contains a nonfinite value")
        metrics["max_range_excess"] = max(metrics["max_range_excess"], lower - low, high - upper)

    @native.Observer
    def observe(step, current_ptr, stage1_ptr, report_ptr, _user):
        nonlocal count, previous, cumulative, minimum_trace, reference_q
        try:
            native.require(step == count and step <= steps and bool(stage1_ptr) == (step > 0),
                           f"Unexpected callback frame {step} for {provider}")
            count += 1
            current = np.ctypeslib.as_array(current_ptr, (n * n,)).reshape(n, n)
            report = report_ptr.contents
            check_range(current)
            native.require(report.steps == step and report.rhs_evaluations == 2 * step
                           and abs(report.time - dt * step) < 1e-14,
                           "Native step schedule or work differs from the requested schedule")
            if step == 0:
                native.require(native.field_sha256(current) == initial_hash and report.boundary_mass == 0.0,
                               "Native initial callback altered the input or boundary mass")
                return 0
            stage1 = np.ctypeslib.as_array(stage1_ptr, (n * n,)).reshape(n, n)
            check_range(stage1)
            if positive:
                minimum_trace = min(minimum_trace, reference.trace_minimum(previous, periodic),
                                    reference.trace_minimum(stage1, periodic))
            f1 = reference.boundary_flux(previous, periodic)
            f2 = reference.boundary_flux(stage1, periodic)
            native.require(math.isfinite(report.first_stage_flux) and math.isfinite(report.second_stage_flux),
                           "Reported stage flux is nonfinite")
            metrics["max_stage_flux_gap"] = max(metrics["max_stage_flux_gap"],
                                                 abs(f1 - report.first_stage_flux),
                                                 abs(f2 - report.second_stage_flux))
            previous_mass = float(previous.mean())
            current_mass = float(current.mean())
            transfer = (dx * dt) * (0.5 * f1 + 0.5 * f2)
            cumulative += transfer
            native.require(math.isfinite(report.boundary_mass), "Reported boundary transfer is nonfinite")
            metrics["max_mass_residual"] = max(metrics["max_mass_residual"], abs(current_mass - initial_mass - cumulative),
                                                abs(current_mass - previous_mass - transfer),
                                                abs(cumulative - report.boundary_mass))
            stage_mass_residual = abs(float(stage1.mean()) - previous_mass - (dx * dt) * f1)
            metrics["max_euler_mass_residual"] = max(metrics["max_euler_mass_residual"], stage_mass_residual)
            if independent:
                a, _ = reference.euler(reference_q, n * dt, periodic)
                b, _ = reference.euler(a, n * dt, periodic)
                reference_q = 0.5 * reference_q + 0.5 * b
                metrics["max_reference_field_gap"] = max(metrics["max_reference_field_gap"],
                                                           float(np.max(abs(stage1 - a))),
                                                           float(np.max(abs(current - reference_q))))
            if compare is not None:
                metrics["max_cross_field_gap"] = max(metrics["max_cross_field_gap"],
                                                       float(np.max(abs(stage1 - compare[step - 1, 0]))),
                                                       float(np.max(abs(current - compare[step - 1, 1]))))
            if capture:
                snapshots[step - 1, 0] = stage1
                snapshots[step - 1, 1] = current
                previous = snapshots[step - 1, 1]
            else:
                previous = current.copy()
            return 0
        except Exception as exc:
            failure.append(exc)
            return 1

    solve = getattr(lib, native.PROVIDERS[provider])
    status = solve(ct.byref(cfg), native.pointer(initial), native.pointer(output), ct.byref(stats), observe, None)
    if failure:
        raise failure[0]
    native.require(status == 0 and count == steps + 1 and stats.steps == steps and stats.rhs_evaluations == 2 * steps,
                   f"{provider} returned {status} or stopped before the complete schedule")
    native.require(native.field_sha256(output) == native.field_sha256(previous) and native.field_sha256(initial) == initial_hash,
                   "Final native callback and output differ or the initial field was overwritten")
    native.require(math.isfinite(stats.boundary_mass) and abs(stats.boundary_mass - cumulative) <= PHYSICAL_TOL,
                   "Final boundary mass misses the independent cumulative integral")
    if all(periodic):
        native.require(stats.boundary_mass == 0.0 and stats.first_stage_flux == 0.0 and stats.second_stage_flux == 0.0,
                       "Native periodic solve reported a boundary transfer")
    native.require(not positive or minimum_trace >= 1/8,
                   f"{provider} minimum reconstructed trace fell below 1/8: {minimum_trace}")
    native.require(max(metrics[key] for key in ("max_range_excess", "max_mass_residual", "max_euler_mass_residual",
                                                "max_stage_flux_gap")) <= PHYSICAL_TOL,
                   f"{provider} exceeded physical tolerance: {metrics}")
    native.require(max(metrics["max_reference_field_gap"], metrics["max_cross_field_gap"]) <= FIELD_TOL,
                   f"{provider} exceeded field comparison tolerance: {metrics}")
    metadata = {**metrics, "steps": stats.steps, "observed_frames": count, "rhs_evaluations": stats.rhs_evaluations,
                "boundary_mass": stats.boundary_mass, "independent_boundary_mass": cumulative,
                "mass_change": float(output.mean()) - initial_mass, "initial_sha256": initial_hash,
                "final_sha256": native.field_sha256(output), "minimum_trace": minimum_trace if positive else None}
    return metadata, output, snapshots
