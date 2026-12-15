"""Reuse the original cases and check independent finite-volume observables."""

from dataclasses import dataclass
import math
from pathlib import Path
import random
import runpy
from types import SimpleNamespace

import numpy as np

import records


HERE = Path(__file__).resolve().parent
ORIGINAL = runpy.run_path(str(HERE.parent / "burgers/run.py"))
GRID_SIZES = (64, 128, 256, 512)
DENSE_SEED = 3510929
TOL = 1e-11
FORM_TOL = 3e-13


@dataclass(frozen=True)
class Case:
    name: str
    initial: np.ndarray
    time: str
    periodic: bool
    length: str = "1"
    speed: str = "1"
    expected: np.ndarray | None = None
    shock: float | None = None
    transfer_sign: int = 0
    stationary: bool = False

    @property
    def label(self):
        return f"{self.name}-{self.initial.size}"


def cases():
    for entry in ORIGINAL["CASES"]:
        for n in GRID_SIZES:
            initial, expected, shock = ORIGINAL["phases"](entry, n)
            yield Case(entry.name, initial, str(entry.t), entry.periodic, expected=expected, shock=shock)
    rng = random.Random(DENSE_SEED)
    dense = np.array([rng.randint(-192, 192) / 256 for _ in range(17)])
    for periodic in (True, False):
        suffix = "periodic" if periodic else "open"
        yield Case(f"seeded_{suffix}", dense, "0.12", periodic, length="1.3", speed="0.875")
        yield Case(f"signed_zero_{suffix}", np.array([0.0, -0.0] * 4), "0.13", periodic, stationary=True)
        yield Case(f"constant_{suffix}", np.full(9, -0.375), "0.13", periodic, stationary=True)
    gradient = np.array([0.8125, 0.5, 0.125, 0.0, -0.125, -0.375, -0.25, 0.125])
    yield Case("open_mass_gain", gradient, "0.18", False, length="1.3", transfer_sign=1)
    yield Case("open_mass_loss", gradient[::-1], "0.18", False, length="1.3", transfer_sign=-1)
    yield Case("nominal_cfl_roundup", np.array([0.75, -0.125, 0.375]), "0.68", True, length="1.7")


def physics(case, trace, report, baseline):
    q, transfer, total = (trace[name] for name in ("field", "transfer", "cumulative"))
    dx, dt = (records.decode(report[f"{name}_bits"]) for name in ("dx", "dt"))
    mass = np.array([dx * math.fsum(row) for row in q])
    range_excess = max(0.0, float(q[0].min() - q.min()), float(q.max() - q[0].max()))
    variation = np.sum(abs(np.diff(q, axis=1)), axis=1)
    if case.periodic:
        variation += abs(q[:, 0] - q[:, -1])
    tv_rise = max(0.0, float(np.diff(variation).max()))
    per_step_residual = float(np.max(abs(np.diff(mass) - transfer[1:])))
    total_residual = float(np.max(abs(mass - mass[0] - total)))
    metrics = {"max_range_excess": range_excess, "max_step_tv_rise": tv_rise,
               "max_step_mass_residual": per_step_residual, "max_integrated_mass_residual": total_residual}
    records.require(max(metrics.values()) <= TOL, f"{case.label} failed a physical check: {metrics}")

    # The baseline uses conservative interface flux differences instead of the
    # Lean and C fluctuation sum and includes the two stage boundary fluxes.
    independent_euler = ORIGINAL["independent_euler"]
    cfg, info = SimpleNamespace(periodic=case.periodic), SimpleNamespace(dx=dx, dt=dt)
    accum = field_gap = transfer_gap = 0.0
    for step, before in enumerate(q[:-1], start=1):
        first, incoming = independent_euler(before, cfg, info)
        second, outgoing = independent_euler(first, cfg, info)
        field_gap = max(field_gap, float(np.max(abs(0.5 * before + 0.5 * second - q[step]))))
        transfer_gap = max(transfer_gap, abs(dt * (0.5 * incoming + 0.5 * outgoing) - transfer[step]))
        accum += float(transfer[step])
        records.require(records.bits(accum) == records.bits(total[step]),
                        f"{case.label} cumulative encoded transfer differs at step {step}")
    records.require(max(field_gap, transfer_gap) <= FORM_TOL,
                    f"{case.label} differs from independent flux form")
    records.require(records.bits(accum) == report["native_solve_transfer_bits"],
                    f"{case.label} total differs from the complete native solve")
    if case.periodic or case.stationary:
        records.require(not np.any(transfer != 0.0), f"{case.label} has spurious boundary transfer")
    if case.stationary:
        records.require(np.all(q == q[0]), f"{case.label} changed a stationary field")
    if case.transfer_sign:
        records.require(len(q) > 2 and np.all(case.transfer_sign * transfer[1:] > 0.0)
                        and case.transfer_sign * accum > 1e-3
                        and case.transfer_sign * (mass[-1] - mass[0]) > 1e-3
                        and np.any(q[-1, [0, -1]] != q[0, [0, -1]]),
                        f"{case.label} lacks the requested transfer sign, mass change or endpoint change")
    metrics.update({"initial_mass": mass[0], "final_mass": mass[-1],
                    "integrated_transfer": accum, "positive_transfers": int(np.count_nonzero(transfer > 0)),
                    "negative_transfers": int(np.count_nonzero(transfer < 0)),
                    "first_transfer": float(transfer[1]), "last_transfer": float(transfer[-1]),
                    "initial_endpoints": q[0, [0, -1]].tolist(), "final_endpoints": q[-1, [0, -1]].tolist(),
                    "initial_tv": float(variation[0]), "final_tv": float(variation[-1]),
                    "max_independent_flux_form_field_gap": field_gap, "max_independent_transfer_gap": transfer_gap})
    if case.expected is not None:
        error = abs(q[-1] - case.expected)
        l1 = float(error.mean())
        shock_error = None
        n = q.shape[1]
        if case.shock is not None:
            face = 1 + int(np.argmax(q[-1, :-1] - q[-1, 1:]))
            shock_error = abs(face - n * case.shock)
        previous = baseline["cases"][case.name][str(n)]["ck"]
        gap = float(np.max(abs(q[-1] - previous["final_samples"])))
        records.require(gap <= TOL, f"{case.label} differs from archived native output")
        records.require(n < 128 or (l1 < 0.04 and (shock_error or 0) <= 3),
                        f"{case.label} misses the original L1 or shock position limit")
        metrics.update({"final_l1_cell_average_error": l1, "final_max_cell_average_error": float(error.max()),
                        "shock_error_cells": shock_error, "max_original_final_field_gap": gap})
    return metrics


def convergence(rows):
    orders = {}
    for entry in ORIGINAL["CASES"]:
        errors = {row["schedule"]["cells"]: row["physics"]["final_l1_cell_average_error"]
                  for row in rows if row["case"] == entry.name}
        records.require(set(errors) == set(GRID_SIZES), "Original grid coverage differs")
        orders[entry.name] = math.log(errors[128] / errors[512], 4)
        records.require(orders[entry.name] >= entry.min_order, f"{entry.name} misses the original convergence limit")
    return orders
