#!/usr/bin/env python3
"""Deterministic reproductions for the reconstructed periodic schemes.

Exact piecewise-data runs use Fraction. Sine-mode runs use Python binary64 and are
explicitly illustrative; neither executor is linked to generated C code.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Callable, Iterable, Sequence, TypeVar


ROOT = Path(__file__).resolve().parent
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"
Scalar = TypeVar("Scalar", Fraction, float)
BINARY64_TOLERANCE = 2e-13


def source_minmod(x: Scalar, y: Scalar) -> Scalar:
    return max(0, min(x, y)) + min(0, max(x, y))


def minmod_slopes(u: Sequence[Scalar]) -> list[Scalar]:
    n = len(u)
    return [source_minmod(u[j] - u[(j - 1) % n], u[(j + 1) % n] - u[j]) for j in range(n)]


def upwind_step(u: Sequence[Scalar], nu: Scalar) -> list[Scalar]:
    n = len(u)
    magnitude = abs(nu)
    if nu >= 0:
        return [(1 - magnitude) * u[j] + magnitude * u[(j - 1) % n] for j in range(n)]
    return [(1 - magnitude) * u[j] + magnitude * u[(j + 1) % n] for j in range(n)]


def minmod_step(u: Sequence[Scalar], nu: Scalar) -> list[Scalar]:
    n = len(u)
    magnitude = abs(nu)
    slopes = minmod_slopes(u)
    half = Fraction(1, 2) if isinstance(u[0], Fraction) else 0.5
    if nu >= 0:
        right = [u[j] + half * slopes[j] for j in range(n)]
        return [u[j] - magnitude * (right[j] - right[(j - 1) % n]) for j in range(n)]
    left = [u[j] - half * slopes[j] for j in range(n)]
    return [u[j] + magnitude * (left[(j + 1) % n] - left[j]) for j in range(n)]


def diffusion_step(u: Sequence[Scalar], mu: Scalar) -> list[Scalar]:
    n = len(u)
    return [mu * u[(j - 1) % n] + (1 - 2 * mu) * u[j] + mu * u[(j + 1) % n] for j in range(n)]


def combined_step(u: Sequence[Scalar], nu: Scalar, mu: Scalar) -> list[Scalar]:
    n = len(u)
    magnitude = abs(nu)
    if nu >= 0:
        return [
            (magnitude + mu) * u[(j - 1) % n]
            + (1 - magnitude - 2 * mu) * u[j]
            + mu * u[(j + 1) % n]
            for j in range(n)
        ]
    return [
        mu * u[(j - 1) % n]
        + (1 - magnitude - 2 * mu) * u[j]
        + (magnitude + mu) * u[(j + 1) % n]
        for j in range(n)
    ]


def evolve(
    initial: Sequence[Scalar], steps: int, step: Callable[[Sequence[Scalar]], list[Scalar]]
) -> list[Scalar]:
    state = list(initial)
    for _ in range(steps):
        state = step(state)
    return state


def total_variation(u: Sequence[Scalar]) -> Scalar:
    return sum((abs(u[(j + 1) % len(u)] - u[j]) for j in range(len(u))), start=type(u[0])(0))


def shifted(u: Sequence[Scalar], cells: int) -> list[Scalar]:
    n = len(u)
    return [u[(j - cells) % n] for j in range(n)]


def max_error(u: Sequence[Scalar], reference: Sequence[Scalar]) -> Scalar:
    return max(abs(x - y) for x, y in zip(u, reference, strict=True))


def scalar_text(value: Fraction | float | None) -> str:
    if value is None:
        return "not-applicable"
    if isinstance(value, Fraction):
        return str(value.numerator) if value.denominator == 1 else f"{value.numerator}/{value.denominator}"
    if not math.isfinite(value):
        raise ValueError("non-finite binary64 result")
    if abs(value) <= BINARY64_TOLERANCE:
        return "0"
    return format(value, ".12g")


@dataclass(frozen=True)
class Run:
    scenario: str
    scheme: str
    arithmetic: str
    n: int
    steps: int
    nu: Fraction | float
    mu: Fraction | float
    initial: Sequence[Fraction | float]
    final: Sequence[Fraction | float]
    reference: Sequence[Fraction | float] | None
    reference_kind: str
    error_ceiling: float | None = None

    def row(self) -> dict[str, str]:
        initial_mass = sum(self.initial)
        final_mass = sum(self.final)
        return {
            "scenario": self.scenario,
            "scheme": self.scheme,
            "arithmetic": self.arithmetic,
            "n": str(self.n),
            "steps": str(self.steps),
            "nu": scalar_text(self.nu),
            "mu": scalar_text(self.mu),
            "initial_tv": scalar_text(total_variation(self.initial)),
            "final_tv": scalar_text(total_variation(self.final)),
            "initial_min": scalar_text(min(self.initial)),
            "final_min": scalar_text(min(self.final)),
            "initial_max": scalar_text(max(self.initial)),
            "final_max": scalar_text(max(self.final)),
            "mass_error": scalar_text(final_mass - initial_mass),
            "max_norm_error": scalar_text(
                max_error(self.final, self.reference) if self.reference is not None else None
            ),
            "error_ceiling": scalar_text(self.error_ceiling),
            "reference_kind": self.reference_kind,
        }


def exact_runs() -> list[Run]:
    q = Fraction
    n = 64
    flat = [q(1) if 8 <= j < 24 else q(0) for j in range(n)]
    pulse = [q(1) if j == 8 else q(0) for j in range(n)]
    nu = q(1, 2)
    steps = 32
    flat_final = evolve(flat, steps, lambda u: minmod_step(u, nu))
    pulse_final = evolve(pulse, steps, lambda u: minmod_step(u, nu))

    alternating = [q(0), q(1), q(0), q(1)]
    upwind_bad = upwind_step(alternating, q(5, 4))
    four_cell = [q(0), q(1), q(0), q(-1)]
    endpoint = minmod_step(four_cell, q(2, 3))
    above = minmod_step(four_cell, q(3, 4))
    endpoint_reference = [q(-1), q(2, 3), q(1), q(-2, 3)]
    above_reference = [q(-9, 8), q(5, 8), q(9, 8), q(-5, 8)]
    diffusion_final = evolve(flat, 16, lambda u: diffusion_step(u, q(1, 4)))
    combined_final = evolve(flat, 16, lambda u: combined_step(u, q(1, 4), q(1, 4)))

    ramp = [q(0), q(1), q(2), q(3)]
    negative_upwind = upwind_step(ramp, q(-1, 2))
    negative_minmod = minmod_step(ramp, q(-1, 2))
    negative_combined = combined_step(ramp, q(-1, 4), q(1, 4))
    zero_velocity_state = [q(1), q(-1)]
    zero_velocity_final = evolve(zero_velocity_state, 1, lambda u: upwind_step(u, q(0)))
    zero_time_state = [q(7)]
    zero_time_final = evolve(zero_time_state, 0, lambda u: upwind_step(u, q(0)))
    r2_witness_state = [q(0), q(1)]
    r2_witness = upwind_step(r2_witness_state, q(2))
    r3_diffusion_state = [q(1), q(0)]
    r3_diffusion_witness = diffusion_step(r3_diffusion_state, q(1))
    r3_combined_witness = combined_step(r3_diffusion_state, q(1), q(1))

    return [
        Run("flat-top", "minmod-advection", "exact-rational", n, steps, nu, q(0), flat,
            flat_final, shifted(flat, 16), "exact integer-cell translation"),
        Run("nonnegative-pulse", "minmod-advection", "exact-rational", n, steps, nu, q(0),
            pulse, pulse_final, shifted(pulse, 16), "exact integer-cell translation"),
        Run("upwind-cfl-violation", "signed-upwind-advection", "exact-rational", 4, 1,
            q(5, 4), q(0), alternating, upwind_bad, None,
            "not-applicable: noninteger unstable extension"),
        Run("minmod-cfl-endpoint", "minmod-advection", "exact-rational", 4, 1, q(2, 3), q(0),
            four_cell, endpoint, endpoint_reference, "closed-form one-step values"),
        Run("minmod-cfl-violation", "minmod-advection", "exact-rational", 4, 1, q(3, 4), q(0),
            four_cell, above, above_reference, "closed-form one-step values"),
        Run("diffusion-only-flat-top", "centered-diffusion", "exact-rational", n, 16, q(0),
            q(1, 4), flat, diffusion_final, None,
            "not-applicable: discontinuous diffusion profile"),
        Run("combined-flat-top", "upwind-plus-centered-diffusion", "exact-rational", n, 16,
            q(1, 4), q(1, 4), flat, combined_final, None,
            "not-applicable: discontinuous advection-diffusion profile"),
        Run("negative-upwind-branch", "signed-upwind-advection", "exact-rational", 4, 1,
            q(-1, 2), q(0), ramp, negative_upwind,
            [q(1, 2), q(3, 2), q(5, 2), q(3, 2)],
            "closed-form one-step values"),
        Run("negative-minmod-branch", "minmod-advection", "exact-rational", 4, 1,
            q(-1, 2), q(0), ramp, negative_minmod,
            [q(1, 4), q(3, 2), q(11, 4), q(3, 2)],
            "closed-form one-step values"),
        Run("negative-combined-branch", "upwind-plus-centered-diffusion", "exact-rational", 4,
            1, q(-1, 4), q(1, 4), ramp, negative_combined,
            [q(5, 4), q(5, 4), q(9, 4), q(5, 4)],
            "closed-form one-step values"),
        Run("zero-velocity-identity", "signed-upwind-advection", "exact-rational", 2, 1,
            q(0), q(0), zero_velocity_state, zero_velocity_final, zero_velocity_state,
            "closed-form identity (a = 0)"),
        Run("zero-time-identity", "signed-upwind-advection", "exact-rational", 1, 0,
            q(0), q(0), zero_time_state, zero_time_final, zero_time_state,
            "closed-form identity (dt = 0)"),
        Run("r2-upwind-witness", "signed-upwind-advection", "exact-rational", 2, 1,
            q(2), q(0), r2_witness_state, r2_witness, [q(2), q(-1)],
            "closed-form one-step values (CFL witness)"),
        Run("r3-diffusion-witness", "centered-diffusion", "exact-rational", 2, 1,
            q(0), q(1), r3_diffusion_state, r3_diffusion_witness, [q(-1), q(2)],
            "closed-form one-step values (diffusion-number witness)"),
        Run("r3-combined-witness", "upwind-plus-centered-diffusion", "exact-rational", 2, 1,
            q(1), q(1), r3_diffusion_state, r3_combined_witness, [q(-2), q(3)],
            "closed-form one-step values (combined-number witness)"),
    ]


def sine_state(n: int) -> list[float]:
    return [math.sin(2.0 * math.pi * (j + 0.5) / n) for j in range(n)]


def float_runs() -> list[Run]:
    n = 64
    dx = 1.0 / n
    initial = sine_state(n)

    nu = 0.5
    adv_steps = 2 * n
    upwind_final = evolve(initial, adv_steps, lambda u: upwind_step(u, nu))
    minmod_final = evolve(initial, adv_steps, lambda u: minmod_step(u, nu))
    adv_reference = sine_state(n)  # one complete period

    mu = 0.25
    diffusion_steps = n
    diffusion_final = evolve(initial, diffusion_steps, lambda u: diffusion_step(u, mu))
    diffusion_time = diffusion_steps * mu * dx * dx  # D = 1
    diffusion_factor = math.exp(-4.0 * math.pi * math.pi * diffusion_time)
    diffusion_reference = [diffusion_factor * value for value in initial]

    combined_nu = 0.25
    combined_mu = 0.25
    combined_steps = n
    combined_final = evolve(
        initial, combined_steps, lambda u: combined_step(u, combined_nu, combined_mu)
    )
    combined_time = combined_steps * combined_nu * dx  # a = 1
    diffusivity = combined_mu * dx * dx / (combined_nu * dx)
    combined_factor = math.exp(-4.0 * math.pi * math.pi * diffusivity * combined_time)
    combined_reference = [
        combined_factor * math.sin(2.0 * math.pi * (((j + 0.5) * dx - combined_time) % 1.0))
        for j in range(n)
    ]

    negative_upwind_final = evolve(initial, adv_steps, lambda u: upwind_step(u, -nu))
    negative_minmod_final = evolve(initial, adv_steps, lambda u: minmod_step(u, -nu))

    # R6 upwind global-error-ceiling reproduction: u0 = sin on a period-2*pi
    # domain, so dx = 2*pi/n and M = 1 exactly (since |sin''| = |sin| <= 1).
    # a and nu are chosen so the run lands on a clean fraction of the period.
    ceiling_n = 128
    ceiling_dx = 2.0 * math.pi / ceiling_n
    ceiling_a = 1.0
    ceiling_nu = 0.5
    ceiling_dt = ceiling_nu * ceiling_dx / ceiling_a
    ceiling_steps = 64  # n * dt = pi/2, a quarter period
    ceiling_m = 1.0
    # Cell-centered sampling x_j = (j + 1/2) * dx; the Lean model (samplePoint) is
    # node-centered x_j = j * dx. The half-cell phase offset does not affect the R6
    # ceiling: M = |sin''| = 1 regardless of phase, and both initial state and the
    # analytic reference share the same offset, so the measured error and the proven
    # ceiling are compared on a consistent grid.
    ceiling_initial = [math.sin((j + 0.5) * ceiling_dx) for j in range(ceiling_n)]
    ceiling_final = evolve(
        ceiling_initial, ceiling_steps, lambda u: upwind_step(u, ceiling_nu)
    )
    ceiling_time = ceiling_steps * ceiling_dt
    ceiling_reference = [
        math.sin((j + 0.5) * ceiling_dx - ceiling_a * ceiling_time)
        for j in range(ceiling_n)
    ]
    # Proven ceiling (R6 upwind_global_error_bound, no 1/2 factor):
    # ||numerical_n - exact_n||_inf <= (1 + nu) * a * (n*dt) * M * dx
    ceiling_bound = (1.0 + ceiling_nu) * ceiling_a * ceiling_time * ceiling_m * ceiling_dx

    # R7 upwind global-error-ceiling reproduction, negative-velocity mirror: same
    # grid and Courant number as the R6 witness above, but a = -1 (negative), so
    # nu = a*dt/dx is negative and upwind_step takes its a<0 (right-shift) branch.
    # The proven ceiling (upwind_global_error_bound_general, no 1/2 factor) is
    # stated with |a|, so the numeric ceiling value is identical to the R6 one:
    # ||numerical_n - exact_n||_inf <= (1 + |nu|) * |a| * (n*dt) * M * dx
    neg_ceiling_a = -1.0
    neg_ceiling_abs_a = abs(neg_ceiling_a)
    neg_ceiling_dt = ceiling_nu * ceiling_dx / neg_ceiling_abs_a
    neg_ceiling_signed_nu = neg_ceiling_a * neg_ceiling_dt / ceiling_dx  # = -ceiling_nu
    neg_ceiling_final = evolve(
        ceiling_initial, ceiling_steps, lambda u: upwind_step(u, neg_ceiling_signed_nu)
    )
    neg_ceiling_time = ceiling_steps * neg_ceiling_dt
    neg_ceiling_reference = [
        math.sin((j + 0.5) * ceiling_dx - neg_ceiling_a * neg_ceiling_time)
        for j in range(ceiling_n)
    ]
    neg_ceiling_bound = (
        (1.0 + ceiling_nu) * neg_ceiling_abs_a * neg_ceiling_time * ceiling_m * ceiling_dx
    )

    return [
        Run("periodic-sine-upwind", "signed-upwind-advection", "binary64", n, adv_steps, nu,
            0.0, initial, upwind_final, adv_reference, "analytic periodic translation"),
        Run("periodic-sine-minmod", "minmod-advection", "binary64", n, adv_steps, nu, 0.0,
            initial, minmod_final, adv_reference, "analytic periodic translation"),
        Run("diffusion-only-sine", "centered-diffusion", "binary64", n, diffusion_steps, 0.0,
            mu, initial, diffusion_final, diffusion_reference, "analytic heat-equation sine mode"),
        Run("combined-sine", "upwind-plus-centered-diffusion", "binary64", n, combined_steps,
            combined_nu, combined_mu, initial, combined_final, combined_reference,
            "analytic advection-diffusion sine mode"),
        Run("periodic-sine-upwind-negative", "signed-upwind-advection", "binary64", n,
            adv_steps, -nu, 0.0, initial, negative_upwind_final, adv_reference,
            "analytic periodic translation (negative velocity)"),
        Run("periodic-sine-minmod-negative", "minmod-advection", "binary64", n, adv_steps,
            -nu, 0.0, initial, negative_minmod_final, adv_reference,
            "analytic periodic translation (negative velocity)"),
        Run("upwind-convergence-sine", "signed-upwind-advection", "binary64", ceiling_n,
            ceiling_steps, ceiling_nu, 0.0, ceiling_initial, ceiling_final, ceiling_reference,
            "analytic periodic translation (R6 upwind_global_error_bound witness)",
            error_ceiling=ceiling_bound),
        Run("upwind-convergence-sine-negative", "signed-upwind-advection", "binary64",
            ceiling_n, ceiling_steps, neg_ceiling_signed_nu, 0.0, ceiling_initial,
            neg_ceiling_final, neg_ceiling_reference,
            "analytic periodic translation (R7 upwind_global_error_bound_general "
            "witness, a < 0)",
            error_ceiling=neg_ceiling_bound),
    ]


def validate_runs(runs: Sequence[Run]) -> None:
    by_name = {run.scenario: run for run in runs}
    if len(by_name) != len(runs):
        raise AssertionError("scenario names must be unique")

    for run in runs:
        if len(run.initial) != run.n or len(run.final) != run.n:
            raise AssertionError(f"{run.scenario}: state length mismatch")
        mass_error = sum(run.final) - sum(run.initial)
        if run.arithmetic == "exact-rational":
            if mass_error != 0:
                raise AssertionError(f"{run.scenario}: exact mass was not preserved")
            if run.reference_kind.startswith("closed-form") and run.final != run.reference:
                raise AssertionError(f"{run.scenario}: exact reference mismatch")
        elif abs(float(mass_error)) > BINARY64_TOLERANCE:
            raise AssertionError(f"{run.scenario}: binary64 mass drift exceeds tolerance")

    for name in (
        "flat-top",
        "nonnegative-pulse",
        "diffusion-only-flat-top",
        "combined-flat-top",
        "negative-upwind-branch",
        "negative-minmod-branch",
        "negative-combined-branch",
        "zero-velocity-identity",
        "zero-time-identity",
    ):
        run = by_name[name]
        if total_variation(run.final) > total_variation(run.initial):
            raise AssertionError(f"{name}: TV increased inside the R5 bound")
        if min(run.final) < min(run.initial) or max(run.final) > max(run.initial):
            raise AssertionError(f"{name}: exact range violation")

    if total_variation(by_name["upwind-cfl-violation"].final) <= total_variation(
        by_name["upwind-cfl-violation"].initial
    ):
        raise AssertionError("upwind CFL control did not increase TV")
    endpoint = by_name["minmod-cfl-endpoint"]
    above = by_name["minmod-cfl-violation"]
    if total_variation(endpoint.final) != Fraction(4):
        raise AssertionError("minmod endpoint TV must equal 4")
    if min(endpoint.final) < min(endpoint.initial) or max(endpoint.final) > max(endpoint.initial):
        raise AssertionError("minmod endpoint violated the certified input range")
    if total_variation(above.final) != Fraction(9, 2):
        raise AssertionError("minmod above-bound TV must equal 9/2")

    witnesses = {
        "r2-upwind-witness": [Fraction(2), Fraction(-1)],
        "r3-diffusion-witness": [Fraction(-1), Fraction(2)],
        "r3-combined-witness": [Fraction(-2), Fraction(3)],
    }
    for name, expected in witnesses.items():
        run = by_name[name]
        if run.final != expected or run.reference != expected:
            raise AssertionError(f"{name}: frozen witness value mismatch")
        if not (min(run.final) < min(run.initial) and max(run.final) > max(run.initial)):
            raise AssertionError(f"{name}: witness must violate the input range")

    # Per-scenario ceilings on the sup-norm distance to the analytic reference.
    # These are honest first-order discretization errors at the chosen grids
    # (recorded values ~0.143, ~0.256, ~5.3e-5, ~0.048) with modest headroom;
    # they gate accuracy so a wrong scheme or a wrong reference cannot pass on
    # mass/TV checks alone.
    analytic_error_ceilings = {
        "periodic-sine-upwind": 0.15,
        "periodic-sine-minmod": 0.27,
        "diffusion-only-sine": 1.0e-4,
        "combined-sine": 0.05,
        "periodic-sine-upwind-negative": 0.15,
        "periodic-sine-minmod-negative": 0.27,
    }
    for name, ceiling in analytic_error_ceilings.items():
        run = by_name[name]
        if total_variation(run.final) > total_variation(run.initial) + BINARY64_TOLERANCE:
            raise AssertionError(f"{name}: binary64 TV increased beyond tolerance")
        if run.reference is None:
            raise AssertionError(f"{name}: analytic scenario must carry a reference")
        error = float(max_error(run.final, run.reference))
        if error > ceiling:
            raise AssertionError(
                f"{name}: sup-norm distance to analytic reference {error} "
                f"exceeds ceiling {ceiling}"
            )

    # R6 live guard: the measured upwind error must not exceed the PROVEN
    # ceiling from upwind_global_error_bound, ||e_n||_inf <= (1+nu)*a*(n*dt)*M*dx
    # (no 1/2 factor). This is a genuine nonzero-M check (M = 1 for sin), so
    # both the measured error and the ceiling are real positive numbers.
    convergence_run = by_name["upwind-convergence-sine"]
    if convergence_run.error_ceiling is None:
        raise AssertionError("upwind-convergence-sine: missing proven ceiling")
    if convergence_run.reference is None:
        raise AssertionError("upwind-convergence-sine: missing analytic reference")
    if convergence_run.error_ceiling <= 0:
        raise AssertionError("upwind-convergence-sine: ceiling must be a nonzero-M positive bound")
    convergence_error = float(max_error(convergence_run.final, convergence_run.reference))
    if convergence_error <= 0:
        raise AssertionError("upwind-convergence-sine: measured error must be strictly positive")
    if convergence_error > convergence_run.error_ceiling + BINARY64_TOLERANCE:
        raise AssertionError(
            f"upwind-convergence-sine: measured error {convergence_error} exceeds the "
            f"proven ceiling {convergence_run.error_ceiling}"
        )

    # R7 live guard: the measured negative-velocity upwind error must not exceed the
    # PROVEN ceiling from upwind_global_error_bound_general,
    # ||e_n||_inf <= (1+|nu|)*|a|*(n*dt)*M*dx (no 1/2 factor), for a < 0. This is a
    # genuine nonzero-M check (M = 1 for sin), so both the measured error and the
    # ceiling are real positive numbers.
    neg_convergence_run = by_name["upwind-convergence-sine-negative"]
    if neg_convergence_run.error_ceiling is None:
        raise AssertionError("upwind-convergence-sine-negative: missing proven ceiling")
    if neg_convergence_run.reference is None:
        raise AssertionError("upwind-convergence-sine-negative: missing analytic reference")
    if neg_convergence_run.error_ceiling <= 0:
        raise AssertionError(
            "upwind-convergence-sine-negative: ceiling must be a nonzero-M positive bound"
        )
    if neg_convergence_run.nu >= 0:
        raise AssertionError("upwind-convergence-sine-negative: nu must be negative")
    neg_convergence_error = float(
        max_error(neg_convergence_run.final, neg_convergence_run.reference)
    )
    if neg_convergence_error <= 0:
        raise AssertionError(
            "upwind-convergence-sine-negative: measured error must be strictly positive"
        )
    if neg_convergence_error > neg_convergence_run.error_ceiling + BINARY64_TOLERANCE:
        raise AssertionError(
            f"upwind-convergence-sine-negative: measured error {neg_convergence_error} "
            f"exceeds the proven ceiling {neg_convergence_run.error_ceiling}"
        )


SUMMARY_FIELDS = [
    "scenario", "scheme", "arithmetic", "n", "steps", "nu", "mu", "initial_tv", "final_tv",
    "initial_min", "final_min", "initial_max", "final_max", "mass_error", "max_norm_error",
    "error_ceiling", "reference_kind",
]


def csv_bytes(fields: Sequence[str], rows: Iterable[dict[str, str]]) -> bytes:
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode("utf-8")


def svg_bytes(run: Run) -> bytes:
    width, height, pad = 720, 300, 32
    all_values = [float(x) for x in run.initial] + [float(x) for x in run.final]
    low, high = min(all_values), max(all_values)
    if high == low:
        high = low + 1.0

    def points(values: Sequence[Fraction | float]) -> str:
        coords = []
        for j, value in enumerate(values):
            x = pad + (width - 2 * pad) * j / max(1, len(values) - 1)
            y = height - pad - (height - 2 * pad) * (float(value) - low) / (high - low)
            coords.append(f"{x:.3f},{y:.3f}")
        return " ".join(coords)

    title = run.scenario.replace("&", "&amp;")
    svg = f'''<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">
<rect width="100%" height="100%" fill="white"/>
<text x="{pad}" y="20" font-family="sans-serif" font-size="14">{title}: initial (gray), final (blue)</text>
<line x1="{pad}" y1="{height-pad}" x2="{width-pad}" y2="{height-pad}" stroke="#999"/>
<polyline fill="none" stroke="#888" stroke-width="1.5" points="{points(run.initial)}"/>
<polyline fill="none" stroke="#1261a0" stroke-width="2" points="{points(run.final)}"/>
</svg>
'''
    return svg.encode("utf-8")


def float_bridge_cases() -> list[tuple[float, float, float]]:
    """(ν, x, y) triples with ν ∈ [0,1] exercising a 3-flop upwind step in binary64."""
    return [
        (0.5, 1.0, -1.0),
        (0.25, 0.3, 0.7),
        (0.9, 123.456, -78.9),
        (0.1, 1e8, -1e8),
        (2.0 / 3.0, 1.0, 2.0),
    ]


def validate_float_bridge() -> None:
    """Illustrative binary64 check of the R8 one-step forward rounding-error bound.

    Evidence that actual round-to-nearest binary64 respects the abstract `(1+δ)` bound proved in
    `CourantKernel/FloatBridge.lean` (`flUpdate_error_le_update`): the exactly-weighted 3-flop update
    `fl(fl(w0*x) + fl(w1*y))` differs from the exact-real `(1-ν)x + νy` by at most `γ₂·U`,
    `γ₂ = 2u/(1-2u)`, `u = 2⁻⁵³`, `U = max(|x|,|y|)`. This is NOT a proof of the Lean theorem, which
    is stated over an assumed model; it only witnesses that binary64 is a realistic instance.
    """
    u = Fraction(1, 2 ** 53)
    gamma2 = (2 * u) / (1 - 2 * u)
    for nu_f, x_f, y_f in float_bridge_cases():
        nu = Fraction(nu_f)
        x = Fraction(x_f)
        y = Fraction(y_f)
        w0 = 1 - nu
        w1 = nu
        p0 = float(w0 * x)          # fl(w0 * x)
        p1 = float(w1 * y)          # fl(w1 * y)
        q_hat = p0 + p1             # fl(p0 + p1): binary64 addition rounds the exact sum
        q_exact = w0 * x + w1 * y   # exact-real reference (1-ν)x + νy
        error = abs(Fraction(q_hat) - q_exact)
        ceiling = gamma2 * max(abs(x), abs(y))
        if error > ceiling:
            raise AssertionError(
                f"float-bridge case (nu={nu_f}, x={x_f}, y={y_f}): measured rounding error "
                f"{float(error):.3e} exceeds gamma_2 * U ceiling {float(ceiling):.3e}"
            )


def validate_float_bridge_multistep() -> None:
    """Illustrative binary64 check of the R9 multi-step forward rounding-error bound.

    Runs `n` real binary64 upwind steps (each cell `fl(fl(w0*u_j) + fl(w1*u_{j-1}))`,
    `w0 = 1-ν`, `w1 = ν`) from an exactly-representable `v₀`, alongside the exact-rational
    trajectory, and checks the measured sup-norm deviation against the proven ceiling
    `((1+γ₂)^n − 1)·‖v₀‖∞` (`γ₂ = 2u/(1-2u)`, `u = 2⁻⁵³`) from `flUpdate_iterate_error_le`.
    NOT a proof of the Lean theorem (which is over the assumed model); evidence that binary64
    is a realistic instance and that the accumulated error stays under the certified envelope.
    """
    u = Fraction(1, 2 ** 53)
    gamma2 = (2 * u) / (1 - 2 * u)
    nu = Fraction(1, 10)                          # ν = 1/10 (a=1/10, dt=dx=1): products DO round
    w0 = 1 - nu                                   # exact weights (flUpdate γ₂ path, not runtime-rounded)
    w1 = nu
    v0 = [1.0, 0.0, -1.0, 0.5, 0.25, -0.75]       # all exactly representable ⇒ e₀ = 0
    m = len(v0)
    b_inf = max(abs(Fraction(x)) for x in v0)
    comp = list(v0)                               # binary64 trajectory (per-op round-to-nearest)
    exact = [Fraction(x) for x in v0]             # exact-rational trajectory
    saw_rounding = False                           # guard: the check must not pass vacuously
    for n in range(1, 65):
        # one flUpdate step: fl(fl(w0*u_j) + fl(w1*u_{j-1})); float(Fraction) is round-to-nearest b64
        nxt = []
        for j in range(m):
            p0 = float(w0 * Fraction(comp[j]))
            p1 = float(w1 * Fraction(comp[(j - 1) % m]))
            nxt.append(float(Fraction(p0) + Fraction(p1)))
        comp = nxt
        exact = [w1 * exact[(j - 1) % m] + w0 * exact[j] for j in range(m)]
        error = max(abs(Fraction(comp[j]) - exact[j]) for j in range(m))
        if error > 0:
            saw_rounding = True
        ceiling = ((1 + gamma2) ** n - 1) * b_inf
        if error > ceiling:
            raise AssertionError(
                f"float-bridge multistep n={n}: measured error {float(error):.3e} exceeds "
                f"((1+gamma_2)^n - 1)*||v0|| ceiling {float(ceiling):.3e}"
            )
    if not saw_rounding:
        raise AssertionError(
            "float-bridge multistep exercised no rounding (all steps exact) — check is vacuous"
        )


def render_outputs() -> dict[Path, bytes]:
    runs = exact_runs() + float_runs()
    validate_runs(runs)
    validate_float_bridge()
    validate_float_bridge_multistep()
    outputs: dict[Path, bytes] = {}
    rows = [run.row() for run in runs]
    outputs[Path("results/summary.csv")] = csv_bytes(SUMMARY_FIELDS, rows)
    document = {
        "schema": "courant-kernel-reproduction-v1",
        "claim_boundary": (
            "Independent definition-level reproductions; not Lean proofs and not generated-C or "
            "IEEE-754 correspondence certificates."
        ),
        "scenarios": rows,
    }
    outputs[Path("results/summary.json")] = (
        json.dumps(document, indent=2, ensure_ascii=True) + "\n"
    ).encode("utf-8")

    trace_fields = ["scenario", "phase", "index", "value"]
    trace_rows = []
    for run in runs:
        for phase, values in (("initial", run.initial), ("final", run.final)):
            trace_rows.extend(
                {
                    "scenario": run.scenario,
                    "phase": phase,
                    "index": str(index),
                    "value": scalar_text(value),
                }
                for index, value in enumerate(values)
            )
    outputs[Path("results/traces.csv")] = csv_bytes(trace_fields, trace_rows)
    for name in ("periodic-sine-minmod", "flat-top", "minmod-cfl-violation"):
        run = next(candidate for candidate in runs if candidate.scenario == name)
        outputs[Path(f"figures/{name}.svg")] = svg_bytes(run)
    return outputs


def write_or_check(check: bool) -> None:
    outputs = render_outputs()
    mismatches = []
    for relative, content in outputs.items():
        target = ROOT / relative
        if check:
            if not target.exists() or target.read_bytes() != content:
                mismatches.append(str(relative))
        else:
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(content)
    if mismatches:
        raise SystemExit("reproduction outputs differ: " + ", ".join(mismatches))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="compare with committed outputs")
    args = parser.parse_args()
    write_or_check(args.check)


if __name__ == "__main__":
    main()
