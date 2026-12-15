"""Analytic viscous Burgers cell averages and fixed periodic translations."""

from fractions import Fraction

from flint import arb, ctx
import numpy as np


GRIDS = (32, 64, 128, 256)
TIMING_GRIDS = (128, 256)
VARIANTS = (*range(24), 25)
WARMUP = 25
BACKGROUNDS = {"zero": 0., "positive": 0.5, "negative": -0.5}
TIMING_NAMES = ("positive", "negative")
TIMING_PROVIDERS = ("iso_raw", "full_raw")
VISCOSITY = 1 / 64
TIME = 1 / 4
PRECISION_BITS = (192, 256)


def endpoint_enclosures(n, background, time):
    """Evaluate the log difference at each pair of cell endpoints."""
    with ctx.workprec(PRECISION_BITS[0]):
        a, t, nu = arb(background), arb(time), arb(VISCOSITY)
        turn = 2 * arb.pi()
        amplitude = (-turn**2 * nu * t).exp() / 2
        logs = [(1 + amplitude * (turn * (arb(i) / n - a * t)).cos()).log() for i in range(n + 1)]
        return [a - 2 * nu * n * (logs[i + 1] - logs[i]) for i in range(n)]


def midpoint_enclosures(n, background, time):
    """Evaluate the same integral through an inverse hyperbolic tangent."""
    with ctx.workprec(PRECISION_BITS[1]):
        a, t, nu = arb(background), arb(time), arb(VISCOSITY)
        theta = arb.pi() / n
        amplitude = (-(2 * arb.pi())**2 * t * nu).exp() / 2
        delta_sin, delta_cos = theta.sin(), theta.cos()
        result = []
        for i in range(n):
            center = theta * (2 * i + 1) - 2 * arb.pi() * a * t
            relative = -amplitude * center.sin() * delta_sin / (1 + amplitude * center.cos() * delta_cos)
            result.append(a - 4 * nu * n * relative.atanh())
        return result


def analytic(n, background, time):
    left, right = endpoint_enclosures(n, background, time), midpoint_enclosures(n, background, time)
    values = []
    with ctx.workprec(PRECISION_BITS[1]):
        for a, b in zip(left, right, strict=True):
            if not a.overlaps(b):
                raise ValueError("Independent Cole–Hopf cell means do not overlap")
            rounding = (float(a.lower()), float(a.upper()), float(b.lower()), float(b.upper()))
            if any(x != rounding[0] for x in rounding[1:]):
                raise ValueError("Analytic enclosures do not identify one binary64 value")
            values.append(0.0 if rounding[0] == 0.0 else rounding[0])
        width = max(float(x.rad()) for x in (*left, *right))
    return np.array(values, dtype=np.float64), {"precision_bits": list(PRECISION_BITS), "checked_cells": n,
                                                "rounded_equal": True, "max_enclosure_radius": width}


def timing_shift(variant):
    if type(variant) is not int or variant not in VARIANTS:
        raise ValueError("Timing requires variant 0–23 or warm-up 25")
    return variant


def timing_initial(name, n, variant=0):
    if name not in TIMING_NAMES or n not in TIMING_GRIDS:
        raise ValueError("Timing requires a signed background at 128 or 256 cells")
    return np.ascontiguousarray(np.roll(analytic(n, BACKGROUNDS[name], 0.0)[0], timing_shift(variant)))


def undo_translation(field, variant):
    return np.ascontiguousarray(np.roll(field, -timing_shift(variant)))


def signed_rational(n):
    states = {2: (-3, 5), 3: (-4, 1, 5), 5: (-6, -2, 1, 5, 3)}
    return [Fraction(x, 8) for x in states[n]]
