"""Analytic cell averages and fixed translations for the advection cube."""

from fractions import Fraction
from random import Random

import numpy as np


GRIDS = (16, 32, 64)
TIMING_GRIDS = (32, 64)
VARIANTS = (*range(24), 25)
WARMUP = 25
TIME = 1 / 8
STORAGE_AXES = (2, 1, 0)
VELOCITIES = {
    "forward": (1.0, -0.5, 0.25), "reverse": (-1.0, 0.5, -0.25), "partial": (1.0, 0.0, -0.5),
    "positive_x": (1.0, 0.0, 0.0), "negative_x": (-1.0, 0.0, 0.0),
    "positive_y": (0.0, 1.0, 0.0), "negative_y": (0.0, -1.0, 0.0),
    "positive_z": (0.0, 0.0, 1.0), "negative_z": (0.0, 0.0, -1.0),
    "zero": (0.0, 0.0, 0.0),
}
TIMING_PROVIDERS = {"forward": "raw", "reverse": "raw", "partial": "guarded"}


def mixed_initial(n, displacement=(0.0, 0.0, 0.0)):
    """Exact cell averages of the positive smooth mixture at an XYZ displacement."""
    s = (np.arange(n, dtype=np.float64) + 0.5) / n
    x, y, z = (s - d for d in displacement)
    sx = np.sinc(1 / n) * np.sin(2 * np.pi * x)[None, None, :]
    cy = np.sinc(1 / n) * np.cos(2 * np.pi * y)[None, :, None]
    sz = np.sinc(2 / n) * np.sin(4 * np.pi * z)[:, None, None]
    return np.ascontiguousarray(0.5 + (sx + cy + sz) / 8)


def patch_initial(n, displacement=(0.0, 0.0, 0.0)):
    """Integrate the translated periodic unit box over each cell, including partial overlaps."""
    left = np.arange(n, dtype=np.float64) / n
    right = (np.arange(n, dtype=np.float64) + 1) / n

    def overlaps(shift):
        shift %= 1.0
        result = np.zeros(n)
        for period in (-1, 0, 1):
            lo = 0.25 + shift + period
            hi = 0.5 + shift + period
            result += np.maximum(0, np.minimum(right, hi) - np.maximum(left, lo))
        return n * result

    x, y, z = map(overlaps, displacement)
    return np.ascontiguousarray(z[:, None, None] * y[None, :, None] * x[None, None, :])


FIELDS = {"mixed": mixed_initial, "patch": patch_initial}


def analytic_final(name, n, velocity, time=TIME):
    return FIELDS[name](n, tuple(a * time for a in velocity))


def timing_shift(variant):
    if type(variant) is not int or variant not in VARIANTS:
        raise ValueError("Timing needs pair 0–23 or warm-up 25")
    return variant, 3 * variant, 5 * variant


def timing_initial(name, n, variant=0):
    if n not in TIMING_GRIDS or name not in FIELDS:
        raise ValueError("Timing uses the mixed or patch field on 32³ and 64³")
    return np.ascontiguousarray(np.roll(FIELDS[name](n), timing_shift(variant), axis=STORAGE_AXES))


def undo_translation(field, variant):
    return np.ascontiguousarray(np.roll(field, tuple(-j for j in timing_shift(variant)), axis=STORAGE_AXES))


def rational_initial(n):
    rng = Random(4911 + n)
    return np.array([Fraction(rng.randrange(-7, 8), 8) for _ in range(n**3)], dtype=object).reshape(n, n, n)
