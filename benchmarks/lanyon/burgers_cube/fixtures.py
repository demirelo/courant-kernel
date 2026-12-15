"""Analytic cell averages and the fixed periodic timing translations."""

from fractions import Fraction
from random import Random

import numpy as np


GRIDS = (16, 32, 64)
TIMING_GRIDS = (32, 64)
VARIANTS = (*range(24), 25)
WARMUP = 25
# The native buffer stores z, y, x with x contiguous.
STORAGE_AXES = (2, 1, 0)


def centers(n):
    return (np.arange(n, dtype=np.float64) + 0.5) / n


def harmonic(n, kx, ky, kz):
    x = centers(n)
    phase = kx * x[None, None, :] + ky * x[None, :, None] + kz * x[:, None, None]
    amplitude = float(np.prod(np.sinc(np.array([kx, ky, kz]) / n)))
    return np.ascontiguousarray(amplitude * np.sin(2 * np.pi * phase))


def mixed_initial(n, *, signed=False):
    x = centers(n)
    sx = np.sinc(1 / n) * np.sin(2 * np.pi * x)[None, None, :]
    if signed:
        cy = np.sinc(2 / n) * np.cos(4 * np.pi * x)[None, :, None]
        sz = np.sinc(3 / n) * np.sin(6 * np.pi * x)[:, None, None]
        return np.ascontiguousarray((2 * sx - 3 * cy + sz) / 8)
    cy = np.sinc(1 / n) * np.cos(2 * np.pi * x)[None, :, None]
    sz = np.sinc(2 / n) * np.sin(4 * np.pi * x)[:, None, None]
    return np.ascontiguousarray(0.5 + (sx + cy + sz) / 8)


def patch_initial(n):
    left = np.arange(n, dtype=np.float64) / n
    right = (np.arange(n, dtype=np.float64) + 1) / n
    overlap = n * np.maximum(0, np.minimum(right, 0.5) - np.maximum(left, 0.25))
    return np.ascontiguousarray(overlap[:, None, None] * overlap[None, :, None] * overlap[None, None, :])


def timing_shift(variant):
    if type(variant) is not int or variant not in VARIANTS:
        raise ValueError("Timing needs pair 0–23 or warm-up 25")
    return variant, 3 * variant, 5 * variant


def timing_initial(name, n, variant=0):
    if n not in TIMING_GRIDS:
        raise ValueError("Timing is defined on 32³ and 64³")
    if name == "mixed":
        field = mixed_initial(n)
    elif name == "patch":
        field = patch_initial(n)
    else:
        raise ValueError(f"Unknown timing fixture {name!r}")
    return np.ascontiguousarray(np.roll(field, timing_shift(variant), axis=STORAGE_AXES))


def undo_translation(field, variant):
    return np.ascontiguousarray(np.roll(field, tuple(-x for x in timing_shift(variant)), axis=STORAGE_AXES))


def rational_initial(n):
    rng = Random(4911 + n)
    return np.array([Fraction(rng.randrange(-7, 8), 8) for _ in range(n**3)], dtype=object).reshape(n, n, n)
