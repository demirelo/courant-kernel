"""Exact cell averages and analytic references on the periodic unit square."""

import math

import numpy as np
from numpy.polynomial.legendre import leggauss


GRIDS = (32, 64, 128)
T_CFL = "0.3"


def centers(n):
    return (np.arange(n, dtype=np.float64) + 0.5) / n


def harmonic(n, kx, ky, phase=0.0):
    x = centers(n)[None, :]
    y = centers(n)[:, None]
    return np.sin(math.tau * (kx * x + ky * y) + phase) * np.sinc(kx / n) * np.sinc(ky / n)


def mixed_initial(n, variant=0, *, signed=False):
    if not isinstance(variant, int) or not 0 <= variant < 65536:
        raise ValueError("Variant must be an integer in [0, 65536)")
    p = math.tau * variant / 65536
    amplitudes = (7 / 16, 9 / 32, 3 / 16) if signed else (1 / 8, 3 / 32, 3 / 32)
    a, b, c = amplitudes
    return ((0.0 if signed else 0.5) + a * harmonic(n, 1, 2, p)
            + b * harmonic(n, 2, -1, math.pi / 2 + 0.21 - 19 * p)
            + c * harmonic(n, 0, 1, -0.37 + 23 * p))


def patch_initial(n, variant=0):
    if not isinstance(variant, int) or not 0 <= variant < 65536:
        raise ValueError("Variant must be an integer in [0, 65536)")
    edges = np.arange(n + 1, dtype=np.float64) / n
    width = 0.25
    x_left = 0.1875 + ((103 * variant) % 65536) / 262144
    y_left = 0.3125 + ((157 * variant) % 65536) / 262144

    def overlap(left):
        return n * np.maximum(0, np.minimum(edges[1:], left + width) - np.maximum(edges[:-1], left))

    return 0.75 * overlap(y_left)[:, None] * overlap(x_left)[None, :]


def timing_initial(name, n, variant=0):
    if name == "mixed":
        return mixed_initial(n, variant)
    if name == "patch":
        return patch_initial(n, variant)
    raise ValueError(f"Unknown timing fixture {name!r}")


def monotone_open_initial(n, periodic, gradient_sign):
    x, y = centers(n)[None, :] - 0.5, centers(n)[:, None] - 0.5
    open_profile = (0 if periodic[0] else 0.29 * x) + (0 if periodic[1] else 0.17 * y)
    # A transverse periodic term has equal traces at opposite physical edges.
    transverse = (harmonic(n, 1, 0, 0.19) if periodic[0]
                  else harmonic(n, 0, 1, -0.31) if periodic[1] else 0.0)
    return 0.52 + gradient_sign * open_profile + 0.0625 * transverse


def smooth_diagonal(n, time, order):
    """Integrate the smooth characteristic solution independently in x and y."""
    if not 0 <= 2 * math.tau * time < 1:
        raise ValueError("Characteristic map must be strictly monotone")
    nodes, weights = leggauss(order)
    z = ((np.arange(n)[:, None, None] + 1.0) / n
         + (nodes[None, :, None] + nodes[None, None, :]) / (2 * n))
    lo, hi = z - 2 * time, z + 2 * time
    for _ in range(53):
        mid = (lo + hi) * 0.5
        above = mid + 2 * time * np.sin(math.tau * mid) >= z
        hi = np.where(above, mid, hi)
        lo = np.where(above, lo, mid)
    profile = np.sum(np.sin(math.tau * (lo + hi) * 0.5)
                     * weights[None, :, None] * weights[None, None, :], axis=(1, 2)) * 0.25
    i = np.arange(n)
    return profile[(i[:, None] + i[None, :]) % n]
