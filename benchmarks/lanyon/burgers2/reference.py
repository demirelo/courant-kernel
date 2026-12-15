"""Modal projection and independent pre-shock characteristic reference."""

from functools import lru_cache

import numpy as np
from numpy.polynomial.legendre import leggauss, legvander

NAMES = ("single_mode", "signed_mixed", "stationary_transverse")
FINAL_TIME = 0.1
WAVE_NUMBER = 2 * np.pi
SPEEDS = {
    "single_mode": (0.15, 0.55, 0.6 * WAVE_NUMBER),
    "signed_mixed": (-0.35, 0.35, 0.35 * WAVE_NUMBER),
    "stationary_transverse": (-0.2, 0.2, 0.0),
}


def initial(name, x, y):
    if name == "single_mode":
        return 0.35 + 0.2 * np.sin(WAVE_NUMBER * (x + 2 * y))
    if name == "signed_mixed":
        return 0.2 * np.sin(WAVE_NUMBER * x) + 0.15 * np.cos(WAVE_NUMBER * y)
    if name == "stationary_transverse":
        return 0.2 * np.sin(WAVE_NUMBER * (x - y))
    raise ValueError(f"unknown initial field {name}")


@lru_cache
def quadrature(degree, order):
    nodes, weights = leggauss(order)
    return nodes, weights, legvander(nodes, degree)


def sample_grid(nx, ny, degree, order):
    nodes, weights, basis = quadrature(degree, order)
    x = (np.arange(nx)[None, :, None, None] + (1 + nodes[None, None, None, :]) / 2) / nx
    y = (np.arange(ny)[:, None, None, None] + (1 + nodes[None, None, :, None]) / 2) / ny
    return x, y, weights, basis


def reference_values(name, x, y, time):
    """Invert u = u0(x-tu,y-tu) at each sample point by bisection."""
    lower, upper, derivative_bound = SPEEDS[name]
    contraction = time * derivative_bound
    if time < 0 or contraction >= 1:
        raise ValueError(f"reference requires a contraction, got {contraction}")
    shape = np.broadcast_shapes(x.shape, y.shape)
    lo = np.full(shape, lower - 2e-16)
    hi = np.full(shape, upper + 2e-16)
    for _ in range(53):
        mid = (lo + hi) / 2
        below = mid < initial(name, x - time * mid, y - time * mid)
        lo, hi = np.where(below, mid, lo), np.where(below, hi, mid)
    value = (lo + hi) / 2
    residual = float(np.max(np.abs(value - initial(name, x - time * value, y - time * value))))
    if residual > 2e-15:
        raise AssertionError(f"characteristic residual {residual:.3e}")
    return value, residual, contraction


def project(samples, weights, basis):
    inverse_norm = np.arange(basis.shape[1]) + 0.5
    test = weights[:, None] * basis * inverse_norm[None, :]
    modes = np.einsum("yxab,aj,bi->yxji", samples, test, test, optimize=True)
    return np.ascontiguousarray(modes.reshape(*modes.shape[:2], -1))


def modal_projection(name, nx, ny, degree, order=8):
    """Return float64 C-contiguous initial states with shape (ny,nx,(p+1)^2)."""
    x, y, weights, basis = sample_grid(nx, ny, degree, order)
    return project(initial(name, x, y), weights, basis)


def field_errors(field, values, weights, basis, reference_modes):
    width = basis.shape[1]
    modes = field.reshape(*field.shape[:2], width, width)
    physical = np.einsum("yxji,aj,bi->yxab", modes, basis, basis, optimize=True)
    error_sq = (physical - values) ** 2
    l2 = np.sqrt(np.einsum("yxab,a,b->", error_sq, weights, weights) / (4 * np.prod(field.shape[:2])))
    means = np.abs(field[:, :, 0] - reference_modes[:, :, 0])
    return {"field_l2": float(l2), "mean_l1": float(np.mean(means)), "mean_l2": float(np.sqrt(np.mean(means**2)))}


def modal_l2(delta, degree):
    width = degree + 1
    norm = 1 / (2 * np.arange(width) + 1)
    square = delta.reshape(*delta.shape[:2], width, width) ** 2
    return float(np.sqrt(np.einsum("yxji,j,i->", square, norm, norm) / np.prod(delta.shape[:2])))
