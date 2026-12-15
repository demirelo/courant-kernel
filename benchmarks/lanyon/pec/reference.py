"""Independent continuum cell-average solutions for the square cavity."""

from functools import lru_cache
import math

import numpy as np


def gaussian(n):
    edges = np.linspace(-1.0, 1.0, n + 1)
    integral = np.array([math.erf(5.0 * x) for x in edges]) * (math.sqrt(math.pi) / 10.0)
    average = np.diff(integral) * (n / 2.0)
    field = np.zeros((n, n, 8))
    field[:, :, 2] = np.outer(average, average)
    return field


@lru_cache(maxsize=None)
def modal_coefficients(cutoff, even_wall):
    nodes, weights = np.polynomial.legendre.leggauss(320)
    indices = (np.arange(0, cutoff + 1, 2) if even_wall else np.arange(1, cutoff + 1, 2))
    phase = np.outer(nodes + 1.0, indices * (math.pi / 2.0))
    mode = np.cos if even_wall else np.sin
    coefficients = (weights * np.exp(-25.0 * nodes * nodes)) @ mode(phase)
    if even_wall:
        coefficients[0] *= 0.5
    return indices, coefficients


def averaged_modes(n, indices):
    centers = (2.0 / n) * (np.arange(n) + 0.5)
    angle = np.outer(centers, indices * (math.pi / 2.0))
    cell_average = np.sinc(indices / (2.0 * n))
    return np.sin(angle) * cell_average, np.cos(angle) * cell_average


def gaussian_modal(n, time, cutoff, even_wall=False):
    indices, coefficients = modal_coefficients(cutoff, even_wall)
    s, c = averaged_modes(n, indices)
    k = indices * (math.pi / 2.0)
    kx, ky = k[None, :], k[:, None]
    omega = np.hypot(kx, ky)
    amplitude = np.outer(coefficients, coefficients)
    travel = amplitude * (time * np.sinc(omega * time / math.pi))
    pulse = amplitude * np.cos(omega * time)
    field = np.zeros((n, n, 8))
    if even_wall:
        # Neumann comparison for Ez. Its wall rule differs from PEC.
        field[:, :, 2] = c @ pulse @ c.T
        field[:, :, 3] = s @ (ky * travel) @ c.T
        field[:, :, 4] = c @ (-kx * travel) @ s.T
    else:
        field[:, :, 2] = s @ pulse @ s.T
        field[:, :, 3] = c @ (-ky * travel) @ s.T
        field[:, :, 4] = s @ (kx * travel) @ c.T
    return field


def mixed_modes(n, time):
    field = np.zeros((n, n, 8))
    for kind, mx, my, scale, phase in (
        ("tm", 1, 2, 0.60, 0.0), ("te", 2, 1, 0.50, 0.0),
        ("electric", 2, 2, 0.35, 0.40), ("magnetic", 1, 3, 0.45, -0.30),
    ):
        s, c = averaged_modes(n, np.array([mx, my]))
        x_sin, y_sin = s[:, 0], s[:, 1]
        x_cos, y_cos = c[:, 0], c[:, 1]
        omega = math.hypot(mx, my)
        angle = (math.pi / 2.0) * omega * time + phase
        transverse = scale * math.cos(angle)
        x_wave = scale * mx * math.sin(angle) / omega
        y_wave = scale * my * math.sin(angle) / omega
        if kind == "tm":
            field[:, :, 2] += transverse * np.outer(y_sin, x_sin)
            field[:, :, 3] -= y_wave * np.outer(y_cos, x_sin)
            field[:, :, 4] += x_wave * np.outer(y_sin, x_cos)
        elif kind == "te":
            field[:, :, 5] += transverse * np.outer(y_cos, x_cos)
            field[:, :, 0] -= y_wave * np.outer(y_sin, x_cos)
            field[:, :, 1] += x_wave * np.outer(y_cos, x_sin)
        elif kind == "electric":
            field[:, :, 6] += transverse * np.outer(y_sin, x_sin)
            field[:, :, 0] -= x_wave * np.outer(y_sin, x_cos)
            field[:, :, 1] -= y_wave * np.outer(y_cos, x_sin)
        else:
            field[:, :, 7] += transverse * np.outer(y_cos, x_cos)
            field[:, :, 3] += x_wave * np.outer(y_cos, x_sin)
            field[:, :, 4] += y_wave * np.outer(y_sin, x_cos)
    return field
