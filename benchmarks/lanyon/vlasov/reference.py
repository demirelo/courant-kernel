"""Cell-average reference calculations for fixed electrostatic transport."""

from itertools import product

import numpy as np
from numpy.polynomial.legendre import leggauss


def shift_box(nx, nv):
    xlo = np.array([-0.21, 0.18, -0.37])[:nx]
    xwidth = np.array([1.07, 1.24, 1.41])[:nx]
    vcenter = np.array([0.57, -0.74, 0.86])[:nv]
    vwidth = np.array([1.34, 1.58, 1.92])[:nv]
    low = np.concatenate((xlo, vcenter - 0.5 * vwidth))
    high = np.concatenate((xlo + xwidth, vcenter + 0.5 * vwidth))
    return low, high


def centers(lo, hi, n):
    return lo + (np.arange(n) + 0.5) * ((hi - lo) / n)


def shift(nx, nv, n, acceleration, time, order=16):
    low, high = shift_box(nx, nv)
    widths = high - low
    nodes, weights = leggauss(order)
    values = np.ones((n,) * (nx + nv))
    for j in range(nv):
        vaxis = nx + j
        edges = np.linspace(low[vaxis], high[vaxis], n + 1)
        vcenter = 0.5 * (low[vaxis] + high[vaxis])
        radius = 0.30 * widths[vaxis]
        offset = acceleration[j] * time
        sa = np.clip(vcenter + offset - radius, edges[:-1], edges[1:])
        sb = np.clip(vcenter + offset + radius, edges[:-1], edges[1:])
        v = 0.5 * (sa + sb)[:, None] + 0.5 * (sb - sa)[:, None] * nodes
        smooth_v = np.maximum(1 - ((v - offset - vcenter) / radius)**2, 0)**3
        basis_v = smooth_v * weights * (0.5 * (sb - sa) / (widths[vaxis] / n))[:, None]
        factor_shape = [1] * (nx + nv)
        factor_shape[vaxis] = n
        if j < nx:
            # The spatial cell integral of a cosine has the exact sinc factor.
            x = centers(low[j], high[j], n)
            peak = low[j] + widths[j] * (0.31 + 0.19 * j)
            foot = x[:, None, None] - time * v + 0.5 * acceleration[j] * time**2
            phase = 2 * np.pi * (foot - peak) / widths[j]
            smooth_x = 1 + 0.72 * np.sinc(1.0 / n) * np.cos(phase)
            factor = np.sum(smooth_x * basis_v, axis=2)
            factor_shape[j] = n
        else:
            factor = np.sum(basis_v, axis=1)
        values *= factor.reshape(factor_shape)
    return values


def bump(x, v):
    r2 = ((x + 1.0) / 0.36)**2 + ((v - 0.25) / 0.46)**2
    return np.maximum(1.0 - r2, 0)**3


def well_force(x):
    return x - x**3


def hamiltonian(x, v):
    return 0.5 * v**2 + 0.25 * (x**2 - 1)**2


def follow_backward(x, v, time, steps):
    dt = -time / steps
    for _ in range(steps):
        k0x, k0v = v, well_force(x)
        k1x, k1v = v + 0.5 * dt * k0v, well_force(x + 0.5 * dt * k0x)
        k2x, k2v = v + 0.5 * dt * k1v, well_force(x + 0.5 * dt * k1x)
        k3x, k3v = v + dt * k2v, well_force(x + dt * k2x)
        x = x + dt / 6 * (k0x + 2 * k1x + 2 * k2x + k3x)
        v = v + dt / 6 * (k0v + 2 * k1v + 2 * k2v + k3v)
    return x, v


def well(n, time, spatial_order, time_steps):
    nodes, weights = leggauss(spatial_order)
    xx = centers(-2, 2, n)
    midpoint_x, midpoint_v = np.meshgrid(xx, xx, indexing="ij")
    h = 4 / n
    answer = np.zeros((n, n))
    for i, j in product(range(spatial_order), repeat=2):
        x = midpoint_x + 0.5 * h * nodes[i]
        v = midpoint_v + 0.5 * h * nodes[j]
        if time == 0:
            values = bump(x, v)
        else:
            # The whole bump has H < 0.44 and the open boundary has H >= 2.
            # Only these nodes can map back to the support of the bump.
            live = hamiltonian(x, v) < 0.5
            values = np.zeros_like(x)
            values[live] = bump(*follow_backward(x[live], v[live], time, time_steps))
        answer += 0.25 * weights[i] * weights[j] * values
    return answer


def cell_average_energy(n):
    x = centers(-2, 2, n)
    h = 4 / n
    second = x**2 + h**2 / 12
    fourth = x**4 + 0.5 * x**2 * h**2 + h**4 / 80
    return 0.25 * (fourth - 2 * second + 1)[:, None] + 0.5 * second[None, :]
