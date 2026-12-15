"""Conservative flux differences, exact rational witnesses and characteristic averages."""

from fractions import Fraction

import numpy as np


AXES = (2, 1, 0)


def traces(q, axis):
    backward = q - np.roll(q, 1, axis=axis)
    forward = np.roll(q, -1, axis=axis) - q
    same_sign = (backward > 0) == (forward > 0)
    offset = np.where(same_sign, np.copysign(np.minimum(abs(backward), abs(forward)) * 0.5, backward), 0.0)
    return q - offset, q + offset


def euler(q, scale):
    flux_change = np.zeros_like(q)
    for axis in AXES:
        left, right = traces(q, axis)
        neighbor = np.roll(left, -1, axis=axis)
        face = (right * right + neighbor * neighbor) * 0.25 - np.maximum(abs(right), abs(neighbor)) * (neighbor - right) * 0.5
        flux_change += face - np.roll(face, 1, axis=axis)
    return q - scale * flux_change


def rational_euler(q, scale, mutation=None):
    """Enumerate periodic lines and face fluxes with exact Fraction arithmetic."""
    n = len(q)
    total = np.full(q.shape, Fraction(0), dtype=object)
    nonzero_slopes, active_seams = [], []
    for axis in AXES:
        fields = np.moveaxis(q, axis, -1)
        changes = np.moveaxis(total, axis, -1)
        slopes_used = seams_used = 0
        for a in range(n):
            for b in range(n):
                line = fields[a, b]
                lows, highs = [], []
                for i, center in enumerate(line):
                    back = center - line[i - 1]
                    forward = line[(i + 1) % n] - center
                    slope = (min(back, forward) if back > 0 and forward > 0 else
                             max(back, forward) if back < 0 and forward < 0 else Fraction(0))
                    slopes_used += slope != 0
                    lows.append(center - slope / 2)
                    highs.append(center + slope / 2)
                faces = []
                for i, left in enumerate(highs):
                    right = lows[(i + 1) % n]
                    if i == n - 1:
                        seams_used += left != right
                        if axis == 0 and mutation == "neighbor":
                            right = left
                    faces.append((left**2 + right**2) / 4 - max(abs(left), abs(right)) * (right - left) / 2)
                for i, face in enumerate(faces):
                    delta = face - faces[i - 1]
                    if axis == 1 and mutation == "sign":
                        delta = -delta
                    if mutation == "volume":
                        delta -= (highs[i]**2 - lows[i]**2) / 2
                    changes[a, b, i] += delta
        nonzero_slopes.append(slopes_used)
        active_seams.append(seams_used)
    return q - scale * total, nonzero_slopes, active_seams


def rational_step(q, scale, mutation=None):
    a, slopes_a, seams_a = rational_euler(q, scale, mutation)
    b, slopes_b, seams_b = rational_euler(a, scale, mutation)
    return (a, b, (q + b) / 2), (slopes_a, slopes_b), (seams_a, seams_b)


def characteristic_average(n, time, order):
    """Integrate the smooth traveling wave by independent tensor quadrature."""
    if not 0 <= time < 1 / (6 * np.pi) or type(order) is not int or order < 1:
        raise ValueError("Use positive quadrature order and a time before characteristic crossing")
    nodes, weights = np.polynomial.legendre.leggauss(order)
    xyz = (nodes[:, None, None] + nodes[None, :, None] + nodes[None, None, :]) / (2 * n)
    tensor = (weights[:, None, None] * weights[None, :, None] * weights[None, None, :]) / 8
    # Translation by an integer period leaves the solution at a quadrature point unchanged.
    phase = (np.arange(n)[:, None, None, None] + 1.5) / n + xyz[None, ...]
    span = 3 * time
    low, high = phase - span, phase + span
    for _ in range(55):
        middle = (low + high) / 2
        below = middle + span * np.sin(2 * np.pi * middle) < phase
        low, high = np.where(below, middle, low), np.where(below, high, middle)
    profile = np.sum(np.sin(np.pi * (low + high)) * tensor, axis=(1, 2, 3))
    i = np.arange(n)
    return np.ascontiguousarray(profile[(i[:, None, None] + i[None, :, None] + i[None, None, :]) % n])
