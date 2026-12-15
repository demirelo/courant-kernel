"""Independent conservative face fluxes and exact rational witnesses."""

from fractions import Fraction

import numpy as np


def face_pairs(q):
    behind, ahead = q - np.roll(q, 1), np.roll(q, -1) - q
    half = 0.5 * np.where((behind > 0) == (ahead > 0),
                          np.copysign(np.minimum(abs(behind), abs(ahead)), behind), 0.0)
    return q + half, np.roll(q - half, -1)


def euler(q, dt, viscosity):
    n = len(q)
    left, right = face_pairs(q)
    speed = np.maximum(abs(left), abs(right))
    # Center gradients use adjacent cell averages and spacing 1/N.
    face = 0.25 * (left * left + right * right) - 0.5 * speed * (right - left) - viscosity * n * (np.roll(q, -1) - q)
    return q - (dt * n) * (face - np.roll(face, 1))


def trajectory(initial, steps, dt, viscosity):
    phases = np.empty((steps, 3, len(initial)), dtype=np.float64)
    q = initial
    for first, second, blend in phases:
        first[:] = euler(q, dt, viscosity)
        second[:] = euler(first, dt, viscosity)
        blend[:] = 0.5 * q + 0.5 * second
        q = blend
    return phases


def zero_pair_count(q):
    left, right = face_pairs(q)
    return int(np.count_nonzero((left == 0.0) & (right == 0.0)))


def rational_euler(q, dt, viscosity, mutation=None):
    n = len(q)
    low, high = [], []
    slopes = 0
    for i, value in enumerate(q):
        a, b = value - q[i - 1], q[(i + 1) % n] - value
        limited = min(a, b) if a > 0 and b > 0 else max(a, b) if a < 0 and b < 0 else Fraction(0)
        if mutation == "slope":
            limited = Fraction(0)
        slopes += limited != 0
        low.append(value - limited / 2)
        high.append(value + limited / 2)
    flux = []
    zero_pairs = 0
    for i, left in enumerate(high):
        j = (i + 1) % n
        if mutation == "seam" and j == 0:
            j = min(1, n - 1)
        right = low[j]
        speed = max(abs(left), abs(right))
        zero_pairs += speed == 0
        difference = q[j] - q[i]
        coefficient = (-viscosity if mutation == "viscosity_sign" else
                       2 * viscosity if mutation == "viscosity_factor" else viscosity)
        gradient = difference if mutation == "dx_power" else n * difference
        flux.append((left**2 + right**2) / 4 - speed * (right - left) / 2 - coefficient * gradient)
    return [u - dt * n * (flux[i] - flux[i - 1]) for i, u in enumerate(q)], slopes, zero_pairs


def rational_step(q, dt, viscosity, mutation=None):
    a, slopes_a, zeros_a = rational_euler(q, dt, viscosity, mutation)
    b, slopes_b, zeros_b = rational_euler(a, dt, viscosity, mutation)
    blend = [(initial + second) / 2 for initial, second in zip(q, b, strict=True)]
    return (a, b, blend), (slopes_a, slopes_b), (zeros_a, zeros_b)


def periodic_tv(q):
    return sum(abs(u - q[i - 1]) for i, u in enumerate(q))
