"""Exact 1D ideal-gas Riemann states and cell averages for the published cases."""

import math

import numpy as np


GAMMA = 1.4


def conserved(density, u, v, pressure):
    return np.stack(np.broadcast_arrays(density, density * u, density * v,
                                        pressure / (GAMMA - 1) + 0.5 * density * (u ** 2 + v ** 2)), axis=-1)


def pressure(field):
    density, mx, my, total_energy = np.moveaxis(field, -1, 0)
    return (GAMMA - 1) * (total_energy - 0.5 * (mx ** 2 + my ** 2) / density)


def pressure_function(p, state):
    density, _, p0 = state
    c = math.sqrt(GAMMA * p0 / density)
    if p > p0:
        a = 2.0 / ((GAMMA + 1) * density)
        b = (GAMMA - 1) / (GAMMA + 1) * p0
        return (p - p0) * math.sqrt(a / (p + b))
    return 2 * c / (GAMMA - 1) * ((p / p0) ** ((GAMMA - 1) / (2 * GAMMA)) - 1)


def star(left, right):
    def root(p):
        return pressure_function(p, left) + pressure_function(p, right) + right[1] - left[1]

    lo, hi = 0.0, max(left[2], right[2])
    if not root(lo) < 0.0:
        raise ValueError("The reference case requires a strictly positive star pressure")
    while root(hi) < 0.0:
        hi *= 2.0
    for _ in range(80):
        p = 0.5 * (lo + hi)
        if root(p) < 0.0:
            lo = p
        else:
            hi = p
    pressure = 0.5 * (lo + hi)
    velocity = 0.5 * (left[1] + right[1] + pressure_function(pressure, right) - pressure_function(pressure, left))
    return pressure, velocity


def side(state, star_pressure, star_velocity, sign):
    density, velocity, pressure = state
    c = math.sqrt(GAMMA * pressure / density)
    ratio = star_pressure / pressure
    if star_pressure > pressure:
        beta = (GAMMA - 1) / (GAMMA + 1)
        speed = velocity + sign * c * math.sqrt((GAMMA + 1) / (2 * GAMMA) * ratio +
                                                (GAMMA - 1) / (2 * GAMMA))
        star_density = density * (ratio + beta) / (beta * ratio + 1)
        return speed, speed, (star_density, star_velocity, star_pressure)
    star_density = density * ratio ** (1 / GAMMA)
    star_c = math.sqrt(GAMMA * star_pressure / star_density)
    return velocity + sign * c, star_velocity + sign * star_c, (star_density, star_velocity, star_pressure)


def piecewise(left, right):
    pstar, ustar = star(left, right)
    head_left, tail_left, state_left = side(left, pstar, ustar, -1)
    head_right, tail_right, state_right = side(right, pstar, ustar, 1)
    fronts = (head_left, tail_left, ustar, tail_right, head_right)

    def evaluate(xi):
        branch = -1 if xi < ustar else 1
        state, star_state, head, tail = ((left, state_left, head_left, tail_left) if branch == -1
                                          else (right, state_right, head_right, tail_right))
        if branch * (xi - head) >= 0:
            return state
        if branch * (xi - tail) <= 0:
            return star_state
        density, velocity, pressure = state
        c = math.sqrt(GAMMA * pressure / density)
        local_u = 2 / (GAMMA + 1) * (branch * -c + 0.5 * (GAMMA - 1) * velocity + xi)
        local_c = 2 / (GAMMA + 1) * (c + 0.5 * branch * (GAMMA - 1) * (xi - velocity))
        return density * (local_c / c) ** (2 / (GAMMA - 1)), local_u, pressure * (local_c / c) ** (2 * GAMMA / (GAMMA - 1))

    return fronts, evaluate


def cell_averages(left, right, cut, time, cells):
    speeds, evaluate = piecewise(left, right)
    fronts = sorted({cut + speed * time for speed in speeds})
    nodes, weights = np.polynomial.legendre.leggauss(10)
    result = np.zeros((cells, 4))
    for i in range(cells):
        start, end = i / cells, (i + 1) / cells
        splits = [start, *(f for f in fronts if start < f < end), end]
        for a, b in zip(splits, splits[1:]):
            half = 0.5 * (b - a)
            center = 0.5 * (a + b)
            q = []
            for xi in (center + half * nodes - cut) / time:
                density, velocity, press = evaluate(xi)
                q.append(conserved(density, velocity, 0.0, press))
            result[i] += cells * half * (weights @ np.asarray(q))
    return result
