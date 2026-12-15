"""Independent upwind flux differences and exact rational linear stencils."""

from fractions import Fraction

import numpy as np


AXES = (2, 1, 0)


def euler(q, scale, velocity):
    change = np.zeros_like(q)
    for axis, speed in zip(AXES, velocity, strict=True):
        if speed == 0.0:
            continue
        backward = q - np.roll(q, 1, axis=axis)
        forward = np.roll(q, -1, axis=axis) - q
        offset = np.where((backward > 0) == (forward > 0),
                          np.copysign(np.minimum(abs(backward), abs(forward)) * 0.5, backward), 0.0)
        upwind = q + offset if speed > 0.0 else np.roll(q - offset, -1, axis=axis)
        faces = speed * upwind
        change += faces - np.roll(faces, 1, axis=axis)
    return q - scale * change


def trajectory(initial, steps, scale, velocity):
    """Use one independent recurrence for all eligible native implementations."""
    phases = np.empty((steps, 3, *initial.shape), dtype=np.float64)
    q = initial
    for step in range(steps):
        first, second, complete = phases[step]
        first[:] = euler(q, scale, velocity)
        second[:] = euler(first, scale, velocity)
        complete[:] = 0.5 * q + 0.5 * second
        q = complete
    return phases


def rational_euler(q, scale, velocity, mutation=None):
    """Enumerate periodic lines and exact signed upwind fluxes."""
    n = len(q)
    zero = Fraction(0)
    changes = np.full(q.shape, zero, dtype=object)
    active_slopes, active_seams = [], []
    for storage_axis, speed in zip(AXES, velocity, strict=True):
        fields = np.moveaxis(q, storage_axis, -1)
        direction = np.moveaxis(changes, storage_axis, -1)
        x_axis = storage_axis == 2
        if x_axis and mutation == "speed_sign":
            speed = -speed
        slopes_used = seams_used = 0
        for a in range(n):
            for b in range(n):
                values = fields[a, b]
                low, high = [], []
                for i, center in enumerate(values):
                    backward = center - values[i - 1]
                    forward = values[(i + 1) % n] - center
                    offset = (min(backward, forward) if backward > 0 and forward > 0 else
                              max(backward, forward) if backward < 0 and forward < 0 else zero) / 2
                    if x_axis and mutation == "slope":
                        offset = zero
                    slopes_used += offset != 0 and speed != 0
                    low.append(center - offset)
                    high.append(center + offset)
                seams_used += high[-1] != low[0] and speed != 0
                faces = [speed * (high[i] if speed > 0 else low[(i + 1) % n]) for i in range(n)]
                if x_axis and mutation == "seam" and n > 1:
                    faces[-1] = speed * (high[0] if speed > 0 else low[1])
                for i, face in enumerate(faces):
                    direction[a, b, i] += face - faces[i - 1]
        active_slopes.append(slopes_used)
        active_seams.append(seams_used)
    return q - scale * changes, active_slopes, active_seams


def rational_step(q, scale, velocity, mutation=None):
    first, slopes_first, seams_first = rational_euler(q, scale, velocity, mutation)
    second, slopes_second, seams_second = rational_euler(first, scale, velocity, mutation)
    return (first, second, (q + second) / 2), (slopes_first, slopes_second), (seams_first, seams_second)
