"""Independent conservative Rusanov flux and rational test stencil."""

from fractions import Fraction

import numpy as np


def traces(q, axis, periodic):
    before = np.roll(q, 1, axis)
    after = np.roll(q, -1, axis)
    if not periodic:
        before.swapaxes(axis, -1)[..., 0] = q.swapaxes(axis, -1)[..., 0]
        after.swapaxes(axis, -1)[..., -1] = q.swapaxes(axis, -1)[..., -1]
    backward, forward = q - before, after - q
    same_sign = (backward > 0) == (forward > 0)
    offset = 0.5 * np.where(same_sign, np.copysign(np.minimum(abs(backward), abs(forward)), backward), 0.0)
    return q - offset, q + offset


def trace_minimum(q, periodic):
    return min(float(trace.min()) for axis, wraps in zip((1, 0), periodic, strict=True)
               for trace in traces(q, axis, wraps))


def axis_flux(q, axis, periodic):
    left, right = traces(q, axis, periodic)
    neighbor = np.roll(left, -1, axis)
    plus = 0.25 * (right**2 + neighbor**2) - 0.5 * np.maximum(abs(right), abs(neighbor)) * (neighbor - right)
    if not periodic:
        # Copied endpoints give physical flux at the two boundary faces.
        oriented = q.swapaxes(axis, -1)
        plus.swapaxes(axis, -1)[..., -1] = 0.5 * oriented[..., -1]**2
    minus = np.roll(plus, 1, axis)
    influx = 0.0
    if not periodic:
        minus.swapaxes(axis, -1)[..., 0] = 0.5 * oriented[..., 0]**2
        influx = float(np.sum(0.5 * (oriented[..., 0]**2 - oriented[..., -1]**2)))
    return plus - minus, influx


def euler(q, scale, periodic):
    x, bx = axis_flux(q, 1, periodic[0])
    y, by = axis_flux(q, 0, periodic[1])
    return q - scale * (x + y), bx + by


def boundary_flux(q, periodic):
    x = 0.0 if periodic[0] else sum((0.5 * (q[:, 0]**2 - q[:, -1]**2)).tolist())
    y = 0.0 if periodic[1] else sum((0.5 * (q[0, :]**2 - q[-1, :]**2)).tolist())
    return x + y


def rational_euler(q, scale, periodic, mutation=None):
    """Use exact face flux differences on the 4×4 dyadic witness."""
    n = len(q)
    zero = Fraction(0)
    total = [[zero for _ in line] for line in q]
    influx = zero
    nonzero_slopes = []
    active_wraps = []
    for axis, wraps in enumerate(periodic):
        slopes_used = wraps_used = 0
        for transversal in range(n):
            line = q[transversal] if axis == 0 else [q[row][transversal] for row in range(n)]
            lows, highs = [], []
            for i, center in enumerate(line):
                previous = line[i - 1] if i or wraps else center
                following = line[(i + 1) % n] if i < n - 1 or wraps else center
                back, future = center - previous, following - center
                slope = (min(back, future) if back > 0 and future > 0
                         else max(back, future) if back < 0 and future < 0 else zero)
                slopes_used += slope != 0
                lows.append(center - slope / 2)
                highs.append(center + slope / 2)
            faces = []
            for i, left in enumerate(highs):
                # Mutation: replace the periodic neighbor at the x seam.
                if i == n - 1 and (not wraps or (axis == 0 and mutation == "neighbor")):
                    right = left
                else:
                    right = lows[(i + 1) % n]
                if i == n - 1 and wraps:
                    wraps_used += left != right
                faces.append((left**2 + right**2) / 4 - max(abs(left), abs(right)) * (right - left) / 2)
            left_face = faces[-1] if wraps else lows[0]**2 / 2
            if not wraps:
                influx += left_face - faces[-1]
            for i in range(n):
                diff = faces[i] - left_face
                left_face = faces[i]
                if axis == 1 and mutation == "sign":
                    diff = -diff
                if mutation == "volume":
                    diff -= (highs[i]**2 - lows[i]**2) / 2
                y, x = (transversal, i) if axis == 0 else (i, transversal)
                total[y][x] += diff
        nonzero_slopes.append(slopes_used)
        active_wraps.append(wraps_used)
    updated = [[q[y][x] - scale * total[y][x] for x in range(n)] for y in range(n)]
    return updated, influx, nonzero_slopes, active_wraps


def rational_step(q, scale, periodic, mutation=None):
    a, influx1, slopes, wraps = rational_euler(q, scale, periodic, mutation)
    b, influx2, second_slopes, second_wraps = rational_euler(a, scale, periodic, mutation)
    final = [[(u + v) / 2 for u, v in zip(line1, line2, strict=True)]
             for line1, line2 in zip(q, b, strict=True)]
    return a, final, (influx1, influx2), (slopes, second_slopes), (wraps, second_wraps)
