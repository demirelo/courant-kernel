"""Enclose the analytic Orszag–Tang cell means and certify binary64 rounding."""

import hashlib
import math
import operator
from random import Random
import struct
import sys

from flint import arb, ctx, fmpq
import numpy as np


PRECISION = 160
WITNESS_SEED = 2026121505
WITNESS_LIMIT = 256
RHO, MX, MY, MZ, BX, BY, BZ, ENERGY, PSI = range(9)
HALF_TURN = (1, -1, -1, 1, -1, -1, 1, 1, 1)


def in_rounding_cell(enclosure, candidate):
    """Check strict containment in the exact midpoint cell of a finite float."""
    if not math.isfinite(candidate) or not enclosure.is_finite():
        return False
    if enclosure.is_zero():
        return candidate == 0.0 and math.copysign(1.0, candidate) == 1.0
    if candidate == 0.0:
        negative = math.copysign(1.0, candidate) < 0
        if not (enclosure < 0 if negative else enclosure > 0):
            return False
    if ctx.prec < 54:
        raise ValueError("Checking binary64 midpoints requires at least 54-bit Arb precision")
    previous = math.nextafter(candidate, -math.inf)
    following = math.nextafter(candidate, math.inf)
    # An adjacent-float midpoint has at most 54 significant bits. At
    # overflow the virtual neighbor is ±2**1024, with the same midpoint rule.
    center = arb(candidate)
    lower = (center + (arb(previous) if math.isfinite(previous) else -arb(2)**1024)) * 0.5
    upper = (center + (arb(following) if math.isfinite(following) else arb(2)**1024)) * 0.5
    return enclosure > lower and enclosure < upper


def round_enclosure(enclosure):
    """Use the midpoint only as a proposal. Refuse any uncertified result."""
    if enclosure.is_zero():
        return 0.0
    candidate = float(enclosure.mid())
    if math.isfinite(candidate):
        if in_rounding_cell(enclosure, candidate):
            return candidate
        for direction in (-math.inf, math.inf):
            guess = math.nextafter(candidate, direction)
            if in_rounding_cell(enclosure, guess):
                return guess
    raise ValueError("No strict binary64 rounding cell contains the enclosure")


def _center_factors(n, k):
    sinc = arb(fmpq(k, n)).sinc_pi()
    twice_sinc = arb(fmpq(2*k, n)).sinc_pi()
    sine, square = [], []
    for i in range(n):
        angle = k * (2*i + 1)
        sine.append(arb(fmpq(angle, n)).sin_pi() * sinc)
        square.append((1 - arb(fmpq(2*angle, n)).cos_pi() * twice_sinc) * 0.5)
    return sine, square


def _endpoint_factors(n, k):
    cosines = [arb(fmpq(2*k*i, n)).cos_pi() for i in range(n+1)]
    double_sines = [arb(fmpq(4*k*i, n)).sin_pi() for i in range(n+1)]
    sine_step = n / (2*k*arb.pi())
    square_step = n / (8*k*arb.pi())
    sine = []
    for i in range(n):
        difference = cosines[i] - cosines[i+1]
        # The two endpoint cosines are exactly equal when their rational
        # arguments differ by, or sum to, an even integer.
        if (2*k) % (2*n) == 0 or (2*k*(2*i+1)) % (2*n) == 0:
            if not difference.contains(0):
                raise ValueError("Endpoint cosines contradict their exact equality")
            difference = arb(0)
        sine.append(difference * sine_step)
    square = [arb(0.5) - (double_sines[i+1] - double_sines[i]) * square_step for i in range(n)]
    return sine, square


def _check_factors(primary, independent):
    for first, second in zip(primary, independent, strict=True):
        for i, (a, b) in enumerate(zip(first, second, strict=True)):
            if not a.overlaps(b):
                raise ValueError(f"Center and endpoint factors do not overlap at index {i}")


def _axis_factors(n):
    centers = {k: _center_factors(n, k) for k in (1, 2)}
    endpoints = {k: _endpoint_factors(n, k) for k in (1, 2)}
    for k in (1, 2):
        _check_factors(centers[k], endpoints[k])
        for formulation in (centers, endpoints):
            for values, mean in zip(formulation[k], (arb(0), arb(0.5)), strict=True):
                if not sum(values, arb(0)).contains(n * mean):
                    raise ValueError(f"Enclosures do not contain the full-axis analytic mean for k={k}")
    return centers, endpoints


def _witness_indices(n):
    landmarks = (0, 1, n//4, n//2, 3*n//4, n-2, n-1)
    indices = {(i, j) for i in landmarks for j in landmarks}
    rng = Random(WITNESS_SEED + n)
    while len(indices) < min(WITNESS_LIMIT, n*n):
        indices.add((rng.randrange(n), rng.randrange(n)))
    return sorted(indices)


def _witness_components(y, x, i, j):
    """Evaluate a complete cell from antiderivatives and expanded constants."""
    pi = arb.pi()
    rho = 25 / (36*pi)
    inverse_field_scale = 2*pi.sqrt()
    sy, sy2 = y[1][0][i], y[1][1][i]
    sx, sx2 = x[1][0][j], x[1][1][j]
    tx, tx2 = x[2][0][j], x[2][1][j]
    energy = (45 + 34*sy2 + 25*sx2 + 9*tx2) / (72*pi)
    return (rho, -25*sy/(36*pi), 25*sx/(36*pi), arb(0),
            -sy/inverse_field_scale, tx/inverse_field_scale, arb(0), energy, arb(0))


def _check_controls(rho, q_rho, x_center, x_endpoint):
    if any(in_rounding_cell(rho, math.nextafter(q_rho, direction)) for direction in (-math.inf, math.inf)):
        raise ValueError("The midpoint check accepted a one-ULP change")
    wide = arb(q_rho).union(arb(math.nextafter(q_rho, math.inf)))
    try:
        round_enclosure(wide)
    except ValueError:
        pass
    else:
        raise ValueError("The midpoint check accepted an interval spanning adjacent floats")
    try:
        _check_factors(x_center[2], x_endpoint[1])
    except ValueError:
        pass
    else:
        raise ValueError("Independent factors did not reject the wrong Fourier frequency")


def _diagnostics(state, rho, pressure):
    if not np.isfinite(state).all() or not (state[:, :, RHO] > 0).all():
        raise ValueError("Rounded input has a nonfinite value or nonpositive density")
    analytic = [rho, arb(0), arb(0), arb(0), arb(0), arb(0), arb(0), 79 / (72*arb.pi()), arb(0)]
    means, references, mean_errors, defects = [], [], [], []
    n = state.shape[0]
    for field, sign in enumerate(HALF_TURN):
        layer = state[:, :, field]
        mean = math.fsum(layer.flat) / (n*n)
        target = round_enclosure(analytic[field])
        error = abs(mean - target)
        if error > 4 * math.ulp(float(np.abs(layer).max())):
            raise ValueError(f"Rounded input misses the conserved mean for field {field}")
        means.append(mean)
        references.append(target)
        mean_errors.append(error)
        defects.append(float(np.max(np.abs(layer - sign*layer[::-1, ::-1]))))
    if any(defects):
        raise ValueError("Rounded input fails exact half-turn symmetry")
    kinetic = 0.5 * (state[:, :, MX]**2 + state[:, :, MY]**2) / state[:, :, RHO]
    magnetic = 0.5 * (state[:, :, BX]**2 + state[:, :, BY]**2)
    recovered_pressure = (5.0/3.0 - 1.0) * (state[:, :, ENERGY] - kinetic - magnetic)
    min_pressure = float(recovered_pressure.min())
    p_analytic = round_enclosure(pressure)
    if min_pressure <= 0 or min_pressure < p_analytic - 8*math.ulp(p_analytic):
        raise ValueError("Rounded input has an inadmissible recovered pressure")
    return {"rounded_means": means, "analytic_means_binary64": references, "mean_abs_error": mean_errors,
            "half_turn_by_component": defects, "half_turn_max": max(defects),
            "min_density": float(state[:, :, RHO].min()), "min_pressure": min_pressure,
            "analytic_pressure_binary64": p_analytic}


def initial_state(n):
    """Return a certified C-contiguous [y,x,field] array and JSON-ready evidence."""
    n = operator.index(n)
    if n < 3:
        raise ValueError("The MHD grid needs at least three cells per axis")
    with ctx.workprec(PRECISION):
        x, x_endpoint = _axis_factors(n)
        y, y_endpoint = _axis_factors(n)
        pi = arb.pi()
        rho, pressure = 25 / (36*pi), 5 / (12*pi)
        field = 1 / (4*pi).sqrt()
        thermal = pressure / (arb(fmpq(5, 3)) - 1)
        kinetic_scale = rho * 0.5
        magnetic_scale = field * field * 0.5

        q_rho = round_enclosure(rho)
        mx = [round_enclosure(-rho*sine) for sine in y[1][0]]
        my = [round_enclosure(rho*sine) for sine in x[1][0]]
        bx = [round_enclosure(-field*sine) for sine in y[1][0]]
        by = [round_enclosure(field*sine) for sine in x[2][0]]
        y_energy = [thermal + (kinetic_scale + magnetic_scale)*value for value in y[1][1]]
        x_energy = [kinetic_scale*s1 + magnetic_scale*s2 for s1, s2 in zip(x[1][1], x[2][1], strict=True)]

        state = np.zeros((n, n, 9), dtype=np.float64)
        zero = round_enclosure(arb(0))
        state[:, :, RHO] = q_rho
        state[:, :, MX] = np.asarray(mx)[:, None]
        state[:, :, MY] = my
        state[:, :, BX] = np.asarray(bx)[:, None]
        state[:, :, BY] = by
        state[:, :, MZ] = state[:, :, BZ] = state[:, :, PSI] = zero
        for i in range(n):
            state[i, :, ENERGY] = [round_enclosure(y_energy[i] + value) for value in x_energy]

        witnesses = _witness_indices(n)
        witness_hash = hashlib.sha256()
        for i, j in witnesses:
            independent = _witness_components(y_endpoint, x_endpoint, i, j)
            primary = (rho, -rho*y[1][0][i], rho*x[1][0][j], arb(0),
                       -field*y[1][0][i], field*x[2][0][j], arb(0), y_energy[i] + x_energy[j], arb(0))
            for enclosure, alternative, rounded in zip(primary, independent, state[i, j], strict=True):
                if not enclosure.overlaps(alternative) or not in_rounding_cell(alternative, float(rounded)):
                    raise ValueError(f"Full-cell witness disagrees at row {i}, column {j}")
            witness_hash.update(struct.pack("<QQ", i, j))

        _check_controls(rho, q_rho, x, x_endpoint)
        diagnostics = _diagnostics(state, rho, pressure)
    cells = n*n
    zero_checks = 3*cells + n*sum(values.count(0.0) for values in (mx, my, bx, by))
    evidence = {
        "n": n, "precision_bits": PRECISION, "gamma_exact": "5/3",
        "dtype": state.dtype.str, "byte_order": sys.byteorder,
        "state_sha256": hashlib.sha256(memoryview(state).cast("B")).hexdigest(),
        "enclosure_checks": 9*cells, "strict_midpoint_checks": 9*cells - zero_checks,
        "exact_zero_checks": zero_checks, "primary_rounding_evaluations": cells + 4*n + 2,
        "factor_checks": 8*n, "factor_mean_checks": 16,
        "witness_cells": len(witnesses), "witness_component_checks": 9*len(witnesses),
        "witness_seed_base": WITNESS_SEED, "witness_index_sha256": witness_hash.hexdigest(),
        "controls": {"one_ulp_rejected": True, "wide_interval_rejected": True, "wrong_frequency_rejected": True},
        **diagnostics,
    }
    return state, evidence
