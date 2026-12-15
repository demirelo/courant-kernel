"""Independent Euler and MHD endpoint speeds and dyadic audit fixtures."""

from decimal import Decimal, localcontext
from fractions import Fraction
from functools import cache
from random import Random

import models
from rational import Polynomial


SEED = 271828
PRECISION = 80
XYZ = tuple("xyz")
HALF = Fraction(1, 2)
GAMMA = Fraction(3, 2)


def _momenta(model):
    axes = XYZ if model.kind == "mhd" else model.axes
    return {axis: "mom" if len(axes) == 1 else "mom" + axis for axis in axes}


def _fraction(value):
    try:
        return Fraction(value)
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError("Gas inputs must contain finite real values") from error


def pressure(model, q):
    """Recover gas pressure from the conserved variables in exact arithmetic."""
    rho = _fraction(q["rho"])
    if rho <= 0:
        raise ValueError("Gas density must be positive")
    if model.kind == "isothermal":
        return rho * _fraction(q["vt"]) ** 2
    kinetic = sum(_fraction(q[name]) ** 2 for name in _momenta(model).values()) / (2 * rho)
    magnetic = sum(_fraction(q["B" + axis]) ** 2 for axis in XYZ) * HALF if model.kind == "mhd" else 0
    return (_fraction(q["gas_gamma"]) - 1) * (_fraction(q["energy"]) - kinetic - magnetic)


def validate(model, axis, left, right):
    """Require admissible endpoint states and one common parameter structure."""
    if model.kind not in ("euler", "isothermal", "mhd") or axis not in model.axes:
        raise ValueError("Unsupported gas model or direction")
    for point in (left, right):
        required = (*model.axes, *model.parameters, *model.state)
        for name in required:
            if name not in point:
                raise ValueError(f"Missing gas input {name!r}")
            _fraction(point[name])
        if model.kind == "isothermal":
            if point["vt"] <= 0:
                raise ValueError("Isothermal sound speed must be positive")
        elif point["gas_gamma"] <= 1 or point["energy"] <= 0:
            raise ValueError("Adiabatic index must exceed 1 and total energy must be positive")
        if model.cleaning and not 0 <= point["chi"] <= 1:
            raise ValueError("Public MHD cleaning parameter must be in [0, 1]")
        if pressure(model, point) <= 0:
            raise ValueError("Gas pressure must be positive")
    if any(left[name] != right[name] for name in model.parameters):
        raise ValueError("Both gas states must use the same parameters")


def _decimal(value):
    return Decimal(value.numerator) / Decimal(value.denominator)


@cache
def _check_cleaning_block(model, axis):
    """Check both GLM flux rows as identities in all model inputs."""
    normal = "B" + axis
    chi = Polynomial.variable("chi")
    expected = {
        "flux_" + normal: Polynomial.variable("psi"),
        "flux_psi": chi * chi * Polynomial.variable(normal),
    }
    reference = models.reference(model, axis)
    for row, polynomial in expected.items():
        if Polynomial.coerce(reference[row]) != polynomial:
            raise ValueError(f"{model.prefix}/{axis} cleaning flux row {row} differs from the exact GLM block")


def speed(model, axis, q):
    """Return the endpoint characteristic magnitude, including the GLM block."""
    validate(model, axis, q, q)
    rho = _fraction(q["rho"])
    normal_velocity = _fraction(q[_momenta(model)[axis]]) / rho
    with localcontext() as context:
        context.prec = PRECISION
        advection = _decimal(abs(normal_velocity))
        if model.kind == "isothermal":
            return advection + _decimal(_fraction(q["vt"]))
        acoustic_sq = _decimal(_fraction(q["gas_gamma"]) * pressure(model, q) / rho)
        if model.kind == "euler":
            return advection + acoustic_sq.sqrt()
        magnetic_sq = _decimal(sum(_fraction(q["B" + a]) ** 2 for a in XYZ) / rho)
        transverse_sq = _decimal(sum(_fraction(q["B" + a]) ** 2 for a in XYZ if a != axis) / rho)
        # This form avoids subtraction of nearly equal terms for parallel fields.
        discriminant = (acoustic_sq - magnetic_sq) ** 2 + 4 * acoustic_sq * transverse_sq
        fast = ((acoustic_sq + magnetic_sq + discriminant.sqrt()) / 2).sqrt()
        physical = advection + fast
        if model.cleaning:
            _check_cleaning_block(model, axis)
            # The closed two-row block has characteristic polynomial lambda^2 - chi^2.
            return max(physical, _decimal(_fraction(q["chi"])))
        return physical


def _state(model, axis, *, density=1, normal_velocity=0, tangent_velocity=0,
           gas_pressure=HALF, vt=Fraction(3, 4), normal_field=0, tangent_field=0,
           other_field=0, gas_gamma=GAMMA, chi=Fraction(3, 4), psi=0):
    momentum_names = _momenta(model)
    directions = (axis, *(a for a in momentum_names if a != axis))
    rho, un, ut = map(Fraction, (density, normal_velocity, tangent_velocity))
    velocity = dict(zip(directions, (un, ut, -ut * HALF)))
    q = {"rho": rho, **{name: rho * velocity[a] for a, name in momentum_names.items()}}
    if model.kind == "isothermal":
        q["vt"] = Fraction(vt)
        return q
    q["gas_gamma"] = Fraction(gas_gamma)
    q["energy"] = Fraction(gas_pressure) / (q["gas_gamma"] - 1) + HALF * rho * sum(u*u for u in velocity.values())
    if model.kind == "mhd":
        field = dict(zip(directions, map(Fraction, (normal_field, tangent_field, other_field)), strict=True))
        q.update({"B" + a: b for a, b in field.items()})
        q["energy"] += HALF * sum(b*b for b in field.values())
        if model.cleaning:
            q.update(chi=Fraction(chi), psi=Fraction(psi))
    return q


def _point(model, axis, state, normal_coordinate):
    return {**{a: Fraction(normal_coordinate) if a == axis else Fraction(0) for a in model.axes}, **state}


def pairs(model, axis):
    """Return 40 fixed, distinct ordered endpoint pairs in a normal direction."""
    if axis not in model.axes or model.kind not in ("euler", "isothermal", "mhd"):
        raise ValueError("Unsupported gas model or direction")
    results = {}
    seen = set()

    def add(label, left, right):
        if left == right:
            l_coord = r_coord = Fraction(0)
        else:
            l_coord, r_coord = -Fraction(1, 4), Fraction(1, 4)
        a = _point(model, axis, left, l_coord)
        b = _point(model, axis, right, r_coord)
        key = (tuple(sorted(a.items())), tuple(sorted(b.items())))
        if key in seen or label in results:
            raise ValueError(f"Duplicate gas pair {label}")
        validate(model, axis, a, b)
        seen.add(key)
        results[label] = (a, b)

    def state(**kwargs):
        return _state(model, axis, **kwargs)

    rest = state()
    right = state(density=Fraction(5, 4), normal_velocity=Fraction(7, 8), tangent_velocity=-Fraction(1, 4),
                  gas_pressure=Fraction(3, 4), normal_field=Fraction(1, 4), tangent_field=Fraction(3, 8),
                  psi=Fraction(1, 8))
    left = state(density=Fraction(3, 4), normal_velocity=-Fraction(5, 8), tangent_velocity=Fraction(1, 2),
                 gas_pressure=Fraction(1), normal_field=Fraction(1, 4), tangent_field=-Fraction(1, 8),
                 other_field=Fraction(1, 4), psi=-Fraction(1, 16))
    contact_left = state(density=Fraction(3, 4))
    contact_right = state(density=Fraction(3, 2))
    add("rest_equal", rest, rest)
    add("moving_equal", right, right)
    add("signed_jump", left, right)
    add("signed_jump_reverse", right, left)
    add("rest_density_jump", contact_left, contact_right)
    add("rest_density_jump_reverse", contact_right, contact_left)

    if model.kind == "mhd":
        parallel = state(normal_field=Fraction(5, 4))
        transverse = state(tangent_field=Fraction(5, 4))
        fast_flow = state(normal_velocity=Fraction(3, 2))
        fast_reverse = state(normal_velocity=-Fraction(3, 2))
        add("parallel_rest_equal", parallel, parallel)
        add("transverse_rest_equal", transverse, transverse)
        add("fast_unmagnetized_equal", fast_flow, fast_flow)
        add("fast_unmagnetized_reversal", fast_flow, fast_reverse)
        add("fast_unmagnetized_reversal_reverse", fast_reverse, fast_flow)
        if model.cleaning:
            clean_rest = state(gas_pressure=Fraction(1, 8), chi=1)
            clean_left = state(gas_pressure=Fraction(1, 8), chi=1, normal_field=Fraction(1, 8),
                               psi=Fraction(1, 16))
            clean_right = state(density=Fraction(5, 4), gas_pressure=Fraction(1, 8), chi=1,
                                normal_field=-Fraction(1, 8), psi=-Fraction(1, 32))
            add("cleaning_rest_equal", clean_rest, clean_rest)
            add("cleaning_dominant", clean_left, clean_right)
            add("cleaning_dominant_reverse", clean_right, clean_left)

    rng = Random(f"{SEED}/{model.prefix}/{axis}")
    while len(results) < 40:
        normal_field = Fraction(rng.randrange(-5, 6), 8)
        gas_gamma = Fraction(rng.choice((5, 6, 8)), 4)
        vt = Fraction(rng.choice((2, 3, 4, 5)), 4)
        chi = Fraction(rng.choice((2, 3, 4)), 4)

        def sample():
            return state(density=Fraction(rng.randrange(5, 15), 8),
                         normal_velocity=Fraction(rng.randrange(-11, 12), 8),
                         tangent_velocity=Fraction(rng.randrange(-5, 6), 8),
                         gas_pressure=Fraction(rng.randrange(3, 11), 8), normal_field=normal_field,
                         tangent_field=Fraction(rng.randrange(-7, 8), 8),
                         other_field=Fraction(rng.randrange(-4, 5), 8), psi=Fraction(rng.randrange(-7, 8), 64),
                         gas_gamma=gas_gamma, vt=vt, chi=chi)

        add(f"seeded_{len(results):02d}", sample(), sample())
    return results


def lines(model, axis):
    """Return nonconstant eight-cell lines with unit spacing and shared parameters."""
    if axis not in model.axes or model.kind not in ("euler", "isothermal", "mhd"):
        raise ValueError("Unsupported gas model or direction")
    densities = (8, 9, 7, 10, 11, 8, 9, 6)
    velocities = (3, -1, 5, 0, -2, -4, 6, 2)
    pressures = (5, 7, 6, 10, 8, 4, 6, 5)
    profiles = {"ordinary": [_state(model, axis, density=Fraction(d, 8), normal_velocity=Fraction(u, 8),
                                    tangent_velocity=Fraction(2-i, 16), gas_pressure=Fraction(p, 8),
                                    normal_field=Fraction(1, 4), tangent_field=Fraction(i-2, 8),
                                    other_field=Fraction(3-i, 16), psi=Fraction(i-4, 64))
                             for i, (d, u, p) in enumerate(zip(densities, velocities, pressures, strict=True))]}
    if model.kind == "mhd":
        profiles["fast_unmagnetized"] = [
            _state(model, axis, density=Fraction(d, 8), normal_velocity=Fraction(12+u, 8),
                   tangent_velocity=Fraction(2-i, 16), gas_pressure=Fraction(3, 8))
            for i, (d, u) in enumerate(zip(densities, velocities, strict=True))]
        if model.cleaning:
            profiles["cleaning_dominant"] = [
                _state(model, axis, density=Fraction(d, 8), normal_velocity=Fraction(u, 64),
                       gas_pressure=Fraction(1, 8), normal_field=Fraction(i-4, 32),
                       tangent_field=Fraction(3-i, 32), chi=1, psi=Fraction(3-i, 64))
                for i, (d, u) in enumerate(zip(densities, velocities, strict=True))]
    return {label: [_point(model, axis, q, i + HALF) for i, q in enumerate(profile)]
            for label, profile in profiles.items()}
