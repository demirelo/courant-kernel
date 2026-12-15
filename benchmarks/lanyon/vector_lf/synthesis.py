"""Synthesize vector LF fluctuations with an exact binary64 speed certificate."""

from fractions import Fraction
import math
import struct

from native_lf import Result


MAX_FINITE_BITS = 0x7FEFFFFFFFFFFFFF
XYZ = tuple("xyz")


def _fast_branch(t, acoustic_sq, magnetic_sq, normal_sq):
    """Test the fast-root inequality with rational arithmetic."""
    if t < 0:
        return False
    square = t * t
    total = acoustic_sq + magnetic_sq
    return 2 * square >= total and square * (square - total) + acoustic_sq * normal_sq >= 0


def _endpoint_bound(model, axis, q):
    if model.kind == "vlasov":
        velocity = q["v" + axis] if axis in XYZ else q["q"] * q["E" + axis[1:]] / q["m"]
        magnitude = abs(velocity)
        return lambda candidate: candidate >= magnitude

    if model.kind == "maxwell":
        if not model.relativistic:
            c = q["c"]
            radius = max(c, c * q["chi"], c * q["gamma"]) if model.cleaning else c
            return lambda candidate: candidate >= radius
        transverse = q["alpha"] + abs(q["beta_" + axis])
        if not model.cleaning:
            return lambda candidate: candidate >= transverse
        longitudinal_sq = q["alpha"] * max(q["chi"] ** 2, q["gamma"] ** 2)
        return lambda candidate: candidate >= transverse and candidate * candidate >= longitudinal_sq

    from gas import pressure

    normal_momentum = "mom" if len(model.axes) == 1 and model.kind != "mhd" else "mom" + axis
    rho = q["rho"]
    normal_speed = abs(q[normal_momentum] / rho)
    if model.kind == "isothermal":
        radius = normal_speed + q["vt"]
        return lambda candidate: candidate >= radius
    acoustic_sq = q["gas_gamma"] * pressure(model, q) / rho
    if model.kind == "euler":
        def euler_bound(candidate):
            t = candidate - normal_speed
            return t >= 0 and t*t >= acoustic_sq
        return euler_bound

    magnetic_sq = sum(q["B" + direction] ** 2 for direction in XYZ) / rho
    normal_sq = q["B" + axis] ** 2 / rho
    cleaning = q["chi"] if model.cleaning else Fraction(0)

    def mhd_bound(candidate):
        return candidate >= cleaning and _fast_branch(candidate - normal_speed, acoustic_sq, magnetic_sq, normal_sq)

    return mhd_bound


def _from_bits(bits):
    return struct.unpack(">d", struct.pack(">Q", bits))[0]


def _least_speed(bounds):
    """Find the first true candidate in the ordered nonnegative finite floats."""
    def accepted(bits):
        candidate = Fraction.from_float(_from_bits(bits))
        return tuple(bound(candidate) for bound in bounds)

    low, high = 0, MAX_FINITE_BITS
    if all(accepted(0)):
        chosen = 0.0
        endpoint_checks = (True, True)
        predecessor = predecessor_checks = rejected = None
    else:
        if not all(accepted(high)):
            raise OverflowError("No finite binary64 value bounds both endpoint speeds")
        while high - low > 1:
            mid = (low + high) // 2
            if all(accepted(mid)):
                high = mid
            else:
                low = mid
        chosen = _from_bits(high)
        predecessor = _from_bits(high - 1)
        endpoint_checks = accepted(high)
        predecessor_checks = accepted(high - 1)
        rejected = not all(predecessor_checks)
        if not all(endpoint_checks) or not rejected:
            raise ArithmeticError("Exact speed certificate failed")
    return chosen, {
        "speed_hex": chosen.hex(),
        "endpoint_accepted": list(endpoint_checks),
        "predecessor_hex": predecessor.hex() if predecessor is not None else None,
        "predecessor_endpoint_accepted": list(predecessor_checks) if predecessor_checks is not None else None,
        "predecessor_rejected": rejected,
    }


def _checked_inputs(model, axis, left, right):
    if model.kind in ("isothermal", "euler", "mhd"):
        from gas import validate
    elif model.kind in ("maxwell", "vlasov"):
        from field import validate
    else:
        raise ValueError(f"Unsupported vector LF model {model.kind!r}")

    def exact(values):
        if set(values) != set(model.axes + model.parameters + model.state):
            raise ValueError("Inputs must contain all and only the model fields")
        try:
            out = {name: Fraction(value) for name, value in values.items()}
            if any(Fraction.from_float(float(q)) != q for q in out.values()):
                raise ValueError("Inexact binary64 input")
        except (ValueError, OverflowError, TypeError) as error:
            raise ValueError("Endpoint inputs must be finite and exact in binary64") from error
        return out

    a, b = exact(left), exact(right)
    validate(model, axis, a, b)
    return a, b


def synthesize(model, axis, left, right, flux_left, flux_right):
    """Use audited physical flux arrays and an independently certified LF speed."""
    left, right = _checked_inputs(model, axis, left, right)
    for flux in (flux_left, flux_right):
        if set(flux) != set(model.state) or not all(isinstance(x, float) and math.isfinite(x) for x in flux.values()):
            raise ValueError("Physical flux arrays must contain finite binary64 values for all state fields")
    chosen, certificate = _least_speed((_endpoint_bound(model, axis, left), _endpoint_bound(model, axis, right)))
    minus, plus = {}, {}
    for field in model.state:
        flux_jump = flux_right[field] - flux_left[field]
        state_jump = float(right[field]) - float(left[field])
        dissipation = chosen * state_jump
        minus[field] = 0.5 * (flux_jump - dissipation)
        plus[field] = 0.5 * (flux_jump + dissipation)
        if not math.isfinite(minus[field]) or not math.isfinite(plus[field]):
            raise OverflowError(f"Nonfinite LF arithmetic for field {field!r}")
    return Result(0, -chosen, chosen, minus, plus, dict(flux_left), dict(flux_right), False), certificate
