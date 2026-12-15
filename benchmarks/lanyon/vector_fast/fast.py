"""Find the exact vector LF speed using a floating proposal and rational checks."""

from fractions import Fraction
import math
from pathlib import Path
import struct
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "lf_audit"), str(HERE.parent / "vector_lf")]

from native_lf import Result
import synthesis as slow


MAX_NEIGHBOR_STEPS = 4
FORCED_PROPOSAL = float(2**32)
XYZ = tuple("xyz")


def _approximate_endpoint(model, axis, q):
    """Use only binary64 arithmetic for the proposal. The exact checks decide."""
    if model.kind == "vlasov":
        if axis in XYZ:
            return abs(float(q["v" + axis]))
        return abs(float(q["q"]) * float(q["E" + axis[1:]]) / float(q["m"]))
    if model.kind == "maxwell":
        if model.relativistic:
            alpha = float(q["alpha"])
            wave = alpha + abs(float(q["beta_" + axis]))
            if model.cleaning:
                wave = max(wave, math.sqrt(alpha) * max(float(q["chi"]), float(q["gamma"])))
        else:
            wave = float(q["c"])
            if model.cleaning:
                wave *= max(1.0, float(q["chi"]), float(q["gamma"]))
        return wave

    rho = float(q["rho"])
    if model.kind == "mhd":
        motions = XYZ
    else:
        motions = model.axes
    if len(motions) == 1:
        velocity = (float(q["mom"]) / rho,)
    else:
        velocity = tuple(float(q["mom" + direction]) / rho for direction in motions)
    adv = abs(velocity[motions.index(axis)])
    if model.kind == "isothermal":
        return adv + float(q["vt"])
    gamma = float(q["gas_gamma"])
    thermal = float(q["energy"]) / rho - 0.5 * sum(u*u for u in velocity)
    if model.kind == "euler":
        return adv + math.sqrt(gamma * (gamma - 1.0) * thermal)

    field_squares = tuple(float(q["B" + direction]) ** 2 / rho for direction in XYZ)
    magnetic = sum(field_squares)
    transverse = sum(value for direction, value in zip(XYZ, field_squares, strict=True) if direction != axis)
    acoustic = gamma * (gamma - 1.0) * (thermal - 0.5 * magnetic)
    discriminant = (acoustic - magnetic) ** 2 + 4.0 * acoustic * transverse
    fast = adv + math.sqrt(0.5 * (acoustic + magnetic + math.sqrt(discriminant)))
    return max(fast, float(q["chi"])) if model.cleaning else fast


def _proposal(model, axis, left, right):
    try:
        a = _approximate_endpoint(model, axis, left)
        b = _approximate_endpoint(model, axis, right)
    except (OverflowError, ValueError, ZeroDivisionError):
        return None
    if not (math.isfinite(a) and math.isfinite(b) and a >= 0 and b >= 0):
        return None
    return max(0.0, a, b)


def oracle_predicates(speed):
    """Count the frozen oracle's calls from the rank of a certified answer."""
    if not math.isfinite(speed) or speed < 0:
        raise ValueError("The oracle count requires a certified finite nonnegative speed")
    # Two endpoints on the zero test. On the positive path the tests at
    # the largest finite value, answer, and predecessor add six calls.
    if speed == 0:
        return 2
    chosen_bits = struct.unpack(">Q", struct.pack(">d", speed))[0]
    count = 8
    low, high = 0, slow.MAX_FINITE_BITS
    while high - low > 1:
        mid = (low + high) // 2
        if mid >= chosen_bits:
            high = mid
        else:
            low = mid
        count += 2
    return count


def _find_speed(bounds, proposal, force):
    predicates = 0

    def accepted(value):
        nonlocal predicates
        exact = Fraction.from_float(value)
        predicates += 2
        return tuple(bound(exact) for bound in bounds)

    steps = 0
    candidate = FORCED_PROPOSAL if force else proposal
    checks = predecessor_checks = None
    while candidate is not None:
        if checks is None:
            checks = accepted(candidate)
        if all(checks):
            predecessor = math.nextafter(candidate, 0.0) if candidate else None
            if predecessor is not None and predecessor_checks is None:
                predecessor_checks = accepted(predecessor)
            minimal = predecessor_checks is None or not all(predecessor_checks)
            if minimal and not force:
                certificate = {
                    "speed_hex": candidate.hex(),
                    "endpoint_accepted": list(checks),
                    "predecessor_hex": predecessor.hex() if predecessor is not None else None,
                    "predecessor_endpoint_accepted": list(predecessor_checks) if predecessor_checks is not None else None,
                    "predecessor_rejected": True if predecessor is not None else None,
                }
                return candidate, certificate, {"fallback": False, "steps": steps, "predicates": predicates}
            if steps == MAX_NEIGHBOR_STEPS:
                break
            candidate, checks, predecessor_checks = predecessor, predecessor_checks, None
        else:
            if steps == MAX_NEIGHBOR_STEPS:
                break
            larger = math.nextafter(candidate, math.inf)
            if not math.isfinite(larger):
                break
            candidate, checks, predecessor_checks = larger, None, checks
        steps += 1

    speed, certificate = slow._least_speed(bounds)
    predicates += oracle_predicates(speed)
    return speed, certificate, {"fallback": True, "steps": steps, "predicates": predicates}


def synthesize(model, axis, left, right, flux_left, flux_right, *, force=False):
    """Return the frozen exact result, its identical certificate, and search work."""
    exact_left, exact_right = slow._checked_inputs(model, axis, left, right)
    for flux in (flux_left, flux_right):
        if set(flux) != set(model.state) or not all(isinstance(x, float) and math.isfinite(x) for x in flux.values()):
            raise ValueError("Physical flux arrays must contain finite binary64 values for all state fields")
    bounds = (slow._endpoint_bound(model, axis, exact_left), slow._endpoint_bound(model, axis, exact_right))
    proposal = _proposal(model, axis, exact_left, exact_right)
    chosen, certificate, stats = _find_speed(bounds, proposal, force)
    minus, plus = {}, {}
    for field in model.state:
        flux_jump = flux_right[field] - flux_left[field]
        state_jump = float(exact_right[field]) - float(exact_left[field])
        dissipation = chosen * state_jump
        minus[field] = 0.5 * (flux_jump - dissipation)
        plus[field] = 0.5 * (flux_jump + dissipation)
        if not math.isfinite(minus[field]) or not math.isfinite(plus[field]):
            raise OverflowError(f"Nonfinite LF arithmetic for field {field!r}")
    return Result(0, -chosen, chosen, minus, plus, dict(flux_left), dict(flux_right), False), certificate, stats
