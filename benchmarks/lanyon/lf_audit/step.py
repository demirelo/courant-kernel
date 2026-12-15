"""Check one first-order periodic line step using compiled LF fluctuations.

Each interface uses unmodified cell values. The exact reference uses a single
conservative numerical flux per face. This directional test includes neither
diffusion nor a modal update.
"""

from fractions import Fraction
import math


SIGNED = tuple(Fraction(i, 8) for i in (6, -4, 0, 1, -7, 4, -2, 5))
ZERO_WRAP = tuple(Fraction(i, 8) for i in (0, 6, -4, 2, -7, 4, -2, 0))
NORMAL_MAGNITUDE = dict(zip("xyz", (Fraction(3, 4), Fraction(5, 8), Fraction(7, 8))))
STEP_SCALE = Fraction(1, 8)
TOLERANCE = Fraction(1, 10**12)
PREDICATES = {1: "left_state", 2: "right_state", 4: "parameters"}


def conservative_step(kind, states, scale, velocity=None):
    """Return the exact face fluxes and finite-volume update with periodic indexing."""
    if kind == "burgers":
        # The Rusanov flux is the average physical flux minus half the jump
        # times the maximum characteristic speed of the two states.
        fluxes = tuple((left**2 + right**2) / 4 - max(abs(left), abs(right)) * (right - left) / 2
                       for left, right in zip(states, states[1:] + states[:1], strict=True))
    elif kind == "advection" and velocity is not None:
        upwind = states if velocity >= 0 else states[1:] + states[:1]
        fluxes = tuple(velocity * value for value in upwind)
    else:
        raise ValueError(f"No conservative step reference for {kind!r} with velocity {velocity!r}")
    return fluxes, tuple(value - scale * (flux - fluxes[i - 1])
                         for i, (value, flux) in enumerate(zip(states, fluxes, strict=True)))


def parameters(model, axis, velocity):
    """Select valid constant advection, viscosity and diffusion parameters."""
    values = {}
    if model.kind == "advection":
        for direction in model.axes:
            name = "a" if len(model.axes) == 1 else "a" + direction
            value = velocity if direction == axis else NORMAL_MAGNITUDE[direction]
            values[name] = value
    for name in model.parameters:
        if name in values:
            continue
        if name in ("D", "nu"):
            values[name] = Fraction(1, 4)
            continue
        prefix = "D" if model.kind == "advection" else "nu_"
        normal_pair = name.removeprefix(prefix)
        if name.startswith(prefix) and len(normal_pair) == 2 and set(normal_pair) <= set(model.axes):
            a, b = normal_pair
            values[name] = Fraction(1, 4) if a == b else Fraction(0)
            continue
        raise ValueError(f"No periodic step fixture for parameter {name!r}")
    if set(values) != set(model.parameters):
        raise ValueError(f"Unexpected speed parameters for {model.kind}: {model.parameters!r}")
    return values


def sample_text(value):
    if value is None or math.isfinite(value):
        return value
    if math.isnan(value):
        return "nan"
    return "+inf" if value > 0 else "-inf"


def magnitude_within_limit(error, expected):
    return abs(error) <= TOLERANCE * (1 + abs(expected))


def step_case(pin, call, axis, case, states, guarded, velocity=None):
    """Use adjacent compiled fluctuations for a line step and keep every face result."""
    model = pin.model
    constants = parameters(model, axis, velocity)
    dx = Fraction(1, len(states))
    initial_mass = dx * sum(states)
    fluxes, expected = conservative_step(model.kind, states, STEP_SCALE, velocity)
    expected_mass = dx * sum(expected)
    if expected_mass != initial_mass:
        raise ArithmeticError("The exact periodic reference lost mass")

    points = []
    for i, value in enumerate(states):
        coords = {direction: Fraction(1, 2) for direction in model.axes}
        coords[axis] = (i + Fraction(1, 2)) * dx
        point = {**coords, **constants, "f": value}
        numeric = {name: float(exact) for name, exact in point.items()}
        if any(Fraction.from_float(numeric[name]) != exact for name, exact in point.items()):
            raise ValueError("Periodic step fixtures must be exact in binary64")
        points.append(numeric)

    faces = []
    splits = []
    invalid = []
    adapter_errors = []
    nonfinite = []
    expected_guards = []
    actual_guards = []
    for left in range(len(points)):
        right = (left + 1) % len(points)
        if (model.kind == "burgers" and states[left] == states[right] == 0) or velocity == 0:
            expected_guards.append(left)
        result = call(axis, points[left], points[right], guarded=guarded)
        predicate_failures = [name for bit, name in PREDICATES.items() if result.status & bit]
        if predicate_failures:
            invalid.append(left)
        if result.status & ~7:
            adapter_errors.append(left)
        if result.guarded:
            actual_guards.append(left)
        minus = result.minus["f"] if result.status == 0 else None
        plus = result.plus["f"] if result.status == 0 else None
        if result.status == 0 and not (math.isfinite(minus) and math.isfinite(plus)):
            nonfinite.append(left)
        splits.append((minus, plus))
        faces.append({"left": left, "right": right, "status": result.status,
                      "invalid_predicates": predicate_failures, "guard_applied": bool(result.guarded),
                      "minus": sample_text(minus), "plus": sample_text(plus),
                      "speed1": sample_text(result.speed1) if result.status == 0 else None,
                      "speed2": sample_text(result.speed2) if result.status == 0 else None,
                      "flux_left": sample_text(result.flux_left["f"]) if result.status == 0 else None,
                      "flux_right": sample_text(result.flux_right["f"]) if result.status == 0 else None})

    actual = []
    for i, value in enumerate(states):
        minus, plus = splits[i][0], splits[i - 1][1]
        actual.append(None if minus is None or plus is None else float(value) - float(STEP_SCALE) * (plus + minus))
    finite = all(value is not None and math.isfinite(value) for value in actual)
    exact_actual = tuple(Fraction.from_float(value) for value in actual) if finite else ()
    actual_mass = dx * sum(exact_actual) if finite else None
    mass_error = actual_mass - initial_mass if finite else None
    errors = tuple(value - ref for value, ref in zip(exact_actual, expected, strict=True)) if finite else ()
    field_gate = finite and all(magnitude_within_limit(error, ref)
                               for error, ref in zip(errors, expected, strict=True))
    mass_gate = finite and magnitude_within_limit(mass_error, initial_mass)
    guard_gate = actual_guards == (expected_guards if guarded else [])
    if adapter_errors:
        status = "fail_adapter"
    elif nonfinite or any(value is not None and not math.isfinite(value) for value in actual):
        status = "fail_nonfinite"
    elif invalid:
        status = "excluded_invalid_inputs"
    elif field_gate and mass_gate and guard_gate:
        status = "pass"
    else:
        status = "fail_mismatch"
    return {
        "variant": pin.entry.variant,
        "repository": pin.entry.repository,
        "source_sha256": pin.source_sha256,
        "axis": axis,
        "case": case,
        "mode": "guarded" if guarded else "raw",
        "status": status,
        "n": len(states),
        "dx": str(dx),
        "dt": str(STEP_SCALE * dx),
        "dt_over_dx": str(STEP_SCALE),
        "normal_velocity": str(velocity) if velocity is not None else None,
        "parameters": {name: str(value) for name, value in constants.items()},
        "initial_exact": list(map(str, states)),
        "reference_flux_exact": list(map(str, fluxes)),
        "reference_field_exact": list(map(str, expected)),
        "actual_field": list(map(sample_text, actual)),
        "initial_mass_exact": str(initial_mass),
        "reference_mass_exact": str(expected_mass),
        "actual_mass_exact": str(actual_mass) if finite else None,
        "mass_error_exact": str(mass_error) if finite else None,
        "max_field_error_exact": str(max(map(abs, errors))) if finite else None,
        "field_gate": field_gate,
        "mass_gate": mass_gate,
        "guard_gate": guard_gate,
        "zero_speed_face_indices": expected_guards,
        "guarded_face_indices": actual_guards,
        "nonfinite_face_indices": nonfinite,
        "excluded_face_indices": invalid,
        "adapter_error_face_indices": adapter_errors,
        "faces": faces,
    }


def audit(pin, call):
    """Return raw and guarded directional step rows for one supported scalar pin."""
    if pin.model.state != ("f",) or pin.model.kind not in ("burgers", "advection"):
        raise ValueError("Periodic step audit requires a supported scalar Burgers or advection pin")
    rows = []
    for axis in pin.axes:
        if pin.model.kind == "burgers":
            cases = (("signed", SIGNED, None), ("zero_wrap", ZERO_WRAP, None))
        else:
            speed = NORMAL_MAGNITUDE[axis]
            cases = (("positive_speed", SIGNED, speed), ("negative_speed", SIGNED, -speed),
                     ("zero_speed", SIGNED, Fraction(0)))
        for case, states, velocity in cases:
            for guarded in (False, True):
                rows.append(step_case(pin, call, axis, case, states, guarded, velocity=velocity))
    return rows
