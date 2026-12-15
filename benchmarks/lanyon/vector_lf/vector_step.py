"""One fully discrete periodic line step from recorded native LF interfaces."""
from dataclasses import replace
from fractions import Fraction
import math

from models import pressure, reference
from rational import Polynomial

CELLS = 8
DX = Fraction(1)
DT = Fraction(1, 64)
SCALE = DT / DX
CFL_LIMIT = Fraction(1, 4)
TOLERANCE = Fraction(1, 10**12)
SPEED_BAND = Fraction(1, 10**13)
PERTURBATION = Fraction(1, 10**9)
GAS_FAMILIES = {"euler", "isothermal", "mhd"}


def finite_bound(value):
    if value is None:
        return None
    try:
        bound = Fraction(value)
    except (ValueError, OverflowError):
        return None
    return bound if bound >= 0 else None


def speed_relation(speed, bound):
    if speed is None or bound is None:
        return "unresolved"
    if abs(speed - bound) <= SPEED_BAND * bound:
        return "equal"
    return "underestimate" if speed < bound else "overestimate"


def native_fields(result):
    return {"minus": result.minus, "plus": result.plus, "flux_left": result.flux_left,
            "flux_right": result.flux_right}


def face_record(index, result, bound, fields, u, v, flux_u, flux_v):
    ready = result.status == 0
    speeds = (result.speed1, result.speed2)
    valid_speed = ready and all(math.isfinite(s) for s in speeds)
    correct_signs = valid_speed and speeds[0] <= 0 <= speeds[1]
    symmetric_speeds = valid_speed and speeds[0] == -speeds[1]
    # Use the reported magnitude for the arithmetic check, independently of
    # whether the two signed speeds form a valid LF pair.
    speed = Fraction(max(map(abs, speeds))) if valid_speed else None
    comparison = finite_bound(bound)
    signed_relations = [speed_relation(Fraction(s), comparison) if valid_speed else "unresolved"
                        for s in (-speeds[0], speeds[1])]
    calls = native_fields(result)
    is_finite = valid_speed and all(math.isfinite(values[key]) for values in calls.values() for key in fields)
    exact, scale = {}, {}
    for key in fields:
        a, scale_a = flux_u[key]
        b, scale_b = flux_v[key]
        exact[key] = (a + b - speed * (v[key] - u[key])) / 2 if speed is not None else None
        scale[key] = (scale_a + scale_b + speed * (abs(u[key]) + abs(v[key]))) / 2 if speed is not None else None
    return {"left": index, "right": (index + 1) % CELLS, "status": result.status, "guarded": result.guarded,
            "speed1": speeds[0], "speed2": speeds[1], "returned_magnitude": speed, "independent_bound": bound,
            "speed_relation": ("invalid" if valid_speed and not (correct_signs and symmetric_speeds)
                               else speed_relation(speed, comparison)),
            "signed_speed_relations": signed_relations,
            "finite": is_finite, "correct_signs": correct_signs, "symmetric_speeds": symmetric_speeds,
            "reference_flux": exact, "flux_scale": scale, **calls}


def cell_record(index, point, incoming, outgoing, fields):
    original, actual, exact, scale, error, meets = {}, {}, {}, {}, {}, {}
    native_ready = incoming["status"] == outgoing["status"] == 0
    for field in fields:
        value = original[field] = point[field]
        result = actual[field] = (float(value) - float(SCALE) * (incoming["plus"][field] + outgoing["minus"][field])
                                  if native_ready else None)
        left, right = incoming["reference_flux"][field], outgoing["reference_flux"][field]
        if left is None or right is None:
            exact[field] = scale[field] = error[field] = None
            meets[field] = False
            continue
        exact[field] = value - SCALE * (right - left)
        scale[field] = abs(value) + SCALE * (incoming["flux_scale"][field] + outgoing["flux_scale"][field])
        error[field] = Fraction(result) - exact[field] if result is not None and math.isfinite(result) else None
        meets[field] = error[field] is not None and abs(error[field]) <= TOLERANCE * scale[field]
    return {"index": index, "initial": original, "actual": actual, "reference": exact, "scale": scale,
            "error": error, "within_tolerance": meets}


def field_total(key, cells):
    initial = sum(cell["initial"][key] for cell in cells)
    reference = [cell["reference"][key] for cell in cells]
    exact = sum(reference) if None not in reference else None
    if exact is not None and exact != initial:
        raise ArithmeticError("independent periodic flux must telescope exactly")
    values = [cell["actual"][key] for cell in cells]
    actual = sum(map(Fraction, values)) if all(v is not None and math.isfinite(v) for v in values) else None
    scales = [cell["scale"][key] for cell in cells]
    scale = sum(scales) if None not in scales else None
    error = actual - initial if actual is not None else None
    return {"initial": initial, "reference": exact, "actual": actual, "scale": scale, "error": error,
            "within_tolerance": error is not None and scale is not None and abs(error) <= TOLERANCE * scale}


def physical_minima(model, points, cells):
    if model.kind not in GAS_FAMILIES:
        return None, None, []
    densities, pressures, undefined = [], [], []
    for point, cell in zip(points, cells, strict=True):
        values = cell["actual"]
        density = values["rho"]
        actual_density = Fraction(density) if density is not None and math.isfinite(density) else None
        cell["actual_density"] = actual_density
        cell["actual_pressure"] = None
        if actual_density is not None:
            densities.append(actual_density)
        if actual_density is not None and actual_density <= 0:
            cell["pressure_status"] = "nonpositive_density"
        elif any(v is None or not math.isfinite(v) for v in values.values()):
            cell["pressure_status"] = "nonfinite_or_missing_state"
        else:
            cell["actual_pressure"] = pressure(model, point | {key: Fraction(value) for key, value in values.items()})
            cell["pressure_status"] = "evaluated"
            pressures.append(cell["actual_pressure"])
        if cell["actual_pressure"] is None:
            undefined.append(cell["index"])
    return min(densities, default=None), min(pressures, default=None), undefined


def step(model, axis, points, results, bounds):
    """Compare one recorded LF step to an exact conservative discretization.

    Points retain the exact reference inputs. Bound entries are the independent
    endpoint estimates. The numerical reference uses the returned magnitudes so
    that a physical speed error remains distinct from a conservative step error.
    """
    if not (len(points) == len(results) == len(bounds) == CELLS):
        raise ValueError(f"the periodic step needs {CELLS} states, faces and bounds")
    if axis not in model.axes:
        raise ValueError(f"unknown axis {axis!r}")
    formulas = {key: Polynomial.coerce(value) for key, value in reference(model, axis).items()}
    field_fluxes = [{key: formulas["flux_" + key].evaluate(point) for key in model.state} for point in points]
    faces = []
    for i, (result, bound) in enumerate(zip(results, bounds, strict=True)):
        j = (i + 1) % CELLS
        faces.append(face_record(i, result, bound, model.state, points[i], points[j], field_fluxes[i], field_fluxes[j]))
    cells = [cell_record(i, point, faces[i - 1], faces[i], model.state) for i, point in enumerate(points)]
    totals = {key: field_total(key, cells) for key in model.state}
    returned = [face["returned_magnitude"] for face in faces]
    independent = list(map(finite_bound, bounds))
    max_returned_cfl = SCALE * max(returned) if None not in returned else None
    max_independent_cfl = SCALE * max(independent) if None not in independent else None
    cfl = (max_returned_cfl is not None and max_returned_cfl <= CFL_LIMIT and
           max_independent_cfl is not None and max_independent_cfl <= CFL_LIMIT)
    finite = all(face["finite"] for face in faces) and all(
        value is not None and math.isfinite(value) for cell in cells for value in cell["actual"].values())
    min_density, min_pressure, undefined_pressure = physical_minima(model, points, cells)
    gas = model.kind in GAS_FAMILIES
    signed_speeds = all(face["correct_signs"] and face["symmetric_speeds"] for face in faces)
    speeds_cover_bound = signed_speeds and all(
        rel in ("equal", "overestimate") for face in faces for rel in face["signed_speed_relations"])
    positivity = (finite and speeds_cover_bound and not undefined_pressure and min_density is not None and min_density > 0 and
                  min_pressure is not None and min_pressure > 0) if gas else None
    return {
        "axis": axis, "dx": DX, "dt": DT, "dt_over_dx": SCALE,
        "step": finite and all(all(cell["within_tolerance"].values()) for cell in cells),
        "conservation": finite and all(total["within_tolerance"] for total in totals.values()),
        "cfl": cfl, "returned_cfl": max_returned_cfl, "independent_cfl": max_independent_cfl,
        "signed_speeds": signed_speeds,
        "positivity": positivity, "min_density": min_density, "min_pressure": min_pressure,
        "undefined_pressure_cells": undefined_pressure,
        "nonfinite_faces": [face["left"] for face in faces if face["status"] == 0 and not face["finite"]],
        "invalid_faces": [face["left"] for face in faces if face["status"] != 0],
        "underestimated_faces": [face["left"] for face in faces if "underestimate" in face["signed_speed_relations"]],
        "line_totals": totals, "cells": cells, "faces": faces,
    }


def step_controls(model, axis, points, results, bounds):
    """Return independent step, conservation and seam rejection records.

    The supplied baseline must pass step and conservation. An inapplicable
    seam control records its result with ``detected`` false.
    """
    baseline = step(model, axis, points, results, bounds)
    if not (baseline["step"] and baseline["conservation"]):
        raise ValueError("step controls require a passing baseline")

    def edit(index, result):
        changed = list(results)
        changed[index] = result
        return step(model, axis, points, changed, bounds)

    # Select a nonzero actual cell value whose scale is comparable to that value
    # and to its neighbor's. Apply the change through their shared face.
    eligible = []
    for cell in baseline["cells"]:
        i = cell["index"]
        next_cell = baseline["cells"][(i + 1) % CELLS]
        for field in model.state:
            value = cell["actual"][field]
            scale = max(cell["scale"][field], next_cell["scale"][field])
            if scale and 10 * abs(Fraction(value)) >= scale:
                eligible.append((abs(value), i, field))
    if not eligible:
        raise ValueError("step control needs a well-conditioned nonzero cell value")
    _, i, field = max(eligible)
    face = results[i]
    relative = float(PERTURBATION * Fraction(baseline["cells"][i]["actual"][field]) / SCALE)
    balanced = replace(face, minus=face.minus | {field: face.minus[field] + relative},
                       plus=face.plus | {field: face.plus[field] - relative})
    bad_step = edit(i, balanced)

    # The conservation target is zero residual. Scale the unmatched perturbation
    # by the full line comparison scale instead of the potentially zero target.
    line_scale = baseline["line_totals"][field]["scale"]
    unbalanced = float(PERTURBATION * line_scale / SCALE)
    bad_sum = edit(i, replace(face, minus=face.minus | {field: face.minus[field] + unbalanced}))
    seam = results[-1]
    zeros = dict.fromkeys(model.state, 0.0)
    no_wrap = edit(CELLS - 1, replace(seam, minus=zeros, plus=zeros))
    return {
        "step": {"detected": not bad_step["step"] and bad_step["conservation"], "face": i, "field": field,
                 "relative_perturbation": PERTURBATION, "scaled_cell_shift": -SCALE * Fraction(relative),
                 "step": bad_step["step"], "conservation": bad_step["conservation"]},
        "conservation": {"detected": not bad_sum["conservation"], "face": i, "field": field,
                         "relative_perturbation": PERTURBATION, "comparison_scale": line_scale,
                         "residual": bad_sum["line_totals"][field]["error"], "conservation": bad_sum["conservation"]},
        "omitted_wraparound": {"detected": not no_wrap["step"], "face": CELLS - 1,
                               "step": no_wrap["step"], "conservation": no_wrap["conservation"]},
    }
