"""Independently specify generated Lean statements and native dispatch bindings."""

import hashlib
import re

from linear_wave import require
from linear_wave_c import TEMPLATES


NAMESPACE = "CourantKernel.MatrixWaveInstance"
TEMPLATE_SHA256 = {
    "axis.c.in": "a766df32d73269c43ea37af4b7525b666c80304aee889826ed2a8f863b0757e0",
    "driver.c.in": "1908171f0a102743e274cf97be72b78c2a53b17c9c80346fe662876828130590",
}


def statement_types(n, dimensions):
    """Return independently written propositions for every generated theorem."""
    names = {}
    for axis in "xy"[:dimensions]:
        d = f"_{axis}"
        a, rows = f"matrix{d}", f"rows{d}"
        enc, dec, speeds = (f"{term}{d}" for term in ("encode", "decode", "speeds"))
        waves = f"waves{d}"
        names.update({
            f"cubic{d}": f"({a} * {a}) * {a} = {a}",
            f"projectors{d}": f"negative{d} = minusProjection {a} ∧ stationary{d} = zeroProjection {a} ∧ "
                              f"positive{d} = plusProjection {a}",
            f"basis{d}": f"{dec} * {enc} = 1 ∧ {enc} * {dec} = 1 ∧ "
                         f"{enc} * {a} = Matrix.diagonal {speeds} * {enc}",
            f"canonical_rows{d}": f"CanonicalRows {a} {rows}",
            f"coordinates{d}_eq": f"{enc}.mulVec = blockEncode {rows} ∧ {dec}.mulVec = blockDecode {rows}",
            f"canonical_basis_reconstruct{d}": f"reconstruct {rows} = reconstructInBasis {enc} {dec}",
            f"reconstruct{d}_eq": f"reconstruct{d} = reconstruct {rows}",
            f"waves{d}_eq": f"{waves} = waves {a}",
            f"internal{d}_eq": f"internal{d} = internalChange {a}",
            f"signed_wave_sum{d}": f"∀ (l r : Field {n}) (k : Fin {n}), "
                                  f"({waves} l r).1 k + ({waves} l r).2 k = {a}.mulVec (difference r l) k",
            f"axis{d}_eq": f"axis{d} = referenceAxis {a} {rows}",
        })

    if dimensions == 1:
        shape = f"∀ {{G : PeriodicGrid}} (sx : ℝ) (u : Line G {n})"
        scale = "sx"
        series = "line"
        base = "(referenceAxis matrix_x rows_x)"
    else:
        shape = f"∀ {{Gx Gy : PeriodicGrid}} (sx sy : ℝ) (u : Plane Gx Gy {n})"
        scale = "sx sy"
        series = "plane"
        base = "(referenceAxis matrix_x rows_x) (referenceAxis matrix_y rows_y)"
    u_ref = f"({series}Euler {base} {series}Update {scale})"
    sum_cells = f"{series}Sum"
    names.update({
        "directional_eq": "directional = combine",
        "blend_eq": "graph_blend = blend",
        "update_eq": f"graph_euler = {series}Update",
        "euler_eq": f"{shape}, euler {scale} u = {u_ref} u",
        "second_stage_eq": f"{shape}, euler {scale} (euler {scale} u) = {u_ref} ({u_ref} u)",
        "step_eq": f"{shape}, step {scale} u = {series}Step {u_ref} blend u",
        "euler_sum": f"{shape} (k : Fin {n}), {sum_cells} (euler {scale} u) k = {sum_cells} u k",
        "step_sum": f"{shape} (k : Fin {n}), {sum_cells} (step {scale} u) k = {sum_cells} u k",
    })
    return names


def render_signatures(n, dimensions):
    rows = ["import Waves", "", "set_option autoImplicit false", f"namespace {NAMESPACE}",
            "open CourantKernel.MatrixWave", "open scoped Classical", ""]
    for name, proposition in statement_types(n, dimensions).items():
        rows.extend((f"example : {proposition} :=", f"  @{name}", ""))
    return "\n".join((*rows, f"end {NAMESPACE}", ""))


def _body(source, function):
    matches = re.findall(r"(?m)^(?:static )?(?:int|void) " + re.escape(function) + r"\([^{}]*\)\n\{\n(.*?)^\}",
                         source, re.DOTALL)
    require(len(matches) == 1, f"Missing or duplicate definition: {function}")
    return matches[0]


def _ordered_lines(body, expected, name):
    lines = [line.strip() for line in body.splitlines()]
    index = -1
    for marker in expected:
        require(lines.count(marker) == 1, f"Wrong number of live source bindings in {name}: {marker}")
        next_index = lines.index(marker)
        require(index < next_index, f"Misordered source bindings in {name}: {marker}")
        index = next_index


def check_dispatch(source, dimensions):
    """Check reviewed traversal templates and the actual emitted argument wiring."""
    for name, digest in TEMPLATE_SHA256.items():
        require(hashlib.sha256((TEMPLATES / name).read_bytes()).hexdigest() == digest,
                f"Unaudited native traversal template: {name}")
    axes = "xy"[:dimensions]
    coordinates = {
        "x": ("(y * nx + (x == 0 ? nx - 1 : x - 1)) * LW_COMPONENTS",
              "(y * nx + (x + 1 == nx ? 0 : x + 1)) * LW_COMPONENTS"),
        "y": ("((y == 0 ? ny - 1 : y - 1) * nx + x) * LW_COMPONENTS",
              "((y + 1 == ny ? 0 : y + 1) * nx + x) * LW_COMPONENTS"),
    }
    calls = {}
    for a in axes:
        name = f"lw_axis_{a}"
        body = _body(source, name)
        before, after = coordinates[a]
        cell = "(y * nx + x) * LW_COMPONENTS"
        for location, expected, count in (("cell", cell, 3), ("before", before, 2), ("after", after, 2)):
            actual = re.findall(rf"const size_t {location} = ([^;]+);", body)
            require(actual == [expected] * count, f"Incorrect periodic {location} index in {name}")
        expected_calls = [
            f"lw_reconstruct_{a}(input + before, input + cell, input + after, lo + cell, hi + cell);",
            f"lw_waves_{a}(hi + cell, lo + after, minus + cell, plus + cell);",
            f"lw_internal_{a}(lo + cell, hi + cell, internal);",
            "lw_directional(plus + before, internal, minus + cell, change + cell);",
        ]
        actual_calls = re.findall(r"(?m)^\s*(lw_\w+\([^;\n]+;)\s*$", body)
        require(actual_calls == expected_calls, f"Incorrect lineChange wiring in {name}")
        calls[a] = expected_calls

    spatial = _body(source, "lw_run_euler")
    axis_calls = [f"lw_axis_{axis}(nx, ny, in, change_{axis}, lo, hi, minus, plus);" for axis in axes]
    update_y = ", change_y + cell, sy" if dimensions == 2 else ""
    axis_calls.append(f"lw_euler(in + cell, change_x + cell, sx{update_y}, out + cell);")
    actual_calls = re.findall(r"(?m)^\s*(lw_\w+\([^;\n]+;)\s*$", spatial)
    require(actual_calls == axis_calls, "Incorrect lineEuler or planeEuler wiring")

    solve = _body(source, "ck_linear_wave_solve")
    integration = [
        "status = lw_run_euler(nx, ny, values, sx, sy, state, first, space);",
        "status = lw_run_euler(nx, ny, values, sx, sy, first, second, space);",
        "lw_blend(state + cell, second + cell, state + cell);",
    ]
    _ordered_lines(solve, integration, "ck_linear_wave_solve")
    _ordered_lines(_body(source, "ck_linear_wave_euler"), [
        "const int status = lw_run_euler(nx, ny, values, sx, sy, in, work, work + values);"
    ], "ck_linear_wave_euler")
    return {
        "checked": True, "scope": "Reviewed C templates, actual source arguments and call order",
        "axis_calls": calls, "euler_calls": axis_calls, "ssprk2_calls": integration,
        "template_sha256": TEMPLATE_SHA256,
    }
