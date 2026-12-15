#!/usr/bin/env python3
"""Emit, regenerate and verify exact-real matrix-wave instances."""

import argparse
from fractions import Fraction
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from linear_wave import load_spec, mutate_graph, parse_spec, synthesize, validate


ROOT = Path(__file__).resolve().parents[1]
NAMESPACE = "CourantKernel.MatrixWaveInstance"
AXES = ("x", "y")
OPERATORS = {"add": "+", "sub": "-", "mul": "*"}

PREFIX = """import CourantKernel.MatrixWave
import CourantKernel.AxiomAudit

/-! Generated from the checked scalar graph. Proofs concern real arithmetic. -/
namespace CourantKernel.MatrixWaveInstance

noncomputable section
open CourantKernel.MatrixWave
open scoped Classical
set_option autoImplicit false
-- Matrix expansion is bounded by six rows and columns.
set_option maxHeartbeats 2000000

-- A single proof script covers both one-component and larger matrices.
-- For a given input, simplification can discharge the optional algebra goals.
set_option linter.unnecessarySeqFocus false
set_option linter.unusedTactic false
set_option linter.unreachableTactic false"""


def _number(value):
    exact = Fraction(value)
    return str(exact.numerator) if exact.denominator == 1 else f"({exact.numerator} / {exact.denominator})"


def _vector(values):
    items = tuple(values)
    tail = items[-1]
    for i in reversed(range(len(items) - 1)):
        tail = f"if idx.val = {i} then {items[i]} else {tail}"
    binder = "idx" if len(items) > 1 else "_idx"
    return f"(fun ({binder} : Fin {len(items)}) => {tail})"


def _matrix(entries):
    return "Matrix.of " + _vector(_vector(map(_number, row)) for row in entries)


def _reference_rows(entries):
    # Derive the independent reference's row tags directly from the specification.
    rows = []
    for i, row in enumerate(entries):
        partners = [(j, sign) for j, sign in enumerate(row) if j != i and sign]
        if not partners:
            rows.append(".single")
        else:
            (j, sign), = partners
            end = "first" if i < j else "second"
            rows.append(f".{end} {j} ({_number(sign)})")
    return _vector(rows)


def _expression(node):
    if node.op == "const":
        return _number(node.args[0])
    operands = [f"v_{a}" for a in node.args]
    if node.op in OPERATORS:
        return f"{operands[0]} {OPERATORS[node.op]} {operands[1]}"
    if node.op == "neg":
        return "-" + operands[0]
    if node.op == "minmod":
        return "strictMinmod " + " ".join(operands)
    raise ValueError(f"Unsupported Lean operation: {node.op}")


def _stage(stage, name, fields, result_fields, n):
    inputs = {i.name for i in stage.inputs}
    outputs = {out.name: out.node for out in stage.outputs}
    used = {a for node in stage.nodes if node.op != "const" for a in node.args}
    used.update(outputs.values())
    bindings = {}
    parameters = []
    for field in fields:
        if field.startswith("scale_"):
            binder = field if field in used else f"_{field}"
            bindings[field] = binder
            parameters.append(f"({binder} : ℝ)")
        else:
            keys = tuple(f"{field}_{k}" for k in range(n))
            binder = field if any(k in used for k in keys) else f"_{field}"
            bindings.update((key, f"{binder} {k}") for k, key in enumerate(keys))
            parameters.append(f"({binder} : Field {n})")
    if inputs != set(bindings) or set(outputs) != {f"{field}_{k}" for field in result_fields for k in range(n)}:
        raise ValueError(f"Unexpected Lean input or output mapping: {stage.name}")
    reads = [f"  let v_{arg.name} : ℝ := {bindings[arg.name]}" for arg in stage.inputs if arg.name in used]
    nodes = [f"  let v_{node.name} : ℝ := {_expression(node)}" for node in stage.nodes]
    res_type = " × ".join(f"Field {n}" for _ in result_fields)
    values = [_vector(f"v_{outputs[f'{f}_{k}']}" for k in range(n)) for f in result_fields]
    result = values[0] if len(values) == 1 else "(" + ", ".join(values) + ")"
    return "\n".join((f"def {name} {' '.join(parameters)} : {res_type} :=", *reads, *nodes, "  " + result))


def _index_simp(n):
    """Normalize finite matrix indices to the same literals as the graph reads."""
    literals = [f"@[local simp] private theorem fin_mk_{i} : (⟨{i}, by decide⟩ : Fin {n}) = {i} := rfl"
                for i in range(n)]
    successors = [f"@[local simp] private theorem fin_succ_{size}_{i} : "
                  f"({i} : Fin {size}).succ = ({i + 1} : Fin {size + 1}) := rfl"
                  for size in range(1, n) for i in range(size)]
    return "\n".join((*literals, *successors))


def _axis_sources(axis, entries, n, d):
    stages = (
        ("reconstruct", ("before", "center", "after"), ("lo", "hi")),
        ("waves", ("left", "right"), ("minus", "plus")),
        ("internal", ("lo", "hi"), ("internal",)),
    )
    rep = axis.representation
    squared = tuple(
        tuple(sum(entries[i][k] * entries[k][j] for k in range(n)) for j in range(n))
        for i in range(n)
    )
    tables = [f"def matrix_{d} : FluxMatrix {n} := {_matrix(entries)}",
              f"private def squared_{d} : FluxMatrix {n} := {_matrix(squared)}",
              f"def rows_{d} : Fin {n} → BlockRow {n} := {_reference_rows(entries)}"]
    for item in ("negative", "stationary", "positive", "encode", "decode"):
        tables.append(f"def {item}_{d} : FluxMatrix {n} := {_matrix(getattr(rep, item))}")
    tables.append(f"def speeds_{d} : Field {n} := {_vector(map(_number, rep.eigenvalues))}")
    definitions = [_stage(axis.stage(stage), f"{stage}_{d}", inputs, outputs, n)
                   for stage, inputs, outputs in stages]
    return "\n\n".join((*tables, *definitions, _axis_proofs(n, d)))


def _axis_proofs(n, d):
    return f"""private theorem squared_{d}_eq : matrix_{d} * matrix_{d} = squared_{d} := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    norm_num (config := {{ decide := true }}) [matrix_{d}, squared_{d}, Matrix.mul_apply, Fin.sum_univ_succ]

theorem cubic_{d} : (matrix_{d} * matrix_{d}) * matrix_{d} = matrix_{d} := by
  rw [squared_{d}_eq]
  ext i j
  fin_cases i <;> fin_cases j <;>
    norm_num (config := {{ decide := true }}) [matrix_{d}, squared_{d}, Matrix.mul_apply, Fin.sum_univ_succ]

theorem projectors_{d} :
    negative_{d} = minusProjection matrix_{d} ∧ stationary_{d} = zeroProjection matrix_{d} ∧
      positive_{d} = plusProjection matrix_{d} := by
  refine ⟨?_, ?_, ?_⟩
  all_goals
    simp only [minusProjection, zeroProjection, plusProjection, squared_{d}_eq]
    ext i j
    fin_cases i <;> fin_cases j <;>
      norm_num (config := {{ decide := true }})
        [matrix_{d}, squared_{d}, negative_{d}, stationary_{d}, positive_{d}, Matrix.one_apply]

theorem basis_{d} :
    decode_{d} * encode_{d} = 1 ∧ encode_{d} * decode_{d} = 1 ∧
      encode_{d} * matrix_{d} = Matrix.diagonal speeds_{d} * encode_{d} := by
  refine ⟨?_, ?_, ?_⟩
  all_goals
    ext i j
    fin_cases i <;> fin_cases j <;>
      norm_num (config := {{ decide := true }}) [encode_{d}, decode_{d}, matrix_{d}, speeds_{d}, Matrix.diagonal,
        Matrix.mul_apply, Matrix.one_apply, Fin.sum_univ_succ]

theorem canonical_rows_{d} : CanonicalRows matrix_{d} rows_{d} := by
  intro i j
  fin_cases i <;> fin_cases j <;> norm_num (config := {{ decide := true }}) [CanonicalRows, rows_{d}, matrix_{d}, Fin.lt_def]

theorem coordinates_{d}_eq :
    encode_{d}.mulVec = blockEncode rows_{d} ∧ decode_{d}.mulVec = blockDecode rows_{d} := by
  constructor <;> funext q k <;> fin_cases k <;>
    norm_num (config := {{ decide := true }}) [encode_{d}, decode_{d}, rows_{d}, blockEncode, blockDecode,
      Matrix.mulVec, dotProduct, Fin.sum_univ_succ]
  all_goals ring

theorem canonical_basis_reconstruct_{d} :
    reconstruct rows_{d} = reconstructInBasis encode_{d} decode_{d} :=
  reconstruct_eq_canonical_basis _ _ _ _ canonical_rows_{d} coordinates_{d}_eq.1 coordinates_{d}_eq.2

theorem reconstruct_{d}_eq : reconstruct_{d} = reconstruct rows_{d} := by
  funext before center after
  apply Prod.ext <;> funext k <;> fin_cases k <;>
    norm_num (config := {{ decide := true }}) [reconstruct_{d}, reconstruct, rows_{d}, blockTrace, pairedTraces, scalarTrace, strict_minmod_eq]
  all_goals rfl

theorem waves_{d}_eq : waves_{d} = waves matrix_{d} := by
  funext left right
  simp only [waves, ← projectors_{d}.1, ← projectors_{d}.2.2]
  apply Prod.ext <;> funext k <;> fin_cases k <;>
    norm_num (config := {{ decide := true }}) [waves_{d}, negative_{d}, positive_{d}, difference,
      Matrix.mulVec, dotProduct, Fin.sum_univ_succ]
  all_goals ring

theorem internal_{d}_eq : internal_{d} = internalChange matrix_{d} := by
  funext lo hi k
  fin_cases k <;>
    norm_num (config := {{ decide := true }}) [internal_{d}, internalChange, matrix_{d}, difference, Matrix.mulVec,
      dotProduct, Fin.sum_univ_succ]

theorem signed_wave_sum_{d} (left right : Field {n}) (k : Fin {n}) :
    (waves_{d} left right).1 k + (waves_{d} left right).2 k =
      matrix_{d}.mulVec (difference right left) k := by
  rw [waves_{d}_eq]
  exact signed_wave_sum _ _ _ _"""


def _step_proofs(n, dimensions):
    assembly = """theorem directional_eq : directional = combine := by
  funext incoming internal outgoing k
  fin_cases k <;> rfl

theorem blend_eq : graph_blend = blend := by
  funext base second k
  fin_cases k <;> rfl"""
    template = """theorem update_eq : graph_euler = {update} := by
  funext {update_vars} k
  fin_cases k <;> rfl

{kernel_proofs}

def euler {grid_binders} {scales} (u : {state}) : {state} :=
  {euler} {kernels} graph_euler {scale_vars} u

def step {grid_binders} {scales} (u : {state}) : {state} :=
  {step} (euler {scale_vars}) graph_blend u

theorem euler_eq {grid_binders} {scales} (u : {state}) :
    euler {scale_vars} u = {euler} {reference_kernels} {update} {scale_vars} u := by
  simp only [euler, {kernel_rw}, update_eq]

theorem second_stage_eq {grid_binders} {scales} (u : {state}) :
    euler {scale_vars} (euler {scale_vars} u) =
      ({euler} {reference_kernels} {update} {scale_vars})
        ({euler} {reference_kernels} {update} {scale_vars} u) := by
  simp only [euler_eq]

theorem step_eq {grid_binders} {scales} (u : {state}) :
    step {scale_vars} u = {step} ({euler} {reference_kernels} {update} {scale_vars}) blend u := by
  have hStage : (euler {scale_vars} : {state} → {state}) =
      {euler} {reference_kernels} {update} {scale_vars} := funext (euler_eq {scale_vars})
  simp only [step, hStage, blend_eq]

theorem euler_sum {grid_binders} {scales} (u : {state}) (k : Fin {n}) :
    {sum} (euler {scale_vars} u) k = {sum} u k := by
  rw [euler_eq]
  exact {sum_euler} {matrix_args} {scale_vars} u k

theorem step_sum {grid_binders} {scales} (u : {state}) (k : Fin {n}) :
    {sum} (step {scale_vars} u) k = {sum} u k := by
  rw [step_eq]
  exact {sum_step} {matrix_args} {scale_vars} u k"""
    axes = AXES[:dimensions]
    kernels = " ".join(f"axis_{d}" for d in axes)
    reference_kernels = " ".join(f"(referenceAxis matrix_{d} rows_{d})" for d in axes)
    kernel_proofs = "\n\n".join(f"""def axis_{d} : AxisKernel {n} := ⟨reconstruct_{d}, waves_{d}, internal_{d}, directional⟩

theorem axis_{d}_eq : axis_{d} = referenceAxis matrix_{d} rows_{d} := by
  rw [axis_{d}, reconstruct_{d}_eq, waves_{d}_eq, internal_{d}_eq, directional_eq]
  rfl""" for d in axes)
    if dimensions == 1:
        data = ("lineUpdate", "base sx dx", "{G : PeriodicGrid}", "(sx : ℝ)", f"Line G {n}", "lineEuler",
                "lineStep", "lineSum", "line_euler_sum", "line_step_sum", "matrix_x rows_x", "sx")
    else:
        data = ("planeUpdate", "base sx dx sy dy", "{Gx Gy : PeriodicGrid}", "(sx sy : ℝ)", f"Plane Gx Gy {n}",
                "planeEuler", "planeStep", "planeSum", "plane_euler_sum", "plane_step_sum",
                "matrix_x matrix_y rows_x rows_y", "sx sy")
    keys = ("update", "update_vars", "grid_binders", "scales", "state", "euler", "step", "sum", "sum_euler",
            "sum_step", "matrix_args", "scale_vars")
    return assembly + "\n\n" + template.format(**dict(zip(keys, data, strict=True)),
        n=n, kernel_proofs=kernel_proofs, kernels=kernels, reference_kernels=reference_kernels,
        kernel_rw=", ".join(f"axis_{d}_eq" for d in axes))


def theorem_names(dimensions):
    """List the fully qualified assertions required from a built instance."""
    if dimensions not in (1, 2):
        raise ValueError("Expected one or two matrix-wave directions")
    axes = AXES[:dimensions]
    names = [name for d in axes for name in (f"cubic_{d}", f"projectors_{d}", f"basis_{d}",
             f"canonical_rows_{d}", f"coordinates_{d}_eq", f"canonical_basis_reconstruct_{d}",
             f"reconstruct_{d}_eq", f"waves_{d}_eq", f"internal_{d}_eq", f"signed_wave_sum_{d}")]
    names.extend(("directional_eq", "blend_eq", "update_eq"))
    names.extend(f"axis_{d}_eq" for d in axes)
    names.extend(("euler_eq", "second_stage_eq", "step_eq", "euler_sum", "step_sum"))
    return tuple(f"{NAMESPACE}.{name}" for name in names)


def render(graph):
    """Return an instance, including proofs of its actual emitted graph terms."""
    validate(graph)
    n, dimensions = graph.spec.components, graph.spec.dimensions
    profiles = [_axis_sources(axis, matrix, n, d)
                for axis, matrix, d in zip(graph.axes, graph.spec.matrices, AXES[:dimensions], strict=True)]
    euler_fields = ("base", "scale_x", "change_x") + (("scale_y", "change_y") if dimensions == 2 else ())
    common = (
        _stage(graph.stage("directional"), "directional", ("incoming", "internal", "outgoing"), ("change",), n),
        _stage(graph.stage("euler"), "graph_euler", euler_fields, ("out",), n),
        _stage(graph.stage("blend"), "graph_blend", ("base", "second"), ("out",), n),
    )
    body = "\n\n".join((PREFIX, _index_simp(n), *profiles, *common, _step_proofs(n, dimensions)))
    names = theorem_names(dimensions)
    emitted = tuple(f"{NAMESPACE}.{name}" for name in re.findall(r"(?m)^theorem (\w+)", body))
    if names != emitted:
        raise ValueError("Generated Lean theorem inventory differs from the instance contract")
    audited = "\n".join(f"  {name}" for name in names)
    reported = "\n".join(f"#print axioms {name}" for name in names)
    return f"{body}\n\naudit_axioms {len(names)} :\n{audited}\n\n{reported}\n\nend\nend {NAMESPACE}\n"


def _lean_check(source):
    with TemporaryDirectory(prefix="ck-linear-wave-real-") as folder:
        file = Path(folder) / "Instance.lean"
        file.write_text(source, encoding="utf-8")
        return subprocess.run(["lake", "env", "lean", "-DwarningAsError=true", str(file)], cwd=ROOT,
                              capture_output=True, text=True)


def check(graph):
    """Run Lean against the generated instance with warnings fatal."""
    source = render(graph)
    result = _lean_check(source)
    if result.returncode:
        raise ValueError(result.stdout + result.stderr)


def check_calibration():
    """Check synthetic signed-pair, stationary and size cases plus live mutations."""
    pairs = parse_spec('{"version":1,"matrices":[[[0,-1],[-1,0]]]}')
    plane = parse_spec('{"version":1,"matrices":[[[0,-1],[-1,0]],[[0,-1],[-1,0]]]}')
    different_axes = parse_spec('{"version":1,"matrices":[[[0,-1],[-1,0]],[[0,1],[1,0]]]}')
    repeated = parse_spec('{"version":1,"matrices":[[[1,0],[0,1]]]}')
    stationary = parse_spec('{"version":1,"matrices":'
                            '[[[1,0,0],[0,-1,0],[0,0,0]],[[1,0,0],[0,-1,0],[0,0,0]]]}')
    # Separate synthetic size-bound probe with permuted pairs and noncommuting axes.
    maximum = parse_spec('{"version":1,"matrices":['
                         '[[0,-1,0,0,0,0],[-1,0,0,0,0,0],[0,0,1,0,0,0],'
                         ' [0,0,0,0,0,0],[0,0,0,0,0,1],[0,0,0,0,1,0]],'
                         '[[0,0,1,0,0,0],[0,0,0,0,0,0],[1,0,0,0,0,0],'
                         ' [0,0,0,0,-1,0],[0,0,0,-1,0,0],[0,0,0,0,0,-1]]]}')
    pair_graph = synthesize(pairs)
    repeated_graph = synthesize(repeated)
    singletons = (parse_spec(f'{{"version":1,"matrices":[[[{speed}]]]}}') for speed in (-1, 0, 1))
    different_graph = synthesize(different_axes)
    graphs = (pair_graph, synthesize(plane), different_graph, repeated_graph, synthesize(stationary),
              *map(synthesize, singletons), synthesize(maximum))
    for graph in graphs:
        check(graph)
    tests = (("sign", pair_graph, "waves_x_eq"), ("internal", pair_graph, "internal_x_eq"),
             ("direction", different_graph, "waves_x_eq"), ("mixed", repeated_graph, "reconstruct_x_eq"))
    for kind, graph, target in tests:
        source = render(mutate_graph(graph, kind))
        start = source[:source.index(f"theorem {target}")].count("\n") + 1
        end = source.index("\ntheorem ", source.index(f"theorem {target}"))
        end_line = source[:end].count("\n") + 2
        result = _lean_check(source)
        text = result.stdout + result.stderr
        errors = re.findall(r"Instance\.lean:(\d+):\d+: error: (?:unsolved goals|Tactic `rfl` failed)", text)
        if result.returncode == 0 or not any(start <= int(line) < end_line for line in errors):
            raise ValueError(f"Lean did not reject {kind} at {target}\n{text}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spec", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--check", action="store_true", help="verify Lean and existing output bytes if supplied")
    parser.add_argument("--calibrate", action="store_true")
    args = parser.parse_args()
    if args.spec is not None:
        if args.output is None and not args.check:
            parser.error("--spec requires --output or --check")
        graph = synthesize(load_spec(args.spec))
        source = render(graph).encode()
        if args.check:
            if args.output and args.output.read_bytes() != source:
                parser.error(f"{args.output.name} differs from regenerated source")
            check(graph)
        else:
            args.output.write_bytes(source)
    elif args.output or args.check or not args.calibrate:
        parser.error("specify --spec or --calibrate")
    if args.calibrate:
        check_calibration()


if __name__ == "__main__":
    main()
