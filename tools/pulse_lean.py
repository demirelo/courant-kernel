#!/usr/bin/env python3
"""Emit the real and binary64 versions of the typed pulse graph."""

from __future__ import annotations

import argparse
from dataclasses import replace
from fractions import Fraction
from hashlib import sha256
import math
from pathlib import Path
import re
import shlex
import struct
import subprocess
from time import perf_counter

import pulse_graph


ROOT = Path(__file__).resolve().parents[1]
THEOREMS = ("advance_eq_limitedWave", "iterate_mass", "iterate_step_tvd", "iterate_tvd")
CK_AXIOMS = frozenset(("propext", "Classical.choice", "Quot.sound"))
LEAN_FLAGS = ("-DwarningAsError=true",)
BACKEND_FLAGS = ("-O3", "-fno-fast-math", "-ffp-contract=off")
UNSAFE_FP = frozenset(("-cl-fast-relaxed-math", "-fapprox-func", "-fassociative-math",
                       "-ffast-math", "-ffinite-math-only", "-fno-honor-infinities", "-fno-honor-nans",
                       "-fno-signed-zeros", "-freciprocal-math", "-funsafe-math-optimizations",
                       "-ffp-contract=fast", "-ffp-contract=on",
                       "-menable-no-infs", "-menable-no-nans", "-menable-unsafe-fp-math"))
PLAN_FIELDS = ("steps", "dx", "dt", "scale", "c", "predictor", "positive_speed", "negative_speed")
PLAN = ("schedule", "step_plan", "retry_plan", "finish_plan")
SPATIAL = ("reconstruct", "waves", "update")
OPERATORS = {"add": "+", "sub": "-", "mul": "*", "div": "/", "lt": "<", "gt": ">"}
CONSTANTS = {"0": (0, "0"), "1": (0x3FF0000000000000, "1"), "1/2": (0x3FE0000000000000, "1 / 2")}


def _tuple(items):
    return items[0] if len(items) == 1 else "(" + ", ".join(items) + ")"


def _type(kind, real):
    return ({"scalar": "ℝ", "bool": "Prop", "index": "ℕ"} if real else
            {"scalar": "Float", "bool": "Bool", "index": "Nat"})[kind]


def _expression(node, real):
    op = node.op
    if op == "const":
        bits, rational = CONSTANTS[node.args[0]]
        return rational if real else f"Float.ofBits {bits}"
    args = [f"v_{name}" for name in node.args]
    if op in OPERATORS:
        term = f"{args[0]} {OPERATORS[op]} {args[1]}"
        return f"decide ({term})" if node.type == "bool" and not real else term
    functions = ({"abs": "abs", "fmin": "min", "fmax": "max"} if real else
                 {"abs": "Float.abs", "ceil": "Float.ceil", "fmin": "floatMin", "fmax": "floatMax"})
    if op in functions:
        return " ".join((functions[op], *args))
    if op == "select":
        return f"if {args[0]} then {args[1]} else {args[2]}"
    if op == "index_to_scalar" and not real:
        return f"{args[0]}.toUInt64.toFloat"
    raise ValueError(f"Unsupported Lean graph node: {op}")


def _read(read, real):
    field = f"f_{read.field}"
    if real:
        index = {-1: "(i - 1)", 0: "i", 1: "(i + 1)"}[read.offset]
        return f"{field} {index}"
    return f"{field}[periodicIndex n i ({read.offset})]!"


class Stage:
    """Lower one validated graph stage and its arguments."""

    def __init__(self, stage, real, given=()):
        self.stage = stage
        self.real = real
        definitions = {node.name: node for node in stage.nodes}
        self.types = {item.name: item.type for item in (*stage.inputs, *stage.nodes)}
        live = set()

        def visit(name):
            if name not in live:
                live.add(name)
                if name in definitions and name not in given and definitions[name].op != "const":
                    for arg in definitions[name].args:
                        visit(arg)

        for output in stage.outputs:
            visit(output.node)
        self.inputs = [item for item in stage.inputs if item.name in live]
        self.nodes = [node for node in stage.nodes if node.name in live and node.name not in given]
        self.parameters = [item.name for item in self.inputs if item.read is None] + list(given)
        self.fields = list(dict.fromkeys(item.read.field for item in self.inputs if item.read is not None))
        self.name = f"graph_{stage.name}"
        if not given and len(self.inputs) + len(self.nodes) != len(self.types):
            raise ValueError(f"Unused nodes in pulse graph stage {stage.name}")

    def definition(self):
        params = [f"(v_{name} : {_type(self.types[name], self.real)})" for name in self.parameters]
        if self.fields:
            params = (["{G : PeriodicGrid}"] if self.real else ["(n : Nat)"]) + params
            params.extend(f"(f_{field} : {'State G' if self.real else 'Array Float'})" for field in self.fields)
            params.append("(i : Cell G)" if self.real else "(i : Nat)")
        result_type = " × ".join(_type(self.types[out.node], self.real) for out in self.stage.outputs)
        lines = [f"private def {self.name} {' '.join(params)} : {result_type} :="]
        lines.extend(f"  let v_{item.name} := {_read(item.read, self.real)}"
                     for item in self.inputs if item.read is not None)
        lines.extend(f"  let v_{node.name} : {_type(node.type, self.real)} := {_expression(node, self.real)}"
                     for node in self.nodes)
        lines.append("  " + _tuple([f"v_{out.node}" for out in self.stage.outputs]))
        return "\n".join(lines)

    def call(self, inputs, *, cell=None):
        args = ["n"] if self.fields and not self.real else []
        args.extend(inputs[name] for name in (*self.parameters, *self.fields))
        if self.fields and cell is not None:
            args.append(cell)
        return " ".join((self.name, *args))

    def bind(self, inputs):
        return f"let {_tuple([out.name for out in self.stage.outputs])} := {self.call(inputs)}"


def _validate(graph):
    pulse_graph.validate(graph)
    layout = {
        "schedule": ("dx", "steps"),
        "step_plan": ("dt", "scale", "c"),
        "retry_plan": ("retry", "incremented_steps"),
        "finish_plan": ("predictor", "positive_speed", "negative_speed"),
        "reconstruct": ("left", "right"),
        "waves": ("left_wave", "right_wave"),
        "update": ("next",),
    }
    seen = {stage.name: tuple(out.name for out in stage.outputs) for stage in graph.stages}
    if seen != layout:
        raise ValueError("Unsupported pulse graph stage or output layout")


def _float_spatial(recon, waves, update):
    rec = recon.call({"predictor": "predictor", "q": "q"}, cell="i")
    wav = waves.call({"negative_speed": "negativeSpeed", "positive_speed": "positiveSpeed",
                      "left": "left", "right": "right"}, cell="i")
    out = update.call({"velocity": "velocity", "scale": "scale", "q": "q", "left": "left", "right": "right",
                       "left_wave": "leftWave", "right_wave": "rightWave"}, cell="i")
    return f"""private def advance (n : Nat) (velocity scale predictor negativeSpeed positiveSpeed : Float)
    (q : Array Float) : Array Float := Id.run do
  let mut left := Array.emptyWithCapacity n
  let mut right := Array.emptyWithCapacity n
  for i in [:n] do
    let (l, r) := {rec}
    left := left.push l
    right := right.push r
  let mut leftWave := Array.emptyWithCapacity n
  let mut rightWave := Array.emptyWithCapacity n
  for i in [:n] do
    let (l, r) := {wav}
    leftWave := leftWave.push l
    rightWave := rightWave.push r
  let mut next := Array.emptyWithCapacity n
  for i in [:n] do
    next := next.push ({out})
  return next"""


def _float_plan(schedule, plan, retry, finish):
    inputs = {"n": "n", "velocity": "velocity", "final_time": "finalTime", "target_cfl": "target"}
    step_inputs = {**inputs, "dx": "dx", "steps": "steps"}
    cap = 0x4340000000000000  # 2^53
    return f"""private def makePlan (n : Nat) (velocity finalTime target : Float) : IO Plan := do
  let cap := Float.ofBits {cap}
  unless 3 ≤ n && n ≤ {pulse_graph.MAX_COUNT} && velocity.isFinite && finalTime.isFinite &&
      target.isFinite && 0.0 < finalTime && 0.0 < target && target < 1.0 do
    throw (IO.userError "Invalid pulse plan inputs")
  {schedule.bind(inputs)}
  unless dx.isFinite && 0.0 < dx && steps.isFinite && 1.0 ≤ steps && steps ≤ cap do
    throw (IO.userError "Invalid spacing or step count")
  {plan.bind(step_inputs)}
  {retry.bind({"steps": "steps", "c": "c"})}
  let (steps, dt, scale, c) ←
    if retry then do
      unless steps < cap do
        throw (IO.userError "Rounded CFL overshoot at step cap")
      {plan.bind({**step_inputs, "steps": "incremented_steps"})}
      pure (incremented_steps, dt, scale, c)
    else pure (steps, dt, scale, c)
  unless steps.isFinite && 1.0 ≤ steps && steps ≤ cap && steps == Float.floor steps &&
      dt.isFinite && 0.0 < dt && scale.isFinite && 0.0 < scale && c.isFinite && 0.0 ≤ c && c ≤ 1.0 do
    throw (IO.userError "Invalid pulse step")
  unless dyadicProductLe velocity dt dx && dyadicProductLe velocity scale 1.0 do
    throw (IO.userError "Exact dyadic CFL bound exceeded")
  {finish.bind({"c": "c", "velocity": "velocity"})}
  return ⟨steps.toUInt64.toNat, dx, dt, scale, c, predictor, positive_speed, negative_speed⟩"""


FLOAT_PREFIX = """import Init

-- Generated by tools/pulse_lean.py from the typed pulse graph.
namespace PulseFloat

-- Match C fmin/fmax on finite operands, including the sign rule at zero.
private def floatMin (a b : Float) : Float :=
  if a < b then a else if b < a then b else Float.ofBits (a.toBits ||| b.toBits)

private def floatMax (a b : Float) : Float :=
  if a > b then a else if b > a then b else Float.ofBits (a.toBits &&& b.toBits)

private def periodicIndex (n i : Nat) (offset : Int) : Nat :=
  ((Int.ofNat i + offset) % Int.ofNat n).toNat

-- Magnitude = significand × 2^exponent for each finite stored binary64 value.
private def dyadicMagnitude (value : Float) : Nat × Int :=
  let bits := value.toBits.toNat
  let exponent := (bits / 4503599627370496) % 2048
  let significand := bits % 4503599627370496
  if exponent == 0 then (significand, -1074)
  else (significand + 4503599627370496, (exponent : Int) - 1075)

private def dyadicProductLe (a b c : Float) : Bool :=
  let (sa, ea) := dyadicMagnitude a
  let (sb, eb) := dyadicMagnitude b
  let (sc, ec) := dyadicMagnitude c
  let adjust := ea + eb - ec
  if adjust ≥ 0 then decide ((sa * sb) <<< adjust.toNat ≤ sc)
  else decide (sa * sb ≤ sc <<< (-adjust).toNat)

private structure Plan where
  steps : Nat
  dx : Float
  dt : Float
  scale : Float
  c : Float
  predictor : Float
  positiveSpeed : Float
  negativeSpeed : Float"""

FLOAT_DRIVER = """private def parseBits (token : String) : IO Float := do
  let some value := token.toNat? | throw (IO.userError "Invalid binary64 bits")
  unless value < 18446744073709551616 do
    throw (IO.userError "binary64 bits out of range")
  let result := Float.ofBits value.toUInt64
  unless result.isFinite do
    throw (IO.userError "Nonfinite binary64 input")
  return result

private def fieldString (field : Array Float) : String :=
  String.intercalate " " (field.toList.map fun x => toString x.toBits.toNat)

private def replay (line : String) (output : IO.FS.Stream) : IO Unit := do
  let nText :: velocityBits :: timeBits :: targetBits :: field := line.splitOn " "
    | throw (IO.userError "Incomplete pulse replay case")
  let some n := nText.toNat? | throw (IO.userError "Invalid cell count")
  let velocity ← parseBits velocityBits
  let finalTime ← parseBits timeBits
  let target ← parseBits targetBits
  unless field.length == n do
    throw (IO.userError "Incorrect pulse field length")
  let plan ← makePlan n velocity finalTime target
  let mut q := (← field.mapM parseBits).toArray
  output.putStrLn (s!"plan {plan.steps} " ++ fieldString
    #[plan.dx, plan.dt, plan.scale, plan.c, plan.predictor, plan.positiveSpeed, plan.negativeSpeed])
  output.putStrLn ("field 0 " ++ fieldString q)
  for k in [:plan.steps] do
    q := advance n velocity plan.scale plan.predictor plan.negativeSpeed plan.positiveSpeed q
    unless q.all Float.isFinite do
      throw (IO.userError "Nonfinite pulse field")
    output.putStrLn (s!"field {k + 1} " ++ fieldString q)

def run : IO Unit := do
  let stdin ← IO.getStdin
  let stdout ← IO.getStdout
  repeat
    let line ← stdin.getLine
    if line.isEmpty then break
    replay line.trimAscii.toString stdout

end PulseFloat

def main : IO Unit := PulseFloat.run
"""


def render_float(graph):
    _validate(graph)
    stages = [Stage(graph.stage(name), False) for name in (*PLAN, *SPATIAL)]
    return "\n\n".join((FLOAT_PREFIX, *(stage.definition() for stage in stages),
                       _float_plan(*stages[:4]), _float_spatial(*stages[4:]), FLOAT_DRIVER))


REAL_PREFIX = """import CourantKernel.LimitedWave

/-! Generated by tools/pulse_lean.py from the typed pulse graph. -/
namespace CourantKernel.Pulse
open PeriodicGrid
open scoped Classical
noncomputable section
"""

REAL_PROOF = """private theorem select_lt (x y : ℝ) :
    (if x < y then x else y) = min x y := by
  by_cases h : x < y
  · rw [if_pos h, min_eq_left h.le]
  · rw [if_neg h, min_eq_right (le_of_not_gt h)]

private theorem select_gt (x y : ℝ) :
    (if x > y then x else y) = max x y := by
  by_cases h : x > y
  · rw [if_pos h, max_eq_left h.le]
  · rw [if_neg h, max_eq_right (le_of_not_gt h)]

private theorem reconstruct_eq {G : PeriodicGrid} (p : ℝ) (u : State G) (i : Cell G) :
    graph_reconstruct p u i =
      (u i - (1 / 2 * p) * Minmod.slope u i, u i + (1 / 2 * p) * Minmod.slope u i) := by
  simp only [graph_reconstruct, select_lt, select_gt, Minmod.slope,
    Lanyon.LinearAdvection1D.minmod]
  rw [max_comm 0, min_comm 0]

theorem advance_eq_limitedWave {G : PeriodicGrid} (a dt dx : ℝ) :
    advance (G := G) a dt dx = LimitedWave.advance a dt dx := by
  funext u i
  simp only [advance, graph_step_plan, graph_finish_plan, graph_waves, graph_update, reconstruct_eq,
    LimitedWave.advance, LimitedWave.half, WaveFV.positive, WaveFV.negative,
    SignedUpwind.courant, sub_add_cancel]
  ring

/-- Apply the emitted update at a fixed real time step. -/
def iterate {G : PeriodicGrid} (a dt dx : ℝ) : ℕ → State G → State G
  | 0, u => u
  | k + 1, u => advance a dt dx (iterate a dt dx k u)

theorem iterate_mass {G : PeriodicGrid} (a dt dx : ℝ) (k : ℕ) (u : State G) :
    GridOperator.mass (iterate a dt dx k u) = GridOperator.mass u := by
  induction k with
  | zero => rfl
  | succ k ih =>
      rw [iterate, advance_eq_limitedWave]
      exact (LimitedWave.mass a dt dx _).trans ih

theorem iterate_step_tvd {G : PeriodicGrid} (a dt dx : ℝ) (h : SignedUpwind.CFL a dt dx)
    (k : ℕ) (u : State G) :
    totalVariation (iterate a dt dx (k + 1) u) ≤ totalVariation (iterate a dt dx k u) := by
  rw [iterate, advance_eq_limitedWave]
  exact LimitedWave.tvd a dt dx h _

theorem iterate_tvd {G : PeriodicGrid} (a dt dx : ℝ) (h : SignedUpwind.CFL a dt dx)
    (k : ℕ) (u : State G) :
    totalVariation (iterate a dt dx k u) ≤ totalVariation u := by
  induction k with
  | zero => exact le_rfl
  | succ k ih => exact (iterate_step_tvd a dt dx h k u).trans ih

end
end CourantKernel.Pulse
"""


def _real_advance(plan, finish, recon, waves, update, dt_node):
    rec = recon.call({"predictor": "predictor", "q": "u"})
    wav = waves.call({"negative_speed": "negative_speed", "positive_speed": "positive_speed",
                      "left": "left", "right": "right"})
    out = update.call({"velocity": "a", "scale": "scale", "q": "u", "left": "left", "right": "right",
                       "left_wave": "leftWave", "right_wave": "rightWave"}, cell="i")
    return f"""-- The real model receives the step and spacing directly.
def advance {{G : PeriodicGrid}} (a dt dx : ℝ) (u : State G) (i : Cell G) : ℝ :=
  {plan.bind({"dx": "dx", "velocity": "a", dt_node: "dt"})}
  {finish.bind({"c": "c", "velocity": "a"})}
  let traces := {rec}
  let left := fun j => (traces j).1
  let right := fun j => (traces j).2
  let fluctuations := {wav}
  let leftWave := fun j => (fluctuations j).1
  let rightWave := fun j => (fluctuations j).2
  {out}"""


def render_real(graph):
    _validate(graph)
    plan = graph.stage("step_plan")
    dt_node = plan.outputs[0].node
    # The real step is an input, so this specialization returns only the derived scalars.
    stages = [Stage(replace(plan, outputs=plan.outputs[1:]), True, given=(dt_node,)),
              *(Stage(graph.stage(name), True) for name in ("finish_plan", *SPATIAL))]
    return "\n\n".join((REAL_PREFIX.rstrip(), *(item.definition() for item in stages),
                       _real_advance(*stages, dt_node), REAL_PROOF))


def _digest(data):
    return sha256(data).hexdigest()


def _run(command, root, *, data=None):
    result = subprocess.run(command, cwd=root, input=data, capture_output=True)
    if result.returncode:
        details = (result.stdout + result.stderr).decode(errors="replace").strip()
        raise ValueError(f"{Path(command[0]).name} failed ({result.returncode})\n{details}")
    return result.stdout


def _version(tool, root):
    lines = _run(["lake", "env", tool, "--version"], root).decode().splitlines()
    return "\n".join(line for line in lines if line.startswith(("Lean ", "clang version ", "Target:")))


def _cc1_action(args, root):
    result = subprocess.run(["lake", "env", "leanc", "-###", *args], cwd=root, text=True,
                            capture_output=True, check=True)
    commands = [shlex.split(line) for line in result.stderr.splitlines() if '"-cc1"' in line]
    if len(commands) != 1 or "-ffp-contract=off" not in commands[0] or UNSAFE_FP.intersection(commands[0]):
        raise ValueError("Lean C backend did not select one strict Clang compile action")
    command = commands[0]
    for flag in command:
        if flag.startswith(("-fdenormal-fp-math=", "-fdenormal-fp-math-f32=")) and flag.split("=")[1] not in (
            "ieee", "ieee,ieee"
        ):
            raise ValueError("Lean C backend did not preserve IEEE subnormal arithmetic")
    if "-triple" not in command:
        raise ValueError("Lean C backend did not report the Clang target")
    return {"triple": command[command.index("-triple") + 1],
            "fp_flags": [flag for flag in command if flag.startswith(("-ffp-", "-fno-rounding", "-fexcess-"))]}


def check_real(graph, scratch, *, root=ROOT):
    """Write Pulse.lean and check its actual definitions and standard CK axiom allowlist."""
    scratch = Path(scratch).resolve()
    scratch.mkdir(parents=True, exist_ok=True)
    start = perf_counter()
    source = render_real(graph)
    path = scratch / "Pulse.lean"
    path.write_text(source, encoding="utf-8")
    emit_seconds = perf_counter() - start
    evidence = check_real_file(path, root=root)
    return {**evidence, "emit_seconds": emit_seconds}


def check_real_file(path, *, root=ROOT):
    """Check a generated or locally mutated Lean real source without changing it."""
    path = Path(path).resolve()
    source = path.read_text(encoding="utf-8")
    from check_axiom_manifest import _strip_comments

    if re.search(r"\b(?:axiom|sorry|admit|native_decide|implemented_by|extern)\b", _strip_comments(source)):
        raise ValueError("Forbidden proof or execution escape in Pulse.lean")
    audit = path.with_name("PulseAudit.lean")
    if path == audit:
        raise ValueError("PulseAudit.lean is reserved for the generated axiom audit")
    names = [f"CourantKernel.Pulse.{name}" for name in THEOREMS]
    audit.write_text(source + "\n" + "\n".join(f"#print axioms {name}" for name in names) + "\n", encoding="utf-8")
    start = perf_counter()
    output = _run(["lake", "env", "lean", *LEAN_FLAGS, str(audit)], root).decode().splitlines()
    check_seconds = perf_counter() - start
    observed = {}
    for line in output:
        match = re.fullmatch(r"'([^']+)' depends on axioms: \[(.*)\]", line)
        if match and match[1] in names:
            axioms = match[2].split(", ") if match[2] else []
            if match[1] in observed or not set(axioms) <= CK_AXIOMS:
                raise ValueError(f"Unexpected axioms for {match[1]}: {axioms}")
            observed[match[1]] = axioms
        elif line in [f"'{name}' does not depend on any axioms" for name in names]:
            observed[line.split("'")[1]] = []
        else:
            raise ValueError(f"Unexpected Lean audit output: {line}")
    if set(names) != set(observed):
        raise ValueError("Incomplete Lean pulse axiom audit")
    return {"lean_version": _version("lean", root), "lean_flags": list(LEAN_FLAGS), "axioms": observed,
            "source_sha256": _digest(path.read_bytes()), "check_seconds": check_seconds}


def float_bits(value):
    return int.from_bytes(struct.pack(">d", value), "big")


def bits_float(bits):
    return struct.unpack(">d", bits.to_bytes(8, "big"))[0]


def _case(case):
    n = case["n"]
    if type(n) is not int or not 3 <= n <= pulse_graph.MAX_COUNT:
        raise ValueError("Invalid pulse case cell count")
    values = tuple(float(case[key]) for key in ("velocity", "final_time", "target_cfl"))
    velocity, final_time, target = values
    initial = tuple(float(value) for value in case["initial"])
    if not all(map(math.isfinite, (*values, *initial))) or not 0 < target < 1 or not final_time > 0:
        raise ValueError("Invalid pulse replay parameters or initial field")
    if n != len(initial):
        raise ValueError("Pulse case field length must equal n")
    return n, velocity, final_time, target, initial


def _read_results(data, cases):
    lines = iter(data.decode("ascii").splitlines())
    results = []
    for n, velocity, _, _, initial in cases:
        plan_line = next(lines, "").split()
        if len(plan_line) != 1 + len(PLAN_FIELDS) or plan_line[0] != "plan":
            raise ValueError("Missing or invalid Lean Float plan")
        plan = dict(zip(PLAN_FIELDS, map(int, plan_line[1:])))
        steps = plan["steps"]
        if not 1 <= steps <= pulse_graph.MAX_COUNT:
            raise ValueError("Invalid Lean Float step count")
        if not all(0 <= plan[key] < 2**64 and math.isfinite(bits_float(plan[key])) for key in PLAN_FIELDS[1:]):
            raise ValueError("Invalid Lean Float stored plan bits")
        dx, dt, scale = (Fraction(bits_float(plan[key])) for key in ("dx", "dt", "scale"))
        speed = abs(Fraction(velocity))
        if speed * dt > dx or speed * scale > 1:
            raise ValueError("Lean Float plan exceeds exact dyadic CFL guard")
        fields = []
        for k in range(steps + 1):
            frame = next(lines, "").split()
            if len(frame) != n + 2 or frame[:2] != ["field", str(k)]:
                raise ValueError(f"Missing or invalid Lean Float field at step {k}")
            bits = tuple(map(int, frame[2:]))
            if not all(0 <= word < 2**64 and math.isfinite(bits_float(word)) for word in bits):
                raise ValueError(f"Nonfinite Lean Float field at step {k}")
            fields.append(bits)
        if fields[0] != tuple(map(float_bits, initial)):
            raise ValueError("Lean Float replay changed initial field bits")
        results.append((plan, fields))
    if next(lines, None) is not None:
        raise ValueError("Unexpected additional Lean Float replay data")
    return results


def replay_float_batch(graph, scratch, cases, *, root=ROOT):
    """Build one fresh strict Lean Float executable and replay all requested cases."""
    cases = [_case(case) for case in cases]
    if not cases:
        raise ValueError("At least one pulse case is required")
    scratch = Path(scratch).resolve()
    scratch.mkdir(parents=True, exist_ok=True)
    source = scratch / "PulseFloat.lean"
    backend = scratch / "PulseFloat.c"
    binary = scratch / "PulseFloat"
    start = perf_counter()
    source.write_text(render_float(graph), encoding="utf-8")
    emit_seconds = perf_counter() - start
    start = perf_counter()
    _run(["lake", "env", "lean", *LEAN_FLAGS, f"--root={scratch}", "-c", str(backend), str(source)], root)
    check_seconds = perf_counter() - start
    compiler_args = [*BACKEND_FLAGS, "-o", str(binary), str(backend)]
    action = _cc1_action(compiler_args, root)
    start = perf_counter()
    _run(["lake", "env", "leanc", *compiler_args], root)
    compile_seconds = perf_counter() - start
    rows = [" ".join(map(str, (n, *map(float_bits, (velocity, time, target, *initial)))))
            for n, velocity, time, target, initial in cases]
    payload = ("\n".join(rows) + "\n").encode("ascii")
    start = perf_counter()
    output = _run([str(binary)], root, data=payload)
    execute_seconds = perf_counter() - start
    results = _read_results(output, cases)
    evidence = {
        "lean_version": _version("lean", root), "leanc_version": _version("leanc", root),
        "lean_flags": list(LEAN_FLAGS), "backend_flags": list(BACKEND_FLAGS), "cc1": action,
        "source_sha256": _digest(source.read_bytes()), "backend_source_sha256": _digest(backend.read_bytes()),
        "binary_sha256": _digest(binary.read_bytes()), "input_sha256": _digest(payload),
        "output_sha256": _digest(output), "emit_seconds": emit_seconds, "check_seconds": check_seconds,
        "compile_seconds": compile_seconds, "execute_seconds": execute_seconds,
    }
    return results, evidence


def replay_float(graph, scratch, *, n, velocity, final_time, target_cfl, initial, root=ROOT):
    case = dict(n=n, velocity=velocity, final_time=final_time, target_cfl=target_cfl, initial=initial)
    results, _ = replay_float_batch(graph, scratch, (case,), root=root)
    return results[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Check exact regeneration of CourantKernel/Pulse.lean")
    parser.add_argument("--real", type=Path, help="Write the generated real source")
    parser.add_argument("--float", dest="float_path", type=Path, help="Write the generated Float source")
    args = parser.parse_args()
    graph = pulse_graph.default_graph()
    if args.real:
        args.real.write_text(render_real(graph), encoding="utf-8")
    if args.float_path:
        args.float_path.write_text(render_float(graph), encoding="utf-8")
    if args.check and (ROOT / "CourantKernel/Pulse.lean").read_text(encoding="utf-8") != render_real(graph):
        parser.error("CourantKernel/Pulse.lean differs from the generated source")
    if not (args.check or args.real or args.float_path):
        parser.error("Select --check, --real or --float")


if __name__ == "__main__":
    main()
