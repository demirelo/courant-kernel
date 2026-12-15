"""Resolve an exact pulse problem to a typed periodic advection graph."""

from dataclasses import asdict, dataclass
from decimal import Decimal
from fractions import Fraction
import json
import math
from pathlib import Path
import re
import struct


DEFAULTS = {"equation": "linear_advection", "method": "minmod_predictor",
            "boundary": "periodic", "domain": ["0", "1"]}
MAX_COUNT = 2 ** 53
PLAN_SIZE = struct.calcsize("P")
_NUMBER = re.compile(r"[+-]?(?:[0-9]+/[1-9][0-9]*|(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[Ee][+-]?[0-9]+)?)")
_IDENTIFIER = re.compile(r"[a-z][a-z0-9_]*")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def canonical_bytes(value):
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode("ascii")


def _rational(value, name):
    if type(value) in (int, Decimal):
        value = str(value)
    require(type(value) is str and _NUMBER.fullmatch(value) is not None, f"Expected exact rational {name}")
    # Bound the input expression before converting a decimal exponent to an integer.
    require(len(value) <= 2048, f"Rational text is too long for {name}")
    if "/" not in value and "e" in value.lower():
        require(abs(int(value.lower().split("e")[1])) <= 4096, f"Decimal exponent is too large for {name}")
    return Fraction(value)


def _binary64(value, name):
    try:
        stored = float(value)
    except OverflowError as error:
        raise ValueError(f"{name} exceeds binary64 range") from error
    require(math.isfinite(stored) and (stored != 0 or value == 0),
            f"{name} is outside finite nonzero binary64 range")
    return stored


def _fields(mapping, required, optional, name):
    require(isinstance(mapping, dict), f"Expected an object for {name}")
    require(not (mapping.keys() - required - optional), f"Unknown fields for {name}: {sorted(mapping.keys() - required - optional)}")
    require(required <= mapping.keys(), f"Missing fields for {name}: {sorted(required - mapping.keys())}")


def _unique_pairs(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, f"Duplicate key: {key}")
        result[key] = value
    return result


def _reject_nonfinite(token):
    raise ValueError(f"Nonfinite JSON number: {token}")


@dataclass(frozen=True)
class Pulse:
    left: Fraction
    right: Fraction
    height: Fraction

    def intervals(self):
        if self.left < self.right:
            return ((self.left, self.right),)
        return ((self.left, Fraction(1)), (Fraction(0), self.right))


@dataclass(frozen=True)
class Problem:
    cells: int
    velocity: Fraction
    final_time: Fraction
    target_cfl: Fraction
    initial: Pulse

    def config(self):
        require(type(self.cells) is int and 3 <= self.cells <= MAX_COUNT
                and self.cells <= ((1 << (8 * PLAN_SIZE)) - 1 - 256) // (6 * 8),
                "Cell count exceeds the safe wave1 allocation range")
        require(self.final_time > 0 and 0 < self.target_cfl < 1, "Require positive time and target CFL in (0,1)")
        a = _binary64(self.velocity, "velocity")
        time = _binary64(self.final_time, "final_time")
        target = _binary64(self.target_cfl, "target_cfl")
        require(time > 0 and 0 < target < 1, "Stored time or target CFL is outside its domain")
        return self.cells, 1.0, a, time, target

    def _initial_average(self, i):
        n = self.cells
        left, right = Fraction(i, n), Fraction(i + 1, n)
        width = sum(max(Fraction(0), min(right, b) - max(left, a)) for a, b in self.initial.intervals())
        return _binary64(n * width * self.initial.height, "initial cell average")

    def initial_values(self):
        return tuple(self._initial_average(i) for i in range(self.cells))

    def canonical_bytes(self):
        return canonical_bytes({**DEFAULTS, "cells": self.cells, "velocity": str(self.velocity),
                                "final_time": str(self.final_time), "target_cfl": str(self.target_cfl),
                                "initial": {"kind": "square_pulse", "left": str(self.initial.left),
                                            "right": str(self.initial.right), "height": str(self.initial.height)}})


def parse_spec(source):
    """Parse JSON text or bytes and validate the exact and stored plan."""
    spec = json.loads(source, parse_float=Decimal, parse_constant=_reject_nonfinite, object_pairs_hook=_unique_pairs)
    _fields(spec, {"cells", "velocity", "final_time", "target_cfl", "initial"}, set(DEFAULTS), "specification")
    for key in ("equation", "method", "boundary"):
        require(spec.get(key, DEFAULTS[key]) == DEFAULTS[key], f"Unsupported {key}")
    domain = spec.get("domain", DEFAULTS["domain"])
    require(isinstance(domain, list) and len(domain) == 2 and
            tuple(_rational(value, "domain endpoint") for value in domain) == (0, 1), "Use the unit domain [0,1]")
    pulse = spec["initial"]
    _fields(pulse, {"left", "right", "height"}, {"kind"}, "initial")
    require(pulse.get("kind", "square_pulse") == "square_pulse", "Unsupported initial field")
    left, right, height = (_rational(pulse[name], f"initial.{name}") for name in ("left", "right", "height"))
    require(0 <= left < 1 and 0 <= right <= 1 and left != right, "Pulse endpoints must define a nonempty periodic interval")
    _binary64(height, "initial.height")
    problem = Problem(spec["cells"], *(_rational(spec[name], name) for name in ("velocity", "final_time", "target_cfl")),
                      Pulse(left, right, height))
    evaluate_plan(problem)
    # Every other cell is wholly inside or wholly outside the pulse.
    for endpoint in (left, right):
        i = int(endpoint * problem.cells)
        for adjacent in (i - 1, i):
            if 0 <= adjacent < problem.cells:
                problem._initial_average(adjacent)
    return problem


def load_spec(path):
    return parse_spec(Path(path).read_bytes())


@dataclass(frozen=True)
class Read:
    field: str
    offset: int
    wrap: str = "periodic"


@dataclass(frozen=True)
class Input:
    name: str
    type: str = "scalar"
    read: Read | None = None


@dataclass(frozen=True)
class Node:
    name: str
    type: str
    op: str
    args: tuple[str, ...]


@dataclass(frozen=True)
class Output:
    name: str
    node: str


@dataclass(frozen=True)
class Stage:
    name: str
    inputs: tuple[Input, ...]
    nodes: tuple[Node, ...]
    outputs: tuple[Output, ...]

    def node(self, name):
        return next(node for node in self.nodes if node.name == name)


@dataclass(frozen=True)
class Graph:
    stages: tuple[Stage, ...]

    def stage(self, name):
        return next(stage for stage in self.stages if stage.name == name)

    def canonical_bytes(self):
        validate(self)
        return canonical_bytes({"format": 1, **asdict(self)})


_OPS = {name: (("scalar", "scalar"), "scalar") for name in ("add", "sub", "mul", "div", "fmax", "fmin")}
_OPS.update({name: (("scalar",), "scalar") for name in ("abs", "ceil")})
_OPS.update({name: (("scalar", "scalar"), "bool") for name in ("lt", "gt")})
_OPS.update({"select": (("bool", "scalar", "scalar"), "scalar"),
             "index_to_scalar": (("index",), "scalar")})


def _stage(name, inputs, instructions, outputs):
    return Stage(name, tuple(Input(arg) if isinstance(arg, str) else arg for arg in inputs),
                 tuple(Node(node, _OPS[op][1] if op in _OPS else "scalar", op, tuple(args))
                       for node, op, *args in instructions),
                 tuple(Output(arg if isinstance(arg, str) else arg[0], arg if isinstance(arg, str) else arg[1])
                       for arg in outputs))


def _read(name, field, offset):
    return Input(name, read=Read(field, offset))


def default_graph():
    graph = Graph((
        _stage("schedule", (Input("n", "index"), "velocity", "final_time", "target_cfl"), (
            ("one", "const", "1"), ("n_scalar", "index_to_scalar", "n"), ("dx", "div", "one", "n_scalar"),
            ("speed", "abs", "velocity"), ("frequency", "div", "speed", "dx"),
            ("total", "mul", "frequency", "final_time"), ("requested", "div", "total", "target_cfl"),
            ("rounded", "ceil", "requested"), ("steps", "fmax", "one", "rounded"),
        ), ("dx", "steps")),
        _stage("step_plan", ("dx", "steps", "velocity", "final_time"), (
            ("dt", "div", "final_time", "steps"), ("scale", "div", "dt", "dx"),
            ("speed", "abs", "velocity"), ("c", "mul", "speed", "scale"),
        ), ("dt", "scale", "c")),
        _stage("retry_plan", ("c", "steps"), (
            ("one", "const", "1"), ("retry", "gt", "c", "one"), ("incremented_steps", "add", "steps", "one"),
        ), ("retry", "incremented_steps")),
        _stage("finish_plan", ("c", "velocity"), (
            ("one", "const", "1"), ("predictor", "sub", "one", "c"), ("zero", "const", "0"),
            ("positive_speed", "fmax", "velocity", "zero"), ("negative_speed", "fmin", "velocity", "zero"),
        ), ("predictor", "positive_speed", "negative_speed")),
        _stage("reconstruct", (_read("q_prev", "q", -1), _read("q", "q", 0), _read("q_next", "q", 1), "predictor"), (
            ("a", "sub", "q", "q_prev"), ("b", "sub", "q_next", "q"),
            ("a_lt_b", "lt", "a", "b"), ("lo", "select", "a_lt_b", "a", "b"),
            ("a_gt_b", "gt", "a", "b"), ("hi", "select", "a_gt_b", "a", "b"),
            ("zero", "const", "0"), ("lo_pos", "gt", "lo", "zero"), ("hi_neg", "lt", "hi", "zero"),
            ("nonnegative", "select", "lo_pos", "lo", "zero"), ("nonpositive", "select", "hi_neg", "hi", "zero"),
            ("slope", "add", "nonnegative", "nonpositive"), ("half", "const", "1/2"),
            ("factor", "mul", "half", "predictor"), ("offset", "mul", "factor", "slope"),
            ("left", "sub", "q", "offset"), ("right", "add", "q", "offset"),
        ), ("left", "right")),
        _stage("waves", (_read("right_here", "right", 0), _read("left_next", "left", 1),
                         "negative_speed", "positive_speed"), (
            ("jump", "sub", "left_next", "right_here"), ("left_wave", "mul", "negative_speed", "jump"),
            ("right_wave", "mul", "positive_speed", "jump"),
        ), ("left_wave", "right_wave")),
        _stage("update", (_read("q", "q", 0), _read("right_wave_previous", "right_wave", -1),
                          _read("left_wave_here", "left_wave", 0), _read("left_here", "left", 0),
                          _read("right_here", "right", 0), "scale", "velocity"), (
            ("trace_jump", "sub", "right_here", "left_here"), ("volume", "mul", "velocity", "trace_jump"),
            ("incoming", "add", "right_wave_previous", "left_wave_here"),
            ("combined", "add", "incoming", "volume"), ("delta", "mul", "scale", "combined"),
            ("next", "sub", "q", "delta"),
        ), ("next",)),
    ))
    validate(graph)
    return graph


def validate(graph):
    available = {"q"}
    for stage in graph.stages:
        require(_IDENTIFIER.fullmatch(stage.name) is not None, f"Bad stage name: {stage.name}")
        typ = {}
        for arg in stage.inputs:
            require(arg.name not in typ and _IDENTIFIER.fullmatch(arg.name) is not None and
                    arg.type in {"scalar", "index"}, f"Bad input in {stage.name}: {arg}")
            if arg.read is not None:
                require(arg.type == "scalar" and arg.read.field in available and arg.read.wrap == "periodic"
                        and type(arg.read.offset) is int and -1 <= arg.read.offset <= 1,
                        f"Invalid periodic read in {stage.name}: {arg.read}")
            typ[arg.name] = arg.type
        for node in stage.nodes:
            require(node.name not in typ and _IDENTIFIER.fullmatch(node.name) is not None,
                    f"Duplicate or invalid node name in {stage.name}: {node.name}")
            if node.op == "const":
                require(node.type == "scalar" and node.args in (("0",), ("1",), ("1/2",)),
                        f"Invalid scalar constant: {node}")
            else:
                require(node.op in _OPS, f"Unknown operation: {node.op}")
                inputs, output = _OPS[node.op]
                require(tuple(typ.get(arg) for arg in node.args) == inputs and node.type == output,
                        f"Bad operand type or order for {stage.name}.{node.name}")
            typ[node.name] = node.type
        names = set()
        for output in stage.outputs:
            require(output.name not in names and output.node in typ and _IDENTIFIER.fullmatch(output.name) is not None,
                    f"Invalid output in {stage.name}: {output}")
            names.add(output.name)
        available.update(names)
    require(len({stage.name for stage in graph.stages}) == len(graph.stages), "Duplicate graph stage")


def _fmax(a, b):
    if a == b == 0.0:
        return a if math.copysign(1.0, a) > 0 else b
    return a if a > b or math.isnan(b) else b


def _fmin(a, b):
    if a == b == 0.0:
        return a if math.copysign(1.0, a) < 0 else b
    return a if a < b or math.isnan(b) else b


def _ceil(a):
    return float(math.ceil(a)) if math.isfinite(a) else a


_EVAL = {"add": float.__add__, "sub": float.__sub__, "mul": float.__mul__, "div": float.__truediv__,
         "abs": abs, "ceil": _ceil, "fmax": _fmax, "fmin": _fmin,
         "lt": float.__lt__, "gt": float.__gt__, "select": lambda branch, yes, no: yes if branch else no,
         "index_to_scalar": float}


def evaluate(stage, arguments):
    values = dict(arguments)
    require(set(values) == {arg.name for arg in stage.inputs}, f"Wrong inputs for {stage.name}")
    for node in stage.nodes:
        values[node.name] = (float(Fraction(node.args[0])) if node.op == "const"
                             else _EVAL[node.op](*(values[arg] for arg in node.args)))
    return {out.name: values[out.node] for out in stage.outputs}


@dataclass(frozen=True)
class Plan:
    steps: int
    dx: float
    dt: float
    scale: float
    c: float
    predictor: float
    positive_speed: float
    negative_speed: float


def evaluate_plan(problem, graph=None):
    if graph is None:
        graph = default_graph()
    n, _, velocity, final_time, target_cfl = problem.config()
    schedule = evaluate(graph.stage("schedule"), dict(n=n, velocity=velocity, final_time=final_time,
                                                      target_cfl=target_cfl))
    dx, steps = schedule["dx"], schedule["steps"]
    require(math.isfinite(dx) and dx > 0, "Invalid stored dx")
    require(math.isfinite(steps) and 1 <= steps <= MAX_COUNT and steps.is_integer(), "Invalid stored step count")

    stage = graph.stage("step_plan")
    local = evaluate(stage, dict(dx=dx, steps=steps, velocity=velocity, final_time=final_time))
    decision = evaluate(graph.stage("retry_plan"), dict(c=local["c"], steps=steps))
    if decision["retry"]:
        require(steps < MAX_COUNT, "Step count cannot be incremented")
        steps = decision["incremented_steps"]
        local = evaluate(stage, dict(dx=dx, steps=steps, velocity=velocity, final_time=final_time))
    dt, scale, c = (local[key] for key in ("dt", "scale", "c"))
    require(math.isfinite(steps) and 1 <= steps <= MAX_COUNT and steps.is_integer()
            and all(math.isfinite(x) and x > 0 for x in (dt, scale)) and 0 <= c <= 1,
            "Stored plan violates the finite CFL domain")
    speed = abs(Fraction(velocity))
    require(speed * Fraction(dt) <= Fraction(dx) and speed * Fraction(scale) <= 1,
            "Exact dyadic products exceed the CFL")
    finish = evaluate(graph.stage("finish_plan"), dict(c=c, velocity=velocity))
    return Plan(int(steps), dx, dt, scale, c, **finish)
