"""Synthesize strict ordered components for the two-dimensional Euler solver."""

import argparse
from dataclasses import asdict, dataclass, replace
from fractions import Fraction
from functools import lru_cache
from itertools import product
import math
from pathlib import Path

import bg_synthesis as exact


ROOT = Path(__file__).resolve().parents[1]
C_SOURCE = "benchmarks/lanyon/eu_generated/generated.inc"
LEAN_SOURCE = "CourantKernel/GeneratedEuler.lean"
MANIFEST = ROOT / "benchmarks/lanyon/eu_generated/synthesis.json"
COMPONENTS = ("rho", "mx", "my", "energy")
AXES = ("x", "y")
GAMMA = Fraction(7, 5)
_SCALAR = ("scalar", "scalar")
OPS = {op: (_SCALAR, "scalar") for op in ("add", "sub", "mul", "div", "fmin", "fmax")}
OPS.update({op: (("scalar",), "scalar") for op in ("abs", "sqrt")})
OPS.update({"gt": (_SCALAR, "bool"), "finite": (("scalar",), "bool"),
            "and": (("bool", "bool"), "bool"), "or": (("bool", "bool"), "bool"),
            "not": (("bool",), "bool"), "select": (("bool", "scalar", "scalar"), "scalar")})
COST = dict.fromkeys(OPS, 1)
COST["const"] = 0
LITERALS = {text: Fraction(text) for text in ("0", "1", "1/2", "7/5", "2/5")}


@dataclass(frozen=True)
class Specification:
    gamma: Fraction = GAMMA
    components: tuple[str, ...] = COMPONENTS
    axes: tuple[str, ...] = AXES
    limiter: str = "conserved_minmod"
    boundary: str = "copied_outflow"
    face: str = "local_lax_friedrichs"


@dataclass(frozen=True)
class Input:
    name: str
    type: str = "scalar"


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
    flatten_pressure: str = "reuse"

    def stage(self, name):
        return next(stage for stage in self.stages if stage.name == name)

    def canonical_bytes(self):
        validate(self)
        return exact.canonical_bytes({"format": 1, "components": COMPONENTS, "axes": AXES, **asdict(self)})


@dataclass(frozen=True)
class Candidate:
    name: str
    physical_speed: str
    limiter: str
    face: str
    pressure_delta: str
    sharing: str
    flatten_pressure: str
    exact: bool
    bit_order: bool
    reason: str | None
    ordinary_cost: int | None
    flattened_cost: int | None
    total: int | None


@dataclass(frozen=True)
class Result:
    graph: Graph
    coefficients: tuple[tuple[str, Fraction], ...]
    candidates: tuple[Candidate, ...]
    unconstrained: Candidate
    selected: Candidate


def _stage(name, inputs, steps, roots):
    return Stage(name, tuple(arg if isinstance(arg, Input) else Input(arg) for arg in inputs),
                 tuple(Node(node, OPS[op][1] if op in OPS else "scalar", op, tuple(args))
                       for node, op, *args in steps),
                 tuple(Output(n if isinstance(n, str) else n[0], n if isinstance(n, str) else n[1]) for n in roots))


def _pressure(form):
    delta = (("gamma", "const", "7/5"), ("one", "const", "1"), ("gamma_minus_one", "sub", "gamma", "one"))
    if form == "folded":
        delta = (("gamma_minus_one", "const", str(GAMMA - 1)),)
    return _stage("pressure", COMPONENTS, (
        *delta, ("half", "const", "1/2"),
        ("mx_squared", "mul", "mx", "mx"), ("my_squared", "mul", "my", "my"),
        ("mag2", "add", "mx_squared", "my_squared"), ("half_mag2", "mul", "half", "mag2"),
        ("kinetic", "div", "half_mag2", "rho"), ("internal", "sub", "energy", "kinetic"),
        ("p", "mul", "gamma_minus_one", "internal"),
    ), ("p",))


def _valid():
    return _stage("valid", ("rho", "p"), (
        ("zero", "const", "0"), ("rho_positive", "gt", "rho", "zero"), ("rho_finite", "finite", "rho"),
        ("p_positive", "gt", "p", "zero"), ("p_finite", "finite", "p"),
        ("rho_valid", "and", "rho_positive", "rho_finite"),
        ("start_valid", "and", "rho_valid", "p_positive"),
        ("admissible", "and", "start_valid", "p_finite"),
    ), (("valid", "admissible"),))


def _reconstruct(form):
    limiter = (("positive", "fmax", "zero", "lower"), ("negative", "fmin", "zero", "upper"),
               ("slope", "add", "positive", "negative"))
    if form == "piecewise":
        limiter = (("same_positive", "gt", "lower", "zero"), ("same_negative", "gt", "zero", "upper"),
                   ("negative_part", "select", "same_negative", "upper", "zero"),
                   ("slope", "select", "same_positive", "lower", "negative_part"))
    return _stage("reconstruct", ("left", "center", "right"), (
        ("backward", "sub", "center", "left"), ("forward", "sub", "right", "center"),
        ("zero", "const", "0"), ("half", "const", "1/2"),
        ("lower", "fmin", "backward", "forward"), ("upper", "fmax", "backward", "forward"),
        *limiter, ("offset", "mul", "half", "slope"),
        ("lo", "sub", "center", "offset"), ("hi", "add", "center", "offset"),
    ), ("lo", "hi"))


def route_layout(components, axis):
    """Return normal momentum index and the pressure target for any storage permutation."""
    exact.require(tuple(sorted(components)) == tuple(sorted(COMPONENTS)) and axis in AXES,
                  "Require the four physical Euler components and x or y")
    normal = components.index({"x": "mx", "y": "my"}[axis])
    return normal, tuple(index == normal for index in range(len(components)))


def _physical(speed_form):
    mx_add = []
    for i, axis in enumerate(AXES):
        normal, pressure_mask = route_layout(COMPONENTS, axis)
        mx_add.append((COMPONENTS[normal], pressure_mask))
    (normal_x, mask_x), (normal_y, mask_y) = mx_add
    momentum = []
    for component in ("mx", "my"):
        i = COMPONENTS.index(component)
        adv, press = f"adv_{component}", f"press_{component}"
        momentum.extend(((adv, "mul", "velocity", component), (press, "add", adv, "p"),
                         (f"flux_{component}", "select", "y_axis",
                          press if mask_y[i] else adv, press if mask_x[i] else adv)))
    speed = (("abs_velocity", "abs", "velocity"), ("speed", "add", "abs_velocity", "sound"))
    if speed_form == "radius":
        speed = (("lower_bound", "sub", "velocity", "sound"), ("upper_bound", "add", "velocity", "sound"),
                 ("low_abs", "abs", "lower_bound"), ("high_abs", "abs", "upper_bound"),
                 ("speed", "fmax", "low_abs", "high_abs"))
    return _stage("physical", (*COMPONENTS, "p", Input("y_axis", "bool")), (
        ("gamma", "const", "7/5"), ("normal", "select", "y_axis", normal_y, normal_x),
        ("velocity", "div", "normal", "rho"),
        ("gamma_p", "mul", "gamma", "p"), ("sound2", "div", "gamma_p", "rho"), ("sound", "sqrt", "sound2"),
        *momentum, ("enthalpy_density", "add", "energy", "p"),
        ("flux_energy", "mul", "velocity", "enthalpy_density"), *speed,
    ), (("flux_rho", "normal"), "flux_mx", "flux_my", "flux_energy", "speed"))


def _guard():
    return _stage("guard", (Input("valid_left", "bool"), Input("valid_right", "bool")), (
        ("both_valid", "and", "valid_left", "valid_right"), ("flatten", "not", "both_valid"),
    ), ("flatten",))


def _face_speed():
    return _stage("face_speed", ("left_speed", "right_speed", "running_speed"), (
        ("speed", "fmax", "left_speed", "right_speed"),
        ("increase", "gt", "speed", "running_speed"),
        ("running_max", "select", "increase", "speed", "running_speed"),
    ), ("speed", "running_max"))


def solve_coefficients():
    # Represent both matching equations in the independent vector basis
    # (F_l, F_r, alpha * (U_r - U_l)). The left and right states are never
    # substituted into the physical fluxes.
    half = Fraction(1, 2)
    left, right = (1, 0, 0), (0, 1, 0)
    minus, plus = (-half, half, -half), (-half, half, half)
    from_left = tuple(a + b for a, b in zip(left, minus, strict=True))
    from_right = tuple(a - b for a, b in zip(right, plus, strict=True))
    rows = [tuple(int(i == j) for j in range(3)) + (side[i],)
            for side in (from_left, from_right) for i in range(3)]
    return tuple(zip(("left_flux", "right_flux", "speed_jump"), exact._eliminate(rows, 3), strict=True))


def _lax_face(form, coefficients):
    weights = dict(coefficients)
    half = weights["left_flux"]
    exact.require(half == weights["right_flux"] == -weights["speed_jump"],
                  "The solved coefficients cannot use the symmetric LF schedule")
    header = (("half", "const", str(half)), ("jump", "sub", "right_u", "left_u"),
              ("speed_jump", "mul", "speed", "jump"))
    end = (("flux_sum", "add", "left_flux", "right_flux"),
           ("balance", "sub", "flux_sum", "speed_jump"), ("flux", "mul", "half", "balance"))
    if form == "split":
        end = (("flux_jump", "sub", "right_flux", "left_flux"),
               ("balance", "sub", "flux_jump", "speed_jump"), ("minus_wave", "mul", "half", "balance"),
               ("flux", "add", "left_flux", "minus_wave"))
    return _stage("lax_face", ("left_u", "right_u", "left_flux", "right_flux", "speed"), (*header, *end), ("flux",))


_DEFS = {"pressure": (("p",), _pressure("native").inputs), "valid": (("valid",), _valid().inputs),
         "reconstruct": (("lo", "hi"), _reconstruct("native").inputs),
         "physical": (("flux_rho", "flux_mx", "flux_my", "flux_energy", "speed"), _physical("native").inputs),
         "guard": (("flatten",), _guard().inputs), "face_speed": (("speed", "running_max"), _face_speed().inputs),
         "lax_face": (("flux",), _lax_face("factored", solve_coefficients()).inputs)}
_BOOL_OUTPUTS = {"valid", "flatten"}


def validate(graph):
    exact.require(tuple(stage.name for stage in graph.stages) == tuple(_DEFS) and
                  graph.flatten_pressure in ("reuse", "recompute"), "Missing, duplicated or invalid Euler stages")
    for stage in graph.stages:
        names, inputs = _DEFS[stage.name]
        exact.require(stage.inputs == inputs, f"Invalid typed inputs for {stage.name}")
        types = {arg.name: arg.type for arg in stage.inputs}
        for node in stage.nodes:
            exact.require(isinstance(node.name, str) and node.name.isascii() and node.name.isidentifier()
                          and node.name not in types, f"Invalid or duplicate node {stage.name}.{node.name}")
            if node.op == "const":
                exact.require(node.type == "scalar" and len(node.args) == 1 and node.args[0] in LITERALS,
                              f"Invalid exact literal for {stage.name}")
            else:
                exact.require(node.op in OPS, f"Invalid operation: {node.op}")
                args, result = OPS[node.op]
                exact.require(tuple(types.get(arg) for arg in node.args) == args and node.type == result,
                              f"Invalid, missing, or cyclic operands for {stage.name}.{node.name}")
            types[node.name] = node.type
        exact.require(tuple(out.name for out in stage.outputs) == names and
                      all(types.get(out.node) == ("bool" if out.name in _BOOL_OUTPUTS else "scalar")
                          for out in stage.outputs), f"Invalid output mapping for {stage.name}")


def _sqrt(value):
    exact.require(value >= 0, "Exact test square root requires a nonnegative rational")
    a, b = math.isqrt(value.numerator), math.isqrt(value.denominator)
    exact.require(a * a == value.numerator and b * b == value.denominator,
                  "Exact test square root must be rational")
    return Fraction(a, b)


def evaluate(stage, inputs):
    """Evaluate a scalar partition over exact rationals and Boolean values."""
    exact.require(set(inputs) == {arg.name for arg in stage.inputs}, f"Invalid arguments for {stage.name}")
    env = {arg.name: Fraction(inputs[arg.name]) if arg.type == "scalar" else inputs[arg.name] for arg in stage.inputs}
    ops = {"add": Fraction.__add__, "sub": Fraction.__sub__, "mul": Fraction.__mul__, "div": Fraction.__truediv__,
           "abs": abs, "sqrt": _sqrt, "fmin": min, "fmax": max, "gt": Fraction.__gt__, "finite": lambda _: True,
           "and": lambda a, b: a and b, "or": lambda a, b: a or b, "not": lambda a: not a,
           "select": lambda branch, yes, no: yes if branch else no}
    for node in stage.nodes:
        env[node.name] = LITERALS[node.args[0]] if node.op == "const" else ops[node.op](*(env[a] for a in node.args))
    return {out.name: env[out.node] for out in stage.outputs}


def _shaft(stage, name):
    # Expand one scalar subtree at each use to price recomputation. This
    # preserves all root operation trees while removing the DAG sharing.
    by_name = {node.name: node for node in stage.nodes}
    result = []
    serial = 0

    def copy(value):
        nonlocal serial
        node = by_name.get(value)
        if node is None or node.op == "const":
            return value
        args = tuple(copy(arg) for arg in node.args)
        serial += 1
        new_name = f"{value}_copy_{serial}"
        result.append(replace(node, name=new_name, args=args))
        return new_name

    for node in stage.nodes:
        args = tuple(copy(arg) if arg == name else arg for arg in node.args)
        result.append(replace(node, args=args))

    needed = {out.node for out in stage.outputs}
    live = []
    for node in reversed(result):
        if node.name in needed:
            live.append(node)
            if node.op != "const":
                needed.update(node.args)
    return replace(stage, nodes=tuple(reversed(live)))


def _graph(speed, limiter, face, delta, sharing, flat_pressure, coefficients):
    reconstruction, physical = _reconstruct(limiter), _physical(speed)
    if sharing in ("slope_recompute", "both_recompute"):
        reconstruction = _shaft(reconstruction, "offset")
    if sharing in ("velocity_recompute", "both_recompute"):
        physical = _shaft(physical, "velocity")
    return Graph((_pressure(delta), _valid(), reconstruction, physical, _guard(),
                  _face_speed(), _lax_face(face, coefficients)), flat_pressure)


def _order_tree(graph):
    stages = {}
    for stage in graph.stages:
        env = {arg.name: ("input", arg.name) for arg in stage.inputs}
        for node in stage.nodes:
            env[node.name] = (node.op, *node.args) if node.op == "const" else (
                node.op, *(env[arg] for arg in node.args))
        stages[stage.name] = tuple((root.name, env[root.node]) for root in stage.outputs)
    return stages


def _lax_exact(stage, coefficients):
    variables = ("left_u", "right_u", "left_flux", "right_flux", "speed")
    env = {name: exact.Polynomial.variable(name) for name in variables}
    actual = exact._symbolic(stage, env)["flux"]
    values = {**env, "speed_jump": env["speed"] * (env["right_u"] - env["left_u"])}
    expected = exact.Polynomial.constant(0)
    for name, weight in coefficients:
        expected = expected + exact.Polynomial.constant(weight) * values[name]
    return actual == expected


def _minmod_reference(a, b):
    if a > 0 and b > 0:
        return min(a, b)
    if a < 0 and b < 0:
        return max(a, b)
    return 0


def _limiter_exact(stage):
    # The expressions before multiplying by half depend only on the weak
    # order type of (a,b,0), and choose a, b or zero within each type.
    # This finite set represents every weak order type.
    for a, b in product(range(-2, 3), repeat=2):
        out = evaluate(stage, {"left": -a, "center": 0, "right": b})
        half = Fraction(_minmod_reference(a, b), 2)
        if out != {"lo": -half, "hi": half}:
            return False
    return True


def _physical_reference(rho, mx, my, energy, p, axis, sound):
    if axis == "x":
        v = mx / rho
        return mx, v * mx + p, v * my, v * (energy + p), abs(v) + sound
    v = my / rho
    return my, v * mx, v * my + p, v * (energy + p), abs(v) + sound


def _phys_exact(stage):
    keys = ("flux_rho", "flux_mx", "flux_my", "flux_energy", "speed")
    for rho, mx, my, energy, sound in ((2, 6, -3, 12, 1), (4, -2, 5, 15, 3), (1, 0, -2, 6, 0)):
        rho, mx, my, energy, sound = map(Fraction, (rho, mx, my, energy, sound))
        p = sound * sound * rho / GAMMA
        for axis in AXES:
            state = dict(rho=rho, mx=mx, my=my, energy=energy, p=p, y_axis=axis == "y")
            values = evaluate(stage, state)
            if tuple(values[key] for key in keys) != _physical_reference(rho, mx, my, energy, p, axis, sound):
                return False
    return True


def _pressure_exact(stage):
    # A rational check on both momentum contributions supplements the
    # syntactic exact fold check performed before building the candidate.
    for q in ((2, 6, -3, 17), (4, -5, 2, 23), (1, 0, 3, 8)):
        rho, mx, my, energy = map(Fraction, q)
        expected = (GAMMA - 1) * (energy - (mx**2 + my**2) / (2 * rho))
        if evaluate(stage, dict(zip(COMPONENTS, q, strict=True)))["p"] != expected:
            return False
    return True


def _guard_exact(stage):
    return all(evaluate(stage, {"valid_left": left, "valid_right": right})["flatten"] == (not (left and right))
               for left, right in product((False, True), repeat=2))


def _exact_checks(graph, coefficients):
    return (_lax_exact(graph.stage("lax_face"), coefficients) and _limiter_exact(graph.stage("reconstruct"))
            and _phys_exact(graph.stage("physical")) and _pressure_exact(graph.stage("pressure"))
            and _guard_exact(graph.stage("guard")))


def _cost(graph):
    rates = {"pressure": 2, "valid": 2, "reconstruct": 4, "physical": 2, "guard": 1,
             "face_speed": 1, "lax_face": 4}
    scalar_counts = {stage.name: sum(COST[node.op] for node in stage.nodes) for stage in graph.stages}
    ordinary = sum(rates[name] * count for name, count in scalar_counts.items())
    fallback = scalar_counts["pressure"] * (1 if graph.flatten_pressure == "reuse" else 2)
    return ordinary, ordinary + fallback


def mutate_graph(graph, kind):
    """Build one well-typed negative control for the live emitters."""
    validate(graph)
    alias = {"pressure": "pressure_axis", "transverse": "transverse_flux", "sign": "dissipation"}
    kind = alias.get(kind, kind)
    partition = {"pressure_axis": "physical", "transverse_flux": "physical", "speed": "physical",
                 "dissipation": "lax_face", "limiter": "reconstruct", "guard": "guard"}[kind]
    stage = graph.stage(partition)
    nodes = []
    for node in stage.nodes:
        if kind == "pressure_axis" and node.name in ("flux_mx", "flux_my"):
            node = replace(node, args=(node.args[0], node.args[2], node.args[1]))
        if kind == "transverse_flux" and node.name == "flux_mx":
            nodes.append(Node("bad_zero", "scalar", "const", ("0",)))
            node = replace(node, args=(node.args[0], "bad_zero", node.args[2]))
        if kind == "speed" and node.name == "speed":
            node = replace(node, op="sub")
        if kind == "dissipation" and node.name == "balance":
            node = replace(node, op="add")
        if kind == "limiter" and node.name == "positive":
            node = replace(node, op="fmin")
        if kind == "guard" and node.name == "both_valid":
            node = replace(node, op="or")
        nodes.append(node)
    changed = replace(stage, nodes=tuple(nodes))
    result = replace(graph, stages=tuple(changed if item is stage else item for item in graph.stages))
    validate(result)
    return result


@lru_cache(maxsize=1)
def _search():
    coefficients = solve_coefficients()
    native = _graph("native", "native", "factored", "native", "shared", "reuse", coefficients)
    reference = _order_tree(native)
    choices = product(("native", "radius"), ("native", "piecewise"), ("factored", "split"), ("native", "folded"),
                      ("shared", "velocity_recompute", "slope_recompute", "both_recompute"), ("reuse", "recompute"))
    evaluated = []
    for settings in choices:
        candidate = _graph(*settings, coefficients)
        validate(candidate)
        exact_check = _exact_checks(candidate, coefficients)
        ordered = _order_tree(candidate) == reference
        name = "/".join(settings)
        reason = None if ordered and exact_check else "native operand order differs" if exact_check else "exact check failed"
        ordinary, flattened = _cost(candidate)
        scored = (ordinary, flattened, ordinary + flattened) if exact_check else (None, None, None)
        evaluated.append((Candidate(name, *settings, exact_check, ordered, reason, *scored), candidate))
    for kind in ("pressure_axis", "transverse_flux", "dissipation", "limiter", "guard"):
        candidate = mutate_graph(native, kind)
        exact.require(not _exact_checks(candidate, coefficients), f"Exact checks accepted a bad {kind} control")
        exact.require(_order_tree(candidate) != reference, f"Operation order accepted a bad {kind} control")
        evaluated.append((Candidate(f"wrong/{kind}", "native", "native", "factored", "native", "shared", "reuse",
                                    False, False, f"exact {kind} check failed", None, None, None), candidate))
    rank = lambda record: (record[0].total, record[0].name)
    unconstrained, _ = min((record for record in evaluated if record[0].exact), key=rank)
    eligible = [record for record in evaluated if record[0].exact and record[0].bit_order]
    exact.require(len({record[0].total for record in eligible}) >= 2, "No distinct bit-eligible costs")
    selected, graph = min(eligible, key=rank)
    return Result(graph, coefficients, tuple(record[0] for record in evaluated), unconstrained, selected)


def search(spec=None):
    if spec is not None:
        exact.require(type(spec) is Specification and type(spec.gamma) is Fraction and spec == Specification(),
                      "Unsupported Euler specification")
    return _search()


def synthesize(spec=None):
    return search(spec).graph


def heldout_routing():
    # This alternate storage basis is never supplied to the emitted graph.
    # The independent expected values are in its actual storage order.
    layout = ("my", "energy", "rho", "mx")
    q = tuple(map(Fraction, (-3, 12, 2, 6)))
    p = Fraction(5)
    expected = {"x": (-9, 51, 6, 23), "y": (Fraction(19, 2), Fraction(-51, 2), -3, -9)}
    checks = []
    for axis in AXES:
        normal, pressure_mask = route_layout(layout, axis)
        m = q[normal]
        velocity = m / q[layout.index("rho")]
        result = tuple(m if component == "rho" else
                       velocity * (value + p) if component == "energy" else
                       velocity * value + (p if pressure_mask[i] else 0)
                       for i, (component, value) in enumerate(zip(layout, q, strict=True)))
        exact.require(result == expected[axis], f"Held-out {axis} permutation changed signed flux routing")
        checks.append({"axis": axis, "normal_index": normal, "pressure_mask": pressure_mask, "input": q,
                       "pressure": p, "flux": result})
    return {"components": layout, "cases": checks, "compiled": False}


def manifest_bytes():
    import hashlib
    import eu_emit_c
    import eu_emit_lean

    def sha(content):
        return hashlib.sha256(content).hexdigest()

    result = search()
    heldout = heldout_routing()
    c = eu_emit_c.render(result.graph).encode("utf-8")
    lean = eu_emit_lean.render(result.graph).encode("utf-8")
    generated = {C_SOURCE: c, LEAN_SOURCE: lean}
    for path, content in generated.items():
        file = ROOT / path
        exact.require(file.is_file() and file.read_bytes() == content, f"Generated Euler source differs from {path}")
    source = eu_emit_c.DRIVER.read_bytes()
    spliced = eu_emit_c.splice(source, c)
    start, stop = eu_emit_c.splice_bounds(source)
    sources = ("docs/EULER-SYNTHESIS-PRD.md", "solver/euler.c", "solver/euler.h", "lean-toolchain",
               "CourantKernel/GeneratedBurgersWaves.lean", "Tests/R38Signatures.lean", "Tests/EulerDeployment.lean",
               "specs/R38-STATEMENTS-v1.txt", "tools/bg_synthesis.py", "tools/eu_synthesis.py",
               "tools/eu_emit_c.py", "tools/eu_emit_lean.py", "benchmarks/lanyon/eu_generated/test_synthesis.py")
    eligible = [candidate for candidate in result.candidates if candidate.exact and candidate.bit_order]
    return exact.canonical_bytes({
        "format": 1,
        "specification": asdict(Specification()),
        "graph_sha256": sha(result.graph.canonical_bytes()),
        "generated_sha256": {path: sha(content) for path, content in generated.items()},
        "sources_sha256": {path: sha((ROOT / path).read_bytes()) for path in sources},
        "splice": {"driver_sha256": sha(source), "start": start, "stop": stop, "emitted_bytes": len(c),
                   "prefix_sha256": sha(source[:start]), "suffix_sha256": sha(source[stop:]),
                   "temporary_sha256": sha(spliced), "outside_bytes_identical": True,
                   "pinned_components": "compile-time rejection"},
        "heldout_direction_permutation": heldout,
        "search": {
            "unconstrained": asdict(result.unconstrained),
            "selected": asdict(result.selected),
            "eligible_count": len(eligible),
            "eligible_costs": sorted({candidate.total for candidate in eligible}),
            "independent_face_basis": ("left physical flux", "right physical flux", "speed times signed state jump"),
            "coefficients": dict(result.coefficients),
            "coefficient_equations": ("left physical flux + minus wave", "right physical flux - plus wave"),
            "native_order_gate": "identical ordered operation tree at each scalar output",
            "candidates": [asdict(candidate) for candidate in result.candidates],
            "cost": {"scope": "static scalar graph operations for one trace pair and one face",
                     "operation_weight": COST, "paths": ["ordinary", "flattened"],
                     "rank": ["sum of path costs", "lexicographic candidate name"],
                     "stage_calls": {"pressure": 2, "valid": 2, "reconstruct": 4, "physical": 2,
                                     "guard": 1, "face_speed": 1, "lax_face": 4},
                     "flattened_path": "add one pressure evaluation if reused, two if recomputed",
                     "selection": "count static graph nodes once per call including both select arms"},
        },
    })


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=MANIFEST)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    try:
        result = manifest_bytes()
        if args.check:
            exact.require(args.output.is_file() and args.output.read_bytes() == result,
                          f"Generated Euler synthesis differs from {args.output}")
        else:
            args.output.write_bytes(result)
    except (ValueError, OSError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    from eu_synthesis import main as generate_manifest

    generate_manifest()
