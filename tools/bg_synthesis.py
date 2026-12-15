"""Derive and select a Burgers spatial operator over exact rationals."""

import argparse
from dataclasses import asdict, dataclass, replace
from fractions import Fraction
from functools import lru_cache
import hashlib
from itertools import combinations_with_replacement
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "benchmarks/lanyon/bg_generated/synthesis.json"
C_SOURCE = "benchmarks/lanyon/bg_generated/generated.c"
LEAN_SOURCE = "CourantKernel/GeneratedBurgers.lean"
VARIABLES = ("l", "r", "s")
BASIS = ((), *((v,) for v in VARIABLES), *combinations_with_replacement(VARIABLES, 2))
OPS = {"add": (("scalar", "scalar"), "scalar"), "sub": (("scalar", "scalar"), "scalar"),
       "mul": (("scalar", "scalar"), "scalar"), "abs": (("scalar",), "scalar"),
       "fmax": (("scalar", "scalar"), "scalar"), "lt": (("scalar", "scalar"), "bool"),
       "gt": (("scalar", "scalar"), "bool"), "select": (("bool", "scalar", "scalar"), "scalar")}
COST = {op: 1 for op in OPS}
COST["const"] = 0


def require(condition, message):
    if not condition:
        raise ValueError(message)


def _json_default(value):
    if isinstance(value, Fraction):
        return str(value)
    raise TypeError(f"Cannot encode {type(value).__name__}")


def canonical_bytes(value):
    return (json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False,
                       default=_json_default) + "\n").encode("ascii")


class Polynomial:
    """Sparse monomials, each with an exact rational coefficient."""

    def __init__(self, terms):
        self.terms = {term: Fraction(value) for term, value in terms.items() if value}

    @staticmethod
    def variable(name):
        return Polynomial({(name,): 1})

    @staticmethod
    def constant(value):
        return Polynomial({(): value})

    def __add__(self, other):
        terms = dict(self.terms)
        for term, value in other.terms.items():
            terms[term] = terms.get(term, 0) + value
        return Polynomial(terms)

    def __sub__(self, other):
        return self + Polynomial({term: -value for term, value in other.terms.items()})

    def __mul__(self, other):
        terms = {}
        for m, c in self.terms.items():
            for n, d in other.terms.items():
                key = tuple(sorted((*m, *n)))
                terms[key] = terms.get(key, 0) + c * d
        return Polynomial(terms)

    def __eq__(self, other):
        return isinstance(other, Polynomial) and self.terms == other.terms


def _monomial(term, env):
    value = Polynomial.constant(1)
    for name in term:
        value = value * env[name]
    return value


def _flux(k, q):
    return Polynomial.constant(k) * q * q


def _fluctuations(k, left, right, speed):
    half = Polynomial.constant(Fraction(1, 2))
    jump = _flux(k, right) - _flux(k, left)
    diffusion = speed * (right - left)
    return half * (jump - diffusion), half * (jump + diffusion)


def _eliminate(rows, columns):
    """Solve an overdetermined linear system, with uniqueness checks."""
    rows = [list(map(Fraction, row)) for row in rows]
    for col in range(columns):
        pivot = next((i for i in range(col, len(rows)) if rows[i][col]), None)
        require(pivot is not None, "Face coefficients are underdetermined")
        rows[col], rows[pivot] = rows[pivot], rows[col]
        unit = rows[col][col]
        rows[col] = [value / unit for value in rows[col]]
        for i, row in enumerate(rows):
            if i != col and row[col]:
                factor = row[col]
                rows[i] = [a - factor * b for a, b in zip(row, rows[col], strict=True)]
    require(all(not row[-1] for row in rows[columns:]), "Face coefficients are inconsistent")
    return tuple(row[-1] for row in rows[:columns])


def _equations(columns, target):
    keys = sorted(target.terms.keys() | {key for col in columns for key in col.terms})
    return [tuple(col.terms.get(key, 0) for col in columns) + (target.terms.get(key, 0),) for key in keys]


def _independent_states():
    a, b, c, d, s, t, q = map(Polynomial.variable, ("a", "b", "c", "d", "s", "t", "q"))
    return a, b, c, d, s, t, q


def _target(k, a, b, c, d, s, t):
    _, plus = _fluctuations(k, a, b, s)
    minus, _ = _fluctuations(k, c, d, t)
    return plus + minus + (_flux(k, c) - _flux(k, b))


def solve_coefficients(coefficient):
    """Solve from physical signed fluctuations and diagonal consistency."""
    require(type(coefficient) in (int, Fraction), "Use an exact rational flux coefficient")
    k = Fraction(coefficient)
    a, b, c, d, s, t, q = _independent_states()
    columns = tuple(_monomial(m, {"l": c, "r": d, "s": t}) - _monomial(m, {"l": a, "r": b, "s": s})
                    for m in BASIS)
    diagonal = tuple(_monomial(m, {"l": q, "r": q, "s": s}) for m in BASIS)
    equations = _equations(columns, _target(k, a, b, c, d, s, t)) + _equations(diagonal, _flux(k, q))
    return tuple(zip(BASIS, _eliminate(equations, len(BASIS)), strict=True))


@dataclass(frozen=True)
class Specification:
    flux_coefficient: Fraction = Fraction(1, 2)
    speed: str = "max_abs"
    limiter: str = "minmod"
    boundaries: tuple[str, ...] = ("periodic", "open")


@dataclass(frozen=True)
class Read:
    field: str
    offset: int
    wrap: str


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
    schedule: str

    def stage(self, name):
        return next(stage for stage in self.stages if stage.name == name)

    def canonical_bytes(self):
        validate(self)
        return canonical_bytes({"format": 1, **asdict(self)})


@dataclass(frozen=True)
class Candidate:
    name: str
    schedule: str
    coefficients_match: bool
    conservative_identity: bool
    diagonal_consistency: bool
    reason: str | None
    scalar_operations: int | None
    scratch_reads: int | None
    scratch_writes: int | None
    total: int | None


@dataclass(frozen=True)
class Search:
    graph: Graph
    coefficients: tuple[tuple[tuple[str, ...], Fraction], ...]
    candidates: tuple[Candidate, ...]
    selected: str


def _stage(name, inputs, steps, roots):
    return Stage(name, tuple(item if isinstance(item, Input) else Input(item) for item in inputs),
                 tuple(Node(node, OPS[op][1] if op in OPS else "scalar", op, tuple(args))
                       for node, op, *args in steps),
                 tuple(Output(root if isinstance(root, str) else root[0],
                              root if isinstance(root, str) else root[1]) for root in roots))


def _read(name, field, offset, wrap):
    return Input(name, "scalar", Read(field, offset, wrap))


def _reconstruct():
    reads = tuple(_read(name, "q", value, "periodic_or_clamp")
                  for name, value in (("prev", -1), ("q", 0), ("next", 1)))
    return _stage("reconstruct", reads, (
        ("left_jump", "sub", "q", "prev"), ("right_jump", "sub", "next", "q"),
        ("lt", "lt", "left_jump", "right_jump"), ("gt", "gt", "left_jump", "right_jump"),
        ("lo", "select", "lt", "left_jump", "right_jump"), ("hi", "select", "gt", "left_jump", "right_jump"),
        ("zero", "const", "0"), ("lo_positive", "gt", "lo", "zero"), ("hi_negative", "lt", "hi", "zero"),
        ("positive", "select", "lo_positive", "lo", "zero"),
        ("negative", "select", "hi_negative", "hi", "zero"),
        ("slope", "add", "positive", "negative"), ("half", "const", "1/2"),
        ("offset", "mul", "half", "slope"),
        ("left", "sub", "q", "offset"), ("right", "add", "q", "offset"),
    ), ("left", "right"))


def _face_inputs():
    return (_read("left", "right_trace", 0, "active_face"), _read("right", "left_trace", 1, "active_face"))


_SPEED = (("abs_left", "abs", "left"), ("abs_right", "abs", "right"),
          ("speed", "fmax", "abs_left", "abs_right"))


def _face_factored(coefficients, control=None):
    weights = dict(coefficients)
    quadratic = weights["l", "l"]
    dissipation = weights["l", "s"]
    required = {("l", "l"): quadratic, ("r", "r"): quadratic, ("l", "s"): dissipation,
                ("r", "s"): -dissipation}
    require({m: c for m, c in weights.items() if c} == required, "Unsupported coefficients for factored face")
    steps = [
        *_SPEED, ("quarter", "const", str(quadratic)), ("half", "const", str(dissipation)),
        ("left_squared", "mul", "left", "left"), ("right_squared", "mul", "right", "right"),
        ("sum_squared", "add", "left_squared", "right_squared"), ("average", "mul", "quarter", "sum_squared"),
        ("jump", "sub", "right", "left"), ("scaled_jump", "mul", "speed", "jump"),
        ("loss", "mul", "half", "scaled_jump"),
        ("flux", "add" if control == "wrong_sign" else "sub", "average", "loss"),
    ]
    roots = ("flux",)
    if control == "wrong_constant":
        steps.extend((("one", "const", "1"), ("shifted", "add", "flux", "one")))
        roots = (("flux", "shifted"),)
    return _stage("face", _face_inputs(), steps, roots)


def _face_expanded(coefficients):
    args = {"l": "left", "r": "right", "s": "speed"}
    steps = list(_SPEED)
    total = None
    for i, (term, weight) in enumerate(coefficients):
        if not weight:
            continue
        constant = f"coefficient_{i}"
        steps.append((constant, "const", str(abs(weight))))
        contribution = constant
        for j, name in enumerate(term):
            product = f"term_{i}_{j}"
            steps.append((product, "mul", contribution, args[name]))
            contribution = product
        if total is None:
            require(weight > 0, "Expanded face needs a positive first coefficient")
            total = contribution
        else:
            name = f"partial_{i}"
            steps.append((name, "add" if weight > 0 else "sub", total, contribution))
            total = name
    require(total is not None, "Empty expanded face")
    return _stage("face", _face_inputs(), steps, (("flux", total),))


def _physical(k):
    return _stage("physical", ("q",), (("coefficient", "const", str(k)), ("linear", "mul", "coefficient", "q"),
                                       ("flux", "mul", "linear", "q")), ("flux",))


def _boundary():
    return _stage("boundary", (Input("periodic", "bool"), "seam", "physical_left", "physical_right"), (
        ("zero", "const", "0"),
        ("incoming_first", "select", "periodic", "seam", "physical_left"),
        ("outgoing_last", "select", "periodic", "seam", "physical_right"),
        ("open_transfer", "sub", "physical_left", "physical_right"),
        ("transfer", "select", "periodic", "zero", "open_transfer"),
    ), ("incoming_first", "outgoing_last", "transfer"))


def _update():
    return _stage("update", _UPDATE_INPUTS, (
        ("divergence", "sub", "outgoing", "incoming"), ("delta", "mul", "scale", "divergence"),
        ("next", "sub", "q", "delta"),
    ), ("next",))


def _direct_face(k):
    return _stage("direct_face", _face_inputs(), (
        *_SPEED, ("coefficient", "const", str(k)), ("half", "const", "1/2"),
        ("linear_left", "mul", "coefficient", "left"), ("linear_right", "mul", "coefficient", "right"),
        ("flux_left", "mul", "linear_left", "left"), ("flux_right", "mul", "linear_right", "right"),
        ("jump_flux", "sub", "flux_right", "flux_left"), ("jump", "sub", "right", "left"),
        ("scaled_jump", "mul", "speed", "jump"), ("negative", "sub", "jump_flux", "scaled_jump"),
        ("positive", "add", "jump_flux", "scaled_jump"),
        ("minus", "mul", "half", "negative"), ("plus", "mul", "half", "positive"),
    ), ("minus", "plus"))


def _direct_update(k):
    return _stage("direct_update", ("q", "scale", "left", "right", "incoming", "outgoing"), (
        ("coefficient", "const", str(k)),
        ("linear_left", "mul", "coefficient", "left"), ("linear_right", "mul", "coefficient", "right"),
        ("flux_left", "mul", "linear_left", "left"), ("flux_right", "mul", "linear_right", "right"),
        ("volume", "sub", "flux_right", "flux_left"), ("waves", "add", "incoming", "outgoing"),
        ("combined", "add", "waves", "volume"), ("delta", "mul", "scale", "combined"),
        ("next", "sub", "q", "delta"),
    ), ("next",))


def _symbolic(stage, inputs, speed=None):
    env = dict(inputs)
    if speed is not None:
        env["speed"] = speed
    nodes = {node.name: node for node in stage.nodes}

    def evaluate_name(name):
        if name not in env:
            node = nodes[name]
            if node.op == "const":
                env[name] = Polynomial.constant(Fraction(node.args[0]))
            else:
                a, b = (evaluate_name(arg) for arg in node.args)
                operation = {"add": Polynomial.__add__, "sub": Polynomial.__sub__, "mul": Polynomial.__mul__}
                env[name] = operation[node.op](a, b)
        return env[name]

    return {root.name: evaluate_name(root.node) for root in stage.outputs}


def _validate_face(stage, k, expected):
    a, b, c, d, s, t, q = _independent_states()

    def flux(l, r, speed):
        return _symbolic(stage, {"left": l, "right": r}, speed)["flux"]

    l, r = Polynomial.variable("l"), Polynomial.variable("r")
    # The raw coefficient table also checks the constant, even though it
    # cancels in a conservative face difference.
    actual = flux(l, r, s)
    difference_ok = flux(c, d, t) - flux(a, b, s) == _target(k, a, b, c, d, s, t)
    diagonal = flux(q, q, s) == _flux(k, q)
    return actual == Polynomial(dict(expected)), difference_ok, diagonal


def _validate_direct(face, update, k):
    a, b, c, d, s, t, q = _independent_states()
    fin = _symbolic(face, {"left": a, "right": b}, s)["plus"]
    fout = _symbolic(face, {"left": c, "right": d}, t)["minus"]
    evaluated = _symbolic(update, {"q": Polynomial.constant(0), "scale": Polynomial.constant(-1),
                                   "left": b, "right": c, "incoming": fin, "outgoing": fout})["next"]
    consistent = all(result == Polynomial.constant(0)
                     for result in _symbolic(face, {"left": q, "right": q}, s).values())
    identity = evaluated == _target(k, a, b, c, d, s, t)
    return identity, identity, consistent


def _ops(stage):
    return sum(COST[node.op] for node in stage.nodes)


def _candidate(name, schedule, recon, face, update, checks):
    exact, identity, diagonal = checks
    if not all(checks):
        reason = "inconsistent physical flux at equal traces" if not diagonal else "exact coefficient mismatch"
        return Candidate(name, schedule, exact, identity, diagonal, reason, None, None, None, None)
    # The steady periodic rate is per cell. External state reads and output
    # stores are common and excluded. Each direction uses one face per cell
    # unless the candidate recomputes both incident faces during each update.
    layouts = {"direct_waves": (1, 6, 4), "stored_face": (1, 4, 3),
               "recomputed_face": (2, 4, 2)}
    face_count, reads, writes = layouts[schedule]
    arithmetic = _ops(recon) + face_count * _ops(face) + _ops(update)
    return Candidate(name, schedule, exact, identity, diagonal, None, arithmetic, reads, writes,
                     arithmetic + reads + writes)


_UPDATE_INPUTS = (
    _read("q", "q", 0, "periodic_or_clamp"), Input("scale"),
    _read("incoming", "face", -1, "periodic_or_endpoint"),
    _read("outgoing", "face", 0, "periodic_or_endpoint"),
)
_OUTPUT_ORDER = {"reconstruct": ("left", "right"), "face": ("flux",), "physical": ("flux",),
                 "boundary": ("incoming_first", "outgoing_last", "transfer"), "update": ("next",)}


@lru_cache(maxsize=1)
def _search():
    spec = Specification()
    k = spec.flux_coefficient
    coefficients = solve_coefficients(k)
    reconstruction = _reconstruct()
    update = _update()
    direct_face, direct_update = _direct_face(k), _direct_update(k)
    factored, expanded = _face_factored(coefficients), _face_expanded(coefficients)
    wrong_sign = _face_factored(coefficients, "wrong_sign")
    wrong_constant = _face_factored(coefficients, "wrong_constant")
    options = (
        ("native_fluctuations", "direct_waves", direct_face, direct_update, _validate_direct(direct_face, direct_update, k)),
        ("shared_factored", "stored_face", factored, update, _validate_face(factored, k, coefficients)),
        ("shared_expanded", "stored_face", expanded, update, _validate_face(expanded, k, coefficients)),
        ("recompute_factored", "recomputed_face", factored, update, _validate_face(factored, k, coefficients)),
        ("wrong_dissipation", "stored_face", wrong_sign, update, _validate_face(wrong_sign, k, coefficients)),
        ("wrong_constant", "stored_face", wrong_constant, update, _validate_face(wrong_constant, k, coefficients)),
    )
    priced = tuple((_candidate(name, schedule, reconstruction, face, cell_update, checks), face, cell_update)
                   for name, schedule, face, cell_update, checks in options)
    eligible = [(cost, face, cell_update) for cost, face, cell_update in priced if cost.total is not None]
    require(bool(eligible), "No verified schedule")
    winner, face, cell_update = min(eligible, key=lambda value: (value[0].total, value[0].name))
    require(winner.schedule == "stored_face", "Selected schedule lacks an executable driver")
    graph = Graph((reconstruction, face, _physical(k), _boundary(), cell_update), winner.schedule)
    validate(graph)
    return Search(graph, coefficients, tuple(c for c, _, _ in priced), winner.name)


def search(spec=None):
    if spec is not None:
        require(type(spec) is Specification and type(spec.flux_coefficient) is Fraction and spec == Specification(),
                "Unsupported Burgers solver specification")
    return _search()


def synthesize(spec=None):
    return search(spec).graph


def heldout_algebra():
    k = Fraction(7, 13)
    coefficients = solve_coefficients(k)
    # Compare to an independent closed-form LF flux for this held-out value.
    expected = dict.fromkeys(BASIS, Fraction(0))
    expected[("l", "l")] = expected[("r", "r")] = Fraction(7, 26)
    expected[("l", "s")], expected[("r", "s")] = Fraction(1, 2), Fraction(-1, 2)
    require(dict(coefficients) == expected, "Held-out coefficient solve differs from the independent LF flux")
    schedules = (_face_factored(coefficients), _face_expanded(coefficients))
    require(all(_validate_face(stage, k, coefficients) == (True, True, True) for stage in schedules),
            "Held-out emitted algebra fails its conservative identity")
    return k, coefficients


def validate(graph):
    require(graph.schedule == "stored_face" and tuple(stage.name for stage in graph.stages) == tuple(_OUTPUT_ORDER),
            "Invalid schedule or missing, duplicated or misordered stages")
    seam = replace(_face_inputs()[1], read=Read("left_trace", 1, "same_seam_cell"))
    expected = {"reconstruct": (_reconstruct().inputs,), "face": (_face_inputs(), (_face_inputs()[0], seam)),
                "physical": (_physical(Fraction(1, 2)).inputs,), "boundary": (_boundary().inputs,),
                "update": (_UPDATE_INPUTS,)}
    for stage in graph.stages:
        require(stage.inputs in expected[stage.name], f"Invalid typed inputs or spatial reads for {stage.name}")
        types = {arg.name: arg.type for arg in stage.inputs}
        for node in stage.nodes:
            require(isinstance(node.name, str) and node.name.isascii() and node.name.isidentifier()
                    and node.name not in types, f"Invalid or duplicate node {stage.name}.{node.name}")
            if node.op == "const":
                require(node.type == "scalar" and node.args in (("0",), ("1/4",), ("1/2",), ("1",)),
                        f"Invalid constant in {stage.name}")
            else:
                require(node.op in OPS, f"Unknown operation {node.op}")
                args, result = OPS[node.op]
                require(tuple(types.get(arg) for arg in node.args) == args and node.type == result,
                        f"Missing, cyclic or mistyped operands for {stage.name}.{node.name}")
            types[node.name] = node.type
        require(tuple(out.name for out in stage.outputs) == _OUTPUT_ORDER[stage.name]
                and all(types.get(out.node) == "scalar" for out in stage.outputs),
                f"Missing, duplicated or mistyped outputs for {stage.name}")


def evaluate(stage, inputs):
    """Evaluate one stage over exact real rationals and Boolean inputs."""
    require(set(inputs) == {item.name for item in stage.inputs}, f"Missing or extra inputs for {stage.name}")
    env = {item.name: (inputs[item.name] if item.type == "bool" else Fraction(inputs[item.name]))
           for item in stage.inputs}
    operations = {"add": Fraction.__add__, "sub": Fraction.__sub__, "mul": Fraction.__mul__,
                  "abs": abs, "fmax": max, "lt": Fraction.__lt__, "gt": Fraction.__gt__,
                  "select": lambda b, x, y: x if b else y}
    for node in stage.nodes:
        env[node.name] = (Fraction(node.args[0]) if node.op == "const"
                          else operations[node.op](*(env[arg] for arg in node.args)))
    return {out.name: env[out.node] for out in stage.outputs}


def mutate_graph(graph, kind):
    """Build one typed negative control for executable verification."""
    validate(graph)
    partition, node_name = {"sign": ("face", "flux"), "dissipation": ("face", "loss"),
                            "limiter": ("reconstruct", "lo_positive"),
                            "open_face": ("boundary", "incoming_first"), "seam": ("face", None),
                            "update": ("update", "divergence")}[kind]
    stage = graph.stage(partition)
    if kind == "seam":
        a, b = stage.inputs
        changed = replace(stage, inputs=(a, replace(b, read=replace(b.read, wrap="same_seam_cell"))))
    else:
        node = stage.node(node_name)
        if kind == "sign":
            mutation = replace(node, op="add")
        elif kind == "dissipation":
            mutation = replace(node, args=("quarter", node.args[1]))
        elif kind == "limiter":
            mutation = replace(node, op="lt")
        elif kind == "open_face":
            mutation = replace(node, args=(*node.args[:2], "physical_right"))
        else:
            mutation = replace(node, args=node.args[::-1])
        changed = replace(stage, nodes=tuple(mutation if item is node else item for item in stage.nodes))
    mutant = replace(graph, stages=tuple(changed if item is stage else item for item in graph.stages))
    validate(mutant)
    return mutant


def _sha(bytes_):
    return hashlib.sha256(bytes_).hexdigest()


def _coefficient_record(coefficients):
    return [{"monomial": term, "coefficient": value} for term, value in coefficients]


def manifest_bytes():
    import bg_emit_c
    import bg_emit_lean

    result = search()
    graph = result.graph
    generated = {C_SOURCE: bg_emit_c.render(graph).encode("utf-8"),
                 LEAN_SOURCE: bg_emit_lean.render(graph).encode("utf-8")}
    for path, source in generated.items():
        target = ROOT / path
        require(target.is_file() and target.read_bytes() == source, f"Generated source differs from {path}")
    pinned = ("docs/BURGERS-SYNTHESIS-PRD.md", "lean-toolchain", "solver/burgers.c",
              "solver/burgers.h", "solver/burgers_internal.h", "solver/burgers_spatial.h",
              "CourantKernel/BurgersLine.lean", "CourantKernel/BurgersEvolution.lean",
              "Tests/R36Signatures.lean", "Tests/BurgersDeployment.lean", "specs/R36-STATEMENTS-v1.txt",
              "tools/bg_synthesis.py", "tools/bg_emit_c.py", "tools/bg_emit_lean.py",
              "benchmarks/lanyon/bg_generated/test_synthesis.py")
    heldout, other_coefficients = heldout_algebra()
    return canonical_bytes({
        "format": 1,
        "specification": asdict(Specification()),
        "search": {"selected": result.selected, "candidates": [asdict(c) for c in result.candidates],
                   "equations": ["conservative face difference equals incoming plus outgoing minus and volume",
                                 "equal-trace consistency for every speed atom"],
                   "coefficient_matching": "exact rational Gaussian elimination with unique pivots",
                   "basis": BASIS, "unknown_speed": "independent s per face",
                   "coefficients": _coefficient_record(result.coefficients),
                   "cost": {"scope": "steady periodic interior per cell", "operations": COST,
                            "scratch_read": 1, "scratch_write": 1,
                            "common_state_io": "excluded", "boundary_work": "excluded from ranking",
                            "tie_break": ["total cost", "lexicographic candidate name"]}},
        "heldout": {"flux_coefficient": heldout, "coefficients": _coefficient_record(other_coefficients),
                    "checked": ["factored", "expanded"], "algebra_only": True},
        "graph_sha256": _sha(graph.canonical_bytes()),
        "generated_sha256": {path: _sha(source) for path, source in generated.items()},
        "sources_sha256": {path: _sha((ROOT / path).read_bytes()) for path in pinned},
    })


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=MANIFEST)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    try:
        encoded = manifest_bytes()
        if args.check:
            require(args.output.is_file() and args.output.read_bytes() == encoded,
                    f"Generated synthesis manifest differs from {args.output}")
        else:
            args.output.write_bytes(encoded)
    except (ValueError, OSError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    # Use the same module identity as both emitters for typed inputs.
    from bg_synthesis import main as generate_manifest

    generate_manifest()
