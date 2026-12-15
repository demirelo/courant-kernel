"""Check a signed linear system and synthesize its ordered scalar wave graph."""

from dataclasses import asdict, dataclass, replace
from fractions import Fraction
import json
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[1]
RATIONAL = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]+)?|[0-9]+/[1-9][0-9]*)")
ARITY = {"const": 0, "add": 2, "sub": 2, "mul": 2, "neg": 1, "minmod": 2}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def canonical_bytes(value):
    return (json.dumps(value, indent=2, sort_keys=True, allow_nan=False,
                       default=lambda q: str(q) if isinstance(q, Fraction) else _bad_json(q)) + "\n").encode()


def _bad_json(value):
    raise TypeError(f"Cannot serialize {type(value).__name__}")


def _unique(pairs):
    result = {}
    for name, value in pairs:
        require(name not in result, f"Duplicate JSON key: {name}")
        result[name] = value
    return result


def _inexact(token):
    raise ValueError(f"Use a rational string or integer for {token}")


def _rational(value):
    if type(value) is int:
        return Fraction(value)
    require(isinstance(value, str) and len(value) <= 128 and RATIONAL.fullmatch(value),
            f"Invalid rational matrix entry: {value!r}")
    return Fraction(value)


@dataclass(frozen=True)
class Spec:
    matrices: tuple

    @property
    def dimensions(self):
        return len(self.matrices)

    @property
    def components(self):
        return len(self.matrices[0])


@dataclass(frozen=True)
class Block:
    i: int
    j: int | None
    sign: int


def parse_spec(source):
    require(isinstance(source, (str, bytes)) and len(source) <= 16_384, "Matrix JSON exceeds the size limit")
    doc = json.loads(source, object_pairs_hook=_unique, parse_float=_inexact, parse_constant=_inexact)
    require(isinstance(doc, dict) and set(doc) == {"version", "matrices"}
            and type(doc["version"]) is int and doc["version"] == 1, "Expected matrix specification version 1")
    axes = doc["matrices"]
    require(isinstance(axes, list) and 1 <= len(axes) <= 2, "Expected one or two axis matrices")
    require(isinstance(axes[0], list) and 1 <= len(axes[0]) <= 6, "Expected one to six components")
    count = len(axes[0])
    for matrix in axes:
        require(isinstance(matrix, list) and len(matrix) == count and
                all(isinstance(row, list) and len(row) == count for row in matrix),
                "Every axis matrix must be square with the same component count")
    spec = Spec(tuple(tuple(tuple(map(_rational, row)) for row in axis) for axis in axes))
    for matrix in spec.matrices:
        _blocks(matrix, count)
    return spec


def load_spec(path):
    with Path(path).open("rb") as stream:
        return parse_spec(stream.read(16_385))


def _blocks(matrix, n):
    require(len(matrix) == n and all(len(row) == n for row in matrix), "Invalid axis matrix dimensions")
    require(all(type(value) in (int, Fraction) and value in (-1, 0, 1)
                for row in matrix for value in row), "Matrix entries must belong to {-1,0,1}")
    require(all(matrix[i][j] == matrix[j][i] for i in range(n) for j in range(n)), "Matrix must be symmetric")
    blocks = []
    for i, row in enumerate(matrix):
        support = [j for j, x in enumerate(row) if x]
        require(len(support) <= 1, "Matrix must be a signed partial permutation")
        if not support:
            blocks.append(Block(i, None, 0))
            continue
        j, = support
        if i <= j:
            blocks.append(Block(i, j if i < j else None, int(row[j])))
    return tuple(blocks)


def _product(a, b):
    return tuple(tuple(sum(u * v for u, v in zip(row, col, strict=True)) for col in zip(*b, strict=True))
                 for row in a)


def _matrix(n, rule):
    return tuple(tuple(Fraction(rule(i, j)) for j in range(n)) for i in range(n))


@dataclass(frozen=True)
class Representation:
    negative: tuple
    stationary: tuple
    positive: tuple
    encode: tuple
    decode: tuple
    eigenvalues: tuple


def _representation(matrix, blocks):
    n = len(matrix)
    identity = _matrix(n, lambda i, j: i == j)
    square = _product(matrix, matrix)
    require(_product(square, matrix) == matrix, "Axis fails A³ = A")
    negative = _matrix(n, lambda i, j: (square[i][j] - matrix[i][j]) * Fraction(1, 2))
    positive = _matrix(n, lambda i, j: (square[i][j] + matrix[i][j]) * Fraction(1, 2))
    stationary = _matrix(n, lambda i, j: identity[i][j] - square[i][j])
    zero = _matrix(n, lambda _i, _j: 0)
    projections = (negative, stationary, positive)
    for pi in projections:
        for pj in projections:
            require(_product(pi, pj) == (pi if pi is pj else zero), "Invalid exact spectral projectors")
    require(_matrix(n, lambda i, j: sum(p[i][j] for p in projections)) == identity,
            "Exact projectors fail to resolve the identity")
    require(_matrix(n, lambda i, j: positive[i][j] - negative[i][j]) == matrix,
            "Invalid reconstruction of signed flux")

    b = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    inv = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    speeds = [0] * n
    for block in blocks:
        i, j, s = block.i, block.j, block.sign
        if j is None:
            b[i][i] = inv[i][i] = Fraction(1)
            speeds[i] = s
        else:
            b[i][i] = b[j][i] = Fraction(1, 2)
            b[i][j], b[j][j] = Fraction(s, 2), Fraction(-s, 2)
            inv[i][i] = inv[i][j] = Fraction(1)
            inv[j][i], inv[j][j] = Fraction(s), Fraction(-s)
            speeds[i], speeds[j] = 1, -1
    encode, decode = tuple(map(tuple, b)), tuple(map(tuple, inv))
    diag = _matrix(n, lambda i, j: speeds[i] if i == j else 0)
    require(_product(encode, decode) == _product(decode, encode) == identity, "Basis does not invert")
    require(_product(encode, matrix) == _product(diag, encode), "Basis does not diagonalize the matrix")
    for speed, projection in zip((-1, 0, 1), projections, strict=True):
        active = _matrix(n, lambda i, j: i == j and speeds[i] == speed)
        require(_product(decode, _product(active, encode)) == projection, "Basis gives a different projector")
    return Representation(negative, stationary, positive, encode, decode, tuple(speeds))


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


@dataclass(frozen=True)
class Axis:
    matrix: tuple
    blocks: tuple[Block, ...]
    representation: Representation
    stages: tuple[Stage, ...]

    def stage(self, name):
        return next(stage for stage in self.stages if stage.name == name)


@dataclass(frozen=True)
class Candidate:
    name: str
    cost: int


@dataclass(frozen=True)
class Graph:
    spec: Spec
    axes: tuple[Axis, ...]
    stages: tuple[Stage, ...]
    candidates: tuple[Candidate, ...]
    selected: str

    def stage(self, name):
        return next(stage for stage in self.stages if stage.name == name)

    def canonical_bytes(self):
        validate(self, exact_order=True)
        return canonical_bytes({"version": 1, "layout": "y,x,component", **asdict(self)})


def _scalar(name):
    return (name,)


def _op(name, *args):
    return (name, *args)


def _signed(s, term):
    return term if s == 1 else _op("neg", term)


def _difference(a, b):
    return _op("sub", a, b)


def _sum(a, b):
    return _op("add", a, b)


_ZERO = _op("const", "0")


def _half(a):
    return _op("mul", _op("const", "1/2"), a)


def _field(name, n):
    return tuple(_scalar(f"{name}_{i}") for i in range(n))


def _coords(q, block):
    i, j, s = block.i, block.j, block.sign
    if j is None:
        return (q[i],)
    a, b = q[i], _signed(s, q[j])
    return _half(_sum(a, b)), _half(_difference(a, b))


def _undo(z, block):
    if block.j is None:
        return z
    h, l = z
    return _sum(h, l), _signed(block.sign, _difference(h, l))


def _restage(edges, names):
    return {f"{name}_{i}": value for name, values in zip(names, edges, strict=True) for i, value in enumerate(values)}


def _reconstruct(blocks, n):
    b, c, a = (_field(name, n) for name in ("before", "center", "after"))
    lo, hi = [None] * n, [None] * n
    for block in blocks:
        coords = tuple(_coords(q, block) for q in (b, c, a))
        ll, rr = [], []
        for left, middle, right in zip(*coords, strict=True):
            h = _half(_op("minmod", _difference(middle, left), _difference(right, middle)))
            ll.append(_difference(middle, h))
            rr.append(_sum(middle, h))
        indexes = (block.i,) if block.j is None else (block.i, block.j)
        for k, l_trace, r_trace in zip(indexes, _undo(tuple(ll), block), _undo(tuple(rr), block), strict=True):
            lo[k], hi[k] = l_trace, r_trace
    return _restage((lo, hi), ("lo", "hi"))


def _waves(blocks, n):
    l, r = _field("left", n), _field("right", n)
    jump = tuple(_difference(b, a) for a, b in zip(l, r, strict=True))
    minus, plus = [_ZERO] * n, [_ZERO] * n
    for block in blocks:
        i, j, s = block.i, block.j, block.sign
        if j is None:
            if s == 1:
                plus[i] = jump[i]
            if s == -1:
                minus[i] = _signed(-1, jump[i])
        else:
            h, l = _coords(jump, block)
            minus[i], minus[j] = _signed(-1, l), _signed(s, l)
            plus[i], plus[j] = h, _signed(s, h)
    return _restage((minus, plus), ("minus", "plus"))


def _internal(blocks, n):
    lo, hi = _field("lo", n), _field("hi", n)
    jump = tuple(_difference(b, a) for a, b in zip(lo, hi, strict=True))
    change = [_ZERO] * n
    for block in blocks:
        i, j, s = block.i, block.j, block.sign
        if j is not None:
            change[i], change[j] = _signed(s, jump[j]), _signed(s, jump[i])
        elif s:
            change[i] = _signed(s, jump[i])
    return _restage((change,), ("internal",))


def _axis_ops(blocks, n):
    return (
        ("reconstruct", ("before", "center", "after"), _reconstruct(blocks, n)),
        ("waves", ("left", "right"), _waves(blocks, n)),
        ("internal", ("lo", "hi"), _internal(blocks, n)),
    )


def _global_ops(spec):
    n = spec.components
    incoming, internal, outgoing = (_field(name, n) for name in ("incoming", "internal", "outgoing"))
    directional = tuple(_sum(_sum(a, b), c) for a, b, c in zip(incoming, internal, outgoing, strict=True))
    base = _field("base", n)
    change_x = tuple(_op("mul", _scalar("scale_x"), q) for q in _field("change_x", n))
    euler_fields = ("base", "change_x", "scale_x")
    change = change_x
    if spec.dimensions == 2:
        euler_fields += ("change_y", "scale_y")
        change_y = tuple(_op("mul", _scalar("scale_y"), q) for q in _field("change_y", n))
        change = tuple(_sum(x, y) for x, y in zip(change_x, change_y, strict=True))
    update = tuple(_difference(a, b) for a, b in zip(base, change, strict=True))
    blend = tuple(_half(_sum(a, b)) for a, b in zip(base, _field("second", n), strict=True))
    return (
        ("directional", ("incoming", "internal", "outgoing"), _restage((directional,), ("change",))),
        ("euler", euler_fields, _restage((update,), ("out",))),
        ("blend", ("base", "second"), _restage((blend,), ("out",))),
    )


def _input_names(fields, n):
    return tuple(name for field in fields for name in (
        (field,) if field.startswith("scale_") else tuple(f"{field}_{i}" for i in range(n))
    ))


def _lower(ops, n, sharing):
    name, fields, roots = ops
    args = tuple(map(Input, _input_names(fields, n)))
    nodes = []
    seen = {}

    def emit(tree):
        if len(tree) == 1:
            return tree[0]
        if sharing and tree in seen:
            return seen[tree]
        op, *children = tree
        operands = tuple(children) if op == "const" else tuple(emit(child) for child in children)
        v = f"v{len(nodes)}"
        nodes.append(Node(v, "scalar", op, operands))
        seen[tree] = v
        return v

    outputs = tuple(Output(out, emit(tree)) for out, tree in roots.items())
    return Stage(name, args, tuple(nodes), outputs)


def _trees(stage):
    env = {i.name: _scalar(i.name) for i in stage.inputs}
    for node in stage.nodes:
        env[node.name] = ((node.op, *node.args) if node.op == "const" else
                          (node.op, *(env[a] for a in node.args)))
    return {out.name: env[out.node] for out in stage.outputs}


def synthesize(spec):
    require(isinstance(spec, Spec) and 1 <= spec.dimensions <= 2 and 1 <= spec.components <= 6,
            "Invalid matrix system")
    n = spec.components
    axes = []
    ops = _global_ops(spec)
    for matrix in spec.matrices:
        blocks = _blocks(matrix, n)
        axes.append((matrix, blocks, _representation(matrix, blocks), _axis_ops(blocks, n)))

    def candidate(sharing):
        lowered_axes = tuple(Axis(a, b, r, tuple(_lower(op, n, sharing) for op in stages))
                             for a, b, r, stages in axes)
        return lowered_axes, tuple(_lower(op, n, sharing) for op in ops)

    def cost(schedule):
        lowered_axes, shared_stages = schedule
        stages = tuple(s for axis in lowered_axes for s in axis.stages) + shared_stages
        return sum(node.op != "const" for stage in stages for node in stage.nodes)

    schedules = {"expanded": candidate(False), "ordered_sharing": candidate(True)}
    reports = []
    for name, schedule in schedules.items():
        reports.append(Candidate(name, cost(schedule)))
        for axis, (_, _, _, ordered) in zip(schedule[0], axes, strict=True):
            require(all(_trees(stage) == op[2] for stage, op in zip(axis.stages, ordered, strict=True)),
                    "Search changed the axis's ordered arithmetic")
        require(all(_trees(stage) == op[2] for stage, op in zip(schedule[1], ops, strict=True)),
                "Search changed the update's ordered arithmetic")
    require(len({r.cost for r in reports}) == 2, "Search needs distinct eligible costs")
    winner = min(reports, key=lambda r: (r.cost, r.name))
    g = Graph(spec, *schedules[winner.name], tuple(reports), winner.name)
    validate(g, exact_order=True)
    for axis in g.axes:
        _check_linear_terms(axis)
    return g


def _validate_stages(stages, ops, n, exact_order):
    require(tuple(s.name for s in stages) == tuple(op[0] for op in ops), "Missing or misordered wave stages")
    for stage, (_, fields, roots) in zip(stages, ops, strict=True):
        require(stage.inputs == tuple(map(Input, _input_names(fields, n))), f"Wrong inputs for {stage.name}")
        names = set(i.name for i in stage.inputs)
        for node in stage.nodes:
            require(re.fullmatch(r"v[0-9]+", node.name) and node.name not in names and node.type == "scalar",
                    f"Invalid node in {stage.name}")
            require((node.args in (("0",), ("1/2",))) if node.op == "const" else
                    (node.op in ARITY and len(node.args) == ARITY[node.op] and all(a in names for a in node.args)),
                    f"Invalid operand in {stage.name}.{node.name}")
            names.add(node.name)
        require(tuple(out.name for out in stage.outputs) == tuple(roots)
                and all(o.node in names for o in stage.outputs), f"Wrong output slots for {stage.name}")
        if exact_order:
            require(_trees(stage) == roots, f"Wrong selected operation order in {stage.name}")


def validate(graph, *, exact_order=False):
    n = graph.spec.components
    require(1 <= n <= 6 and 1 <= graph.spec.dimensions == len(graph.axes) <= 2, "Wrong compiled shape")
    for axis, matrix in zip(graph.axes, graph.spec.matrices, strict=True):
        blocks = _blocks(matrix, n)
        require(axis.matrix == matrix and axis.blocks == blocks
                and axis.representation == _representation(matrix, blocks), "Wrong matrix, basis or projectors")
        _validate_stages(axis.stages, _axis_ops(blocks, n), n, exact_order)
    _validate_stages(graph.stages, _global_ops(graph.spec), n, exact_order)


def mutate_graph(graph, kind):
    """Change a live scalar expression while retaining the original checked matrix."""
    validate(graph, exact_order=True)
    n = graph.spec.components
    axes = list(graph.axes)
    if kind not in {"sign", "direction", "internal", "mixed", "order", "left_right"}:
        raise ValueError(f"Unknown graph mutation: {kind}")
    if kind == "order":
        name, fields, _ = _global_ops(graph.spec)[0]
        incoming, internal, outgoing = (_field(field, n) for field in fields)
        reassociated = tuple(_sum(a, _sum(b, c)) for a, b, c in zip(incoming, internal, outgoing, strict=True))
        stage = _lower((name, fields, _restage((reassociated,), ("change",))), n, True)
        return replace(graph, stages=(stage, *graph.stages[1:]))
    if kind == "direction" and len(axes) == 2 and axes[0].matrix != axes[1].matrix:
        stages_x, stages_y = axes[0].stages, axes[1].stages
        axes[0] = replace(axes[0], stages=stages_y)
        axes[1] = replace(axes[1], stages=stages_x)
        return replace(graph, axes=tuple(axes))
    for index, axis in enumerate(axes):
        ops = list(_axis_ops(axis.blocks, n))
        if kind == "mixed":
            same = next(((l, r) for l in axis.blocks for r in axis.blocks
                         if l.i < r.i and l.j is None and r.j is None and l.sign == r.sign), None)
            if same is None:
                continue
            l, r = same
            blocks = tuple(b for b in axis.blocks if b not in same) + (Block(l.i, r.i, 1),)
            ops[0] = (*ops[0][:2], _reconstruct(blocks, n))
        elif kind in ("direction", "left_right") and any(b.sign for b in axis.blocks):
            stage = axis.stage("waves")
            swap = {f"{l}_{i}": f"{r}_{i}" for l, r in (("left", "right"), ("right", "left")) for i in range(n)}
            rows = tuple(replace(v, args=tuple(swap.get(a, a) for a in v.args)) for v in stage.nodes)
            axes[index] = replace(axis, stages=(axis.stages[0], replace(stage, nodes=rows), axis.stages[2]))
            return replace(graph, axes=tuple(axes))
        elif kind == "sign" and any(b.sign for b in axis.blocks):
            roots = dict(ops[1][2])
            live = next(name for name, term in roots.items() if term != _ZERO)
            roots[live] = _op("neg", roots[live])
            ops[1] = (*ops[1][:2], roots)
        elif kind == "internal" and any(b.sign for b in axis.blocks):
            ops[2] = (*ops[2][:2], dict.fromkeys(ops[2][2], _ZERO))
        else:
            continue
        axes[index] = replace(axis, stages=tuple(_lower(op, n, True) for op in ops))
        return replace(graph, axes=tuple(axes))
    raise ValueError(f"No active target for {kind} mutation")


def evaluate(stage, inputs):
    """Evaluate a graph partition over exact rationals for independent test probes."""
    require(set(inputs) == {i.name for i in stage.inputs}, f"Wrong scalar inputs for {stage.name}")
    values = {name: Fraction(value) for name, value in inputs.items()}
    for node in stage.nodes:
        operands = tuple(values[a] for a in node.args) if node.op != "const" else tuple(map(Fraction, node.args))
        values[node.name] = {
            "const": lambda x: x, "add": lambda a, b: a + b, "sub": lambda a, b: a - b,
            "mul": lambda a, b: a * b, "neg": lambda x: -x,
            "minmod": lambda a, b: min(a, b) if a > 0 and b > 0 else
                                   max(a, b) if a < 0 and b < 0 else Fraction(0),
        }[node.op](*operands)
    return {o.name: values[o.node] for o in stage.outputs}


def _check_linear_terms(axis):
    """Compare emitted linear wave and internal maps to matrix columns."""
    size = len(axis.matrix)
    for column in range(size):
        for side in ("left", "right"):
            args = {f"{name}_{i}": int(side == name and i == column)
                    for name in ("left", "right") for i in range(size)}
            values = evaluate(axis.stage("waves"), args)
            sign = 1 if side == "right" else -1
            for row in range(size):
                require(values[f"minus_{row}"] == -sign * axis.representation.negative[row][column]
                        and values[f"plus_{row}"] == sign * axis.representation.positive[row][column],
                        "Emitted signed waves differ from the polynomial projections")
        args = {f"{name}_{i}": int(name == "hi" and i == column)
                for name in ("lo", "hi") for i in range(size)}
        values = evaluate(axis.stage("internal"), args)
        require(all(values[f"internal_{row}"] == axis.matrix[row][column] for row in range(size)),
                "Emitted internal term differs from the physical matrix")
