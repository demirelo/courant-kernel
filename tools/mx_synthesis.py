"""Synthesize the normalized Maxwell axis operators from exact flux matrices."""

import argparse
from dataclasses import asdict, dataclass, replace
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
import hashlib
import json
from pathlib import Path


COMPONENTS = ("ex", "ey", "ez", "bx", "by", "bz")
AXES = ("x", "y")
N = len(COMPONENTS)
IDENTITY = tuple(tuple(int(i == j) for j in range(N)) for i in range(N))
ZERO = tuple((0,) * N for _ in range(N))
SCALAR_COST = {"const": 0, "add": 1, "sub": 1, "mul": 1, "neg": 1, "min": 1, "max": 1}
ARITY = {"const": 1, "add": 2, "sub": 2, "mul": 2, "neg": 1, "min": 2, "max": 2}
LITERALS = {"0": Fraction(0), "1/2": Fraction(1, 2), "-1/2": Fraction(-1, 2)}

PARTITIONS = {"reconstruct": (("before", -1), ("center", 0), ("after", 1)),
              "waves": (("left", 0), ("right", 1)),
              "volume": (("left", 0), ("right", 0))}
OUTPUTS = {"reconstruct": ("left", "right"), "waves": ("minus", "plus"), "volume": ("volume",)}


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


def _transpose(a):
    return tuple(zip(*a, strict=True))


def _matmul(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, col, strict=True)) for col in _transpose(b))
                 for row in a)


def _matvec(a, v):
    return tuple(sum(x * y for x, y in zip(row, v, strict=True)) for row in a)


def _combine(a, b, sign, divisor=1):
    return tuple(tuple(Fraction(x + sign * y, divisor) for x, y in zip(row, col, strict=True))
                 for row, col in zip(a, b, strict=True))


def _inverse(rows):
    work = [list(map(Fraction, row + identity)) for row, identity in zip(rows, IDENTITY, strict=True)]
    for i in range(N):
        candidates = [j for j in range(i, N) if work[j][i] != 0]
        require(bool(candidates), "Eigenbasis is singular")
        j = candidates[0]
        work[i], work[j] = work[j], work[i]
        pivot = work[i][i]
        work[i] = [x / pivot for x in work[i]]
        for j, row in enumerate(work):
            if i != j:
                factor = row[i]
                work[j] = [x - factor * y for x, y in zip(row, work[i], strict=True)]
    return tuple(tuple(row[N:]) for row in work)


def reference_flux(axis, q):
    """Independent signed flux convention on (Ex, Ey, Ez, Bx, By, Bz)."""
    ex, ey, ez, bx, by, bz = q
    if axis == "x":
        return 0, bz, -by, 0, -ez, ey
    if axis == "y":
        return -bz, 0, bx, ez, 0, -ex
    if axis == "z":
        return by, -bx, 0, -ey, ex, 0
    raise ValueError(f"Unknown axis: {axis}")


def _cross_entry(normal, row, col):
    if len({normal, row, col}) != 3:
        return 0
    return 1 if (normal, col, row) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)) else -1


def _physical_flux_matrix(normal):
    # E flux is -n×B, and B flux is n×E.
    return tuple(tuple(0 if i // 3 == j // 3 else
                       (1 if i >= 3 else -1) * _cross_entry(normal, i % 3, j % 3)
                       for j in range(N)) for i in range(N))


def physical_matrices():
    return {axis: _physical_flux_matrix(k) for k, axis in enumerate(AXES)}


def heldout_matrix():
    # Cycle x→z, y→x, z→y in both electric and magnetic coordinates.
    columns = (1, 2, 0, 4, 5, 3)
    x = physical_matrices()["x"]
    return tuple(tuple(x[i][j] for j in columns) for i in columns)


def validate_matrix(axis, matrix):
    require(isinstance(matrix, (tuple, list)) and len(matrix) == N and
            all(isinstance(row, (tuple, list)) and len(row) == N for row in matrix),
            f"{axis} flux must be a full 6 by 6 signed matrix")
    require(all(type(value) is int and value in (-1, 0, 1) for row in matrix for value in row),
            f"Unsupported flux coefficient for {axis}")
    matrix = tuple(tuple(row) for row in matrix)
    require(_transpose(matrix) == tuple(reference_flux(axis, column) for column in IDENTITY),
            f"Flux matrix violates the signed Maxwell convention for {axis}")
    return matrix


def projectors(a):
    squared = _matmul(a, a)
    minus = _combine(squared, a, -1, 2)
    zero = _combine(IDENTITY, squared, -1)
    plus = _combine(squared, a, 1, 2)
    matrices = (minus, zero, plus)
    for i, p in enumerate(matrices):
        for j, q in enumerate(matrices):
            require(_matmul(p, q) == (p if i == j else ZERO), "Projectors violate idempotence or orthogonality")
    require(_combine(_combine(minus, zero, 1), plus, 1) == IDENTITY and _combine(plus, minus, -1) == a,
            "Projectors do not recover the identity and flux matrix")
    return matrices


def _support(row):
    return tuple(i for i, val in enumerate(row) if val)


def _left_action(row, matrix):
    return _matvec(_transpose(matrix), row)


def _moving_row(row):
    support = _support(row)
    return len(support) == 2 and support[0] < 3 <= support[1] and row[support[0]] == 1


def sparse_eigenbasis(matrix):
    """Enumerate candidates rather than inferring pairs from a known axis."""
    possible = {-1: [], 0: [], 1: []}
    for row in product((-1, 0, 1), repeat=N):
        support = _support(row)
        if not support or row[support[0]] != 1:
            continue
        applied = _left_action(row, matrix)
        for speed in possible:
            if applied == tuple(speed * value for value in row):
                possible[speed].append(row)
    basis = []
    for speed, rows in possible.items():
        require(bool(rows), f"No primitive eigenvector for speed {speed}")
        minimum = min(len(_support(row)) for row in rows)
        wanted = [row for row in rows if len(_support(row)) == minimum and
                  (len(_support(row)) == 1 if speed == 0 else _moving_row(row))]
        require(len(wanted) == 2 and len({_support(row) for row in wanted}) == 2,
                f"Speed {speed} needs two independent minimum-support eigenvectors")
        basis.extend((speed, row) for row in sorted(wanted, key=_support))
    return tuple(basis)


def validate_basis(matrix, basis):
    require(len(basis) == N and all(speed in (-1, 0, 1) and len(row) == N and
                                   all(type(value) is int and value in (-1, 0, 1) for value in row)
                                   for speed, row in basis), "Invalid eigenbasis dimensions or coefficients")
    require(set(basis) == set(sparse_eigenbasis(matrix)), "Eigenbasis must use the normalized minimum-support rows")
    matrix_left = tuple(row for _, row in basis)
    inverse = _inverse(matrix_left)
    require(_matmul(matrix_left, inverse) == IDENTITY and _matmul(inverse, matrix_left) == IDENTITY,
            "Invalid exact inverse")
    return inverse


@dataclass(frozen=True)
class Input:
    name: str
    type: str
    field: str
    component: str
    offset: int
    wrap: str = "periodic"


@dataclass(frozen=True)
class Node:
    name: str
    type: str
    op: str
    args: tuple[str, ...]


@dataclass(frozen=True)
class Output:
    name: str
    field: str
    component: str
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
class Candidate:
    permutation: tuple[int, ...]
    operation_order: bool
    cost: tuple[int, ...] | None
    unshared_cost: tuple[int, ...] | None


@dataclass(frozen=True)
class Axis:
    name: str
    matrix: tuple
    basis: tuple
    inverse: tuple
    projectors: tuple
    stages: tuple[Stage, ...]
    candidates: tuple[Candidate, ...]
    chosen: tuple[int, ...]
    sharing: str

    def stage(self, name):
        return next(stage for stage in self.stages if stage.name == name)


@dataclass(frozen=True)
class Graph:
    axes: tuple[Axis, ...]

    def axis(self, name):
        return next(axis for axis in self.axes if axis.name == name)

    def canonical_bytes(self):
        validate(self)
        axes = [{"name": axis.name, "matrix": axis.matrix, "basis": axis.basis,
                 "inverse": axis.inverse, "projectors": axis.projectors,
                 "stages": [asdict(stage) for stage in axis.stages]} for axis in self.axes]
        return canonical_bytes({"format": 1, "components": COMPONENTS, "axes": axes})


class _Builder:
    def __init__(self, partition):
        self.name = partition
        self.inputs = tuple(Input(f"{field}_{component}", "scalar", field, component, offset)
                            for field, offset in PARTITIONS[partition] for component in COMPONENTS)
        self.nodes = []
        self.roots = []
        self._common = {}

    def op(self, name, op, *args):
        # Do not sort arguments or simplify arithmetic on zero.
        if (op, args) not in self._common:
            self.nodes.append(Node(name, "scalar", op, args))
            self._common[op, args] = name
        return self._common[op, args]

    def output(self, field, component, node):
        self.roots.append(Output(f"{field}_{component}", field, component, node))

    def finish(self):
        return Stage(self.name, self.inputs, tuple(self.nodes), tuple(self.roots))


def _encode(builder, field, k, row):
    i, j = _support(row)
    first = f"{field}_{COMPONENTS[i]}"
    second = f"{field}_{COMPONENTS[j]}"
    return builder.op(f"{field}_mode{k}", "add" if row[j] == 1 else "sub", first, second)


def _reconstruct(basis, inverse):
    b = _Builder("reconstruct")
    z = b.op("zero", "const", "0")
    half = b.op("half", "const", "1/2")
    traces = {"left": {}, "right": {}}
    for k, (speed, row) in enumerate(basis):
        if speed == 0:
            continue
        before, center, after = (_encode(b, field, k, row) for field in ("before", "center", "after"))
        a = b.op(f"a{k}", "sub", center, before)
        d = b.op(f"b{k}", "sub", after, center)
        lo = b.op(f"lo{k}", "min", a, d)
        hi = b.op(f"hi{k}", "max", a, d)
        positive = b.op(f"positive{k}", "max", z, lo)
        negative = b.op(f"negative{k}", "min", z, hi)
        limited = b.op(f"limited{k}", "add", positive, negative)
        slope = b.op(f"half_slope{k}", "mul", half, limited)
        traces["left"][k] = b.op(f"left_mode{k}", "sub", center, slope)
        traces["right"][k] = b.op(f"right_mode{k}", "add", center, slope)

    for field in OUTPUTS["reconstruct"]:
        for component, inverse_row in zip(COMPONENTS, inverse, strict=True):
            weights = [(basis[k][0], k, value) for k, value in enumerate(inverse_row) if value]
            if len(weights) == 1:
                # The removed coordinate belongs only to the stationary subspace.
                require(weights[0][0] == 0 and weights[0][2] == 1,
                        "Longitudinal coordinate must decode from a stationary singleton")
                b.output(field, component, z)
                continue
            # Scan the actual inverse columns from right to left. Basis
            # permutations can change the sum operands seen by the order gate.
            first, second = reversed(weights)
            require({first[0], second[0]} == {-1, 1} and abs(first[2]) == abs(second[2]) == Fraction(1, 2),
                    "Expected matching moving columns in inverse")
            if first[2] == second[2] == Fraction(1, 2):
                op = "add"
            else:
                require(first[2] == -second[2], "Unsupported inverse weight")
                op = "sub"
                if first[2] < 0:
                    first, second = second, first
            combined = b.op(f"{field}_{component}_decode", op, traces[field][first[1]], traces[field][second[1]])
            b.output(field, component, b.op(f"{field}_{component}_half", "mul", half, combined))
    return b.finish()


def _flux(b, matrix, values, prefix, zero):
    result = []
    for cmp, row in zip(COMPONENTS, matrix, strict=True):
        support = _support(row)
        if not support:
            result.append(zero)
        else:
            j, = support
            result.append(values[j] if row[j] == 1 else b.op(f"{prefix}_{cmp}", "neg", values[j]))
    return tuple(result)


def _waves(matrix):
    b = _Builder("waves")
    z = b.op("zero", "const", "0")
    half = b.op("half", "const", "1/2")
    neg_half = b.op("neg_half", "const", "-1/2")
    jump = tuple(b.op(f"jump_{c}", "sub", f"right_{c}", f"left_{c}") for c in COMPONENTS)
    flux = _flux(b, matrix, jump, "flux_jump", z)
    for field, op, factor in (("minus", "sub", neg_half), ("plus", "add", half)):
        for c, q, a in zip(COMPONENTS, jump, flux, strict=True):
            split = b.op(f"{field}_{c}_split", op, q, a)
            b.output(field, c, b.op(f"{field}_{c}_wave", "mul", factor, split))
    return b.finish()


def _volume(matrix):
    b = _Builder("volume")
    z = b.op("zero", "const", "0")
    left, right = (_flux(b, matrix, tuple(f"{field}_{c}" for c in COMPONENTS), field + "_flux", z)
                   for field in ("left", "right"))
    for c, a, d in zip(COMPONENTS, left, right, strict=True):
        b.output("volume", c, b.op(f"volume_{c}_difference", "sub", d, a))
    return b.finish()


def _trees(stage):
    trees = {arg.name: ("read", arg.field, arg.component, arg.offset) for arg in stage.inputs}
    for node in stage.nodes:
        trees[node.name] = (node.op, *node.args) if node.op == "const" else (
            node.op, *(trees[arg] for arg in node.args))
    return {(root.field, root.component): trees[root.node] for root in stage.outputs}


def _read_tree(field, component, partition):
    return "read", field, component, dict(PARTITIONS[partition])[field]


def _ordered_reconstruction(matrix):
    # Read the signed pairs independently of the candidate inverse or basis
    # order. The native operand convention is electric first in projection,
    # positive-speed first in the electric sum, positive weight first in
    # the magnetic difference.
    z, half = ("const", "0"), ("const", "1/2")
    output = {(field, cmp): z for field in OUTPUTS["reconstruct"] for cmp in COMPONENTS}
    for i, row in enumerate(matrix[:3]):
        if not any(row):
            continue
        j, = _support(row)
        require(j >= 3 and matrix[j][i] == row[j], "Expected a symmetric electric-magnetic pair")
        e, m, sign = COMPONENTS[i], COMPONENTS[j], row[j]
        traces = {"left": {}, "right": {}}
        for speed in (1, -1):
            op = "add" if speed * sign == 1 else "sub"
            zm, center, zp = ((op, _read_tree(field, e, "reconstruct"), _read_tree(field, m, "reconstruct"))
                              for field in ("before", "center", "after"))
            a, b = ("sub", center, zm), ("sub", zp, center)
            slope = ("mul", half, ("add", ("max", z, ("min", a, b)), ("min", z, ("max", a, b))))
            for field, operation in (("left", "sub"), ("right", "add")):
                traces[field][speed] = operation, center, slope
        for field in OUTPUTS["reconstruct"]:
            positive, negative = traces[field][1], traces[field][-1]
            output[field, e] = "mul", half, ("add", positive, negative)
            args = (positive, negative) if sign == 1 else (negative, positive)
            output[field, m] = "mul", half, ("sub", *args)
    return output


def _ordered_flux(matrix, values):
    zero = ("const", "0")
    result = {}
    for i, c in enumerate(COMPONENTS):
        terms = [(v, values[COMPONENTS[j]]) for j, v in enumerate(matrix[i]) if v]
        if not terms:
            result[c] = zero
        else:
            (sign, operand), = terms
            result[c] = operand if sign == 1 else ("neg", operand)
    return result


def _ordered_waves(matrix):
    values = {c: ("sub", _read_tree("right", c, "waves"), _read_tree("left", c, "waves"))
              for c in COMPONENTS}
    flux = _ordered_flux(matrix, values)
    return {(field, c): ("mul", ("const", scale), (op, values[c], flux[c]))
            for field, scale, op in (("minus", "-1/2", "sub"), ("plus", "1/2", "add"))
            for c in COMPONENTS}


def _ordered_volume(matrix):
    left, right = (_ordered_flux(matrix, {c: _read_tree(field, c, "volume") for c in COMPONENTS})
                   for field in ("left", "right"))
    return {("volume", c): ("sub", right[c], left[c]) for c in COMPONENTS}


def _scalar_costs(stage):
    shared = sum(SCALAR_COST[node.op] for node in stage.nodes)
    expanded = dict.fromkeys((arg.name for arg in stage.inputs), 0)
    for node in stage.nodes:
        # Price an actual evaluation of each output tree with separate
        # arithmetic at every use. Reads and literal loads have zero cost.
        expanded[node.name] = (0 if node.op == "const" else
                               SCALAR_COST[node.op] + sum(expanded[arg] for arg in node.args))
    return shared, sum(expanded[out.node] for out in stage.outputs)


@lru_cache(maxsize=3)
def _synthesize_matrix(matrix):
    seed = sparse_eigenbasis(matrix)
    inverse = validate_basis(matrix, seed)
    projection = projectors(matrix)
    waves = _waves(matrix)
    volume = _volume(matrix)
    require(_trees(waves) == _ordered_waves(matrix) and _trees(volume) == _ordered_volume(matrix),
            "Signed operations violate the native operand convention")
    wave_cost, volume_cost = _scalar_costs(waves), _scalar_costs(volume)
    reference = _ordered_reconstruction(matrix)
    candidates = []
    winner = None
    for perm in permutations(range(N)):
        rows = tuple(seed[k] for k in perm)
        # Permuting rows of R requires the same permutation of columns of R^-1.
        inv = tuple(tuple(row[k] for k in perm) for row in inverse)
        reconstruction = _reconstruct(rows, inv)
        preserves_order = _trees(reconstruction) == reference
        if not preserves_order:
            candidates.append(Candidate(perm, False, None, None))
            continue
        shared, unshared = zip(_scalar_costs(reconstruction), wave_cost, volume_cost, strict=True)
        candidates.append(Candidate(perm, True, shared, unshared))
        for priority, (policy, scores) in enumerate((("ordered_cse", shared), ("none", unshared))):
            rank = sum(scores), perm, priority
            if winner is None or rank < winner[0]:
                winner = rank, rows, inv, reconstruction, policy
    require(winner is not None, "No order-preserving eigenbasis")
    (_, chosen, _), basis, inv, reconstruction, policy = winner
    # The partitions above already evaluate the selected ordered DAG. Their
    # nonnegative node costs cannot exceed those of their expanded versions.
    require(policy == "ordered_cse", "Unexpected winner without sharing")
    require(validate_basis(matrix, basis) == inv, "Candidate inverse columns do not match the chosen rows")
    return basis, inv, projection, (reconstruction, waves, volume), tuple(candidates), chosen, policy


def _synthesize_axis(axis, supplied):
    matrix = validate_matrix(axis, supplied)
    return Axis(axis, matrix, *_synthesize_matrix(matrix))


def synthesize(matrices=None):
    if matrices is None:
        matrices = physical_matrices()
    require(isinstance(matrices, dict) and set(matrices) == set(AXES), "Provide exactly the x and y flux matrices")
    graph = Graph(tuple(_synthesize_axis(axis, matrices[axis]) for axis in AXES))
    validate(graph)
    for axis in graph.axes:
        check_projected_waves(axis)
    return graph


def validate(graph):
    require(tuple(axis.name for axis in graph.axes) == AXES, "Executable graph requires ordered x and y axes")
    for axis in graph.axes:
        require(tuple(stage.name for stage in axis.stages) == tuple(PARTITIONS),
                f"Missing or duplicated partition for {axis.name}")
        for stage in axis.stages:
            pairs = ((field, cmp) for field, _ in PARTITIONS[stage.name] for cmp in COMPONENTS)
            expected = {f"{field}_{cmp}": (field, cmp) for field, cmp in pairs}
            require(len(stage.inputs) == len(expected), f"Wrong input count for {axis.name}.{stage.name}")
            available = set()
            for item in stage.inputs:
                require(expected.get(item.name) == (item.field, item.component) and item.name not in available
                        and item.type == "scalar" and item.wrap == "periodic"
                        and type(item.offset) is int and -1 <= item.offset <= 1,
                        f"Invalid input for {axis.name}.{stage.name}")
                available.add(item.name)
            for node in stage.nodes:
                require(node.name.isascii() and node.name.isidentifier() and node.name not in available
                        and node.type == "scalar" and node.op in ARITY and len(node.args) == ARITY[node.op],
                        f"Invalid or duplicate node {axis.name}.{stage.name}.{node.name}")
                if node.op == "const":
                    require(node.args[0] in LITERALS, f"Unsupported exact constant: {node.args[0]}")
                else:
                    require(set(node.args) <= available, f"Cyclic or missing operand for {node.name}")
                available.add(node.name)
            fields = ((field, c) for field in OUTPUTS[stage.name] for c in COMPONENTS)
            require(tuple((out.field, out.component) for out in stage.outputs) == tuple(fields),
                    f"Missing, duplicated or invalid outputs for {axis.name}.{stage.name}")
            require(all(out.node in available and out.name == f"{out.field}_{out.component}"
                        for out in stage.outputs), f"Invalid output mapping for {axis.name}.{stage.name}")


def evaluate(stage, values):
    """Evaluate one partition over exact rationals keyed by input name."""
    require(set(values) == {arg.name for arg in stage.inputs}, f"Missing or extra inputs for {stage.name}")
    env = {key: Fraction(value) for key, value in values.items()}
    operations = {"add": Fraction.__add__, "sub": Fraction.__sub__, "mul": Fraction.__mul__,
                  "neg": Fraction.__neg__, "min": min, "max": max}
    for node in stage.nodes:
        env[node.name] = (LITERALS[node.args[0]] if node.op == "const"
                          else operations[node.op](*(env[arg] for arg in node.args)))
    return {out.name: env[out.node] for out in stage.outputs}


def _evaluate_fields(stage, fields):
    values = {arg.name: fields[arg.field][COMPONENTS.index(arg.component)] for arg in stage.inputs}
    result = evaluate(stage, values)
    return tuple(tuple(result[f"{field}_{component}"] for component in COMPONENTS)
                 for field in OUTPUTS[stage.name])


def _projected_split_cases(axis, cases):
    """Check both signed projectors and the fluctuation nodes on transverse jumps."""
    stage = axis.stage("waves")
    for index, q in enumerate(cases):
        # Use the independent signed flux convention twice to project, rather
        # than using the computed projectors or axis matrix to prepare inputs.
        jump = reference_flux(axis.name, reference_flux(axis.name, q))
        other = cases[(index + 1) % len(cases)]
        left = reference_flux(axis.name, reference_flux(axis.name, other))
        right = tuple(x + y for x, y in zip(left, jump, strict=True))
        flux = reference_flux(axis.name, jump)
        minus = tuple(Fraction(f - j, 2) for f, j in zip(flux, jump, strict=True))
        plus = tuple(Fraction(f + j, 2) for f, j in zip(flux, jump, strict=True))
        pminus, _, pplus = axis.projectors
        require(_matvec(pplus, jump) == plus and tuple(-x for x in _matvec(pminus, jump)) == minus,
                f"Signed projectors fail the independent {axis.name} formula")
        require(_evaluate_fields(stage, {"left": left, "right": right}) == (minus, plus),
                f"Fluctuation graph fails the independent {axis.name} projected split")
    return len(cases)


def _operator_cases(axis):
    mixed = tuple(Fraction(x, 16) for x in (-13, 7, 19, 31, -23, 5))
    return (*IDENTITY, *(row for _, row in axis.basis), mixed)


def check_projected_waves(axis):
    return _projected_split_cases(axis, _operator_cases(axis))


def _reference_z_reconstruction(before, center, after):
    """Independent z-axis trace formula, used after held-out synthesis."""
    def characteristics(q):
        ex, ey, _, bx, by, _ = q
        return ex + by, ex - by, ey - bx, ey + bx

    def minmod(a, b):
        if a > 0 and b > 0:
            return min(a, b)
        if a < 0 and b < 0:
            return max(a, b)
        return 0

    left, right = [], []
    for a, b, c in zip(*(characteristics(q) for q in (before, center, after)), strict=True):
        slope = Fraction(minmod(b - a, c - b), 2)
        left.append(b - slope)
        right.append(b + slope)

    def physical(z):
        p, m, r, s = z
        return Fraction(p + m, 2), Fraction(r + s, 2), 0, Fraction(s - r, 2), Fraction(p - m, 2), 0

    return physical(left), physical(right)


def heldout_z():
    """Run independent flux, reconstruction, fluctuation and volume probes."""
    axis = _synthesize_axis("z", heldout_matrix())
    cases = _operator_cases(axis)
    check_projected_waves(axis)
    for i, q in enumerate(cases):
        require(_matvec(axis.matrix, q) == reference_flux("z", q),
                "Held-out flux fails the independent z formula")
        if i < len(cases) - 1:
            before, after = tuple(Fraction(x, 2) for x in q), tuple(Fraction(3 * x, 2) for x in q)
        else:
            before = tuple(Fraction(x, 16) for x in (-24, 5, 27, 22, -11, -5))
            after = tuple(Fraction(x, 16) for x in (-13, 9, -32, 32, -29, 1))
        fields = {"before": before, "center": q, "after": after}
        actual = _evaluate_fields(axis.stage("reconstruct"), fields)
        require(actual == _reference_z_reconstruction(before, q, after),
                "Held-out reconstruction fails the independent z formula")
        # Vary the longitudinal components and avoid correlated left/right
        # traces in the volume probe.
        right = cases[(i + 1) % len(cases)]
        volumes, = _evaluate_fields(axis.stage("volume"), {"left": q, "right": right})
        expected = tuple(r - l for l, r in zip(reference_flux("z", q), reference_flux("z", right), strict=True))
        require(volumes == expected, "Held-out volume fails the independent z formula")
    return axis, len(cases)


def mutate_graph(graph, kind):
    """Create a typed negative control without re-running synthesis."""
    validate(graph)
    if kind == "axis":
        x, y = graph.axes
        return Graph((replace(x, stages=y.stages), replace(y, stages=x.stages)))

    x = graph.axis("x")
    partition = {"sign": "reconstruct", "pair": "reconstruct", "speed": "waves",
                 "volume": "volume", "projection": "reconstruct", "neighbor": "reconstruct"}[kind]
    stage = x.stage(partition)
    if kind in ("sign", "pair", "speed", "volume"):
        control = {"sign": "before_mode0", "pair": "center_mode0",
                   "speed": "minus_ey_wave", "volume": "volume_ey_difference"}[kind]
        node = stage.node(control)
        if kind == "sign":
            mutation = replace(node, op="sub" if node.op == "add" else "add")
        elif kind == "pair":
            mutation = replace(node, args=(node.args[0], "center_ex"))
        elif kind == "speed":
            mutation = replace(node, args=("half", node.args[1]))
        else:
            mutation = replace(node, args=node.args[::-1])
        stage = replace(stage, nodes=tuple(mutation if item.name == control else item for item in stage.nodes))
    elif kind == "projection":
        stage = replace(stage, outputs=tuple(replace(out, node="center_ex") if out.name == "left_ex" else out
                                            for out in stage.outputs))
    else:
        stage = replace(stage, inputs=tuple(replace(arg, offset=1) if arg.field == "before" else arg
                                           for arg in stage.inputs))
    mutated = Graph((replace(x, stages=tuple(stage if s.name == partition else s for s in x.stages)), graph.axis("y")))
    validate(mutated)
    return mutated


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "benchmarks/lanyon/mx_generated/synthesis.json"


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _axis_record(axis):
    selection = next(candidate for candidate in axis.candidates if candidate.permutation == axis.chosen)
    return {"axis": axis.name, "flux_matrix": axis.matrix, "basis_rows": axis.basis,
            "inverse": axis.inverse, "projectors": dict(zip(("minus", "zero", "plus"), axis.projectors)),
            "longitudinal": [COMPONENTS[_support(row)[0]] for speed, row in axis.basis if speed == 0],
            "chosen_permutation": axis.chosen, "chosen_sharing": axis.sharing,
            "chosen_cost": selection.cost, "chosen_total": sum(selection.cost),
            "chosen_unshared_cost": selection.unshared_cost, "chosen_unshared_total": sum(selection.unshared_cost),
            "eligible_count": sum(candidate.operation_order for candidate in axis.candidates),
            "rejected_count": sum(not candidate.operation_order for candidate in axis.candidates),
            "projected_wave_check_cases": check_projected_waves(axis),
            "candidates": [asdict(candidate) for candidate in axis.candidates]}


def manifest_bytes():
    # Separate emitter modules use exactly the graph whose digest is recorded.
    import mx_emit_c
    import mx_emit_lean

    graph = synthesize()
    heldout, cases = heldout_z()
    c, lean = (emitter.render(graph).encode("utf-8") for emitter in (mx_emit_c, mx_emit_lean))
    paths = ("docs/MAXWELL-SYNTHESIS-PRD.md", "lean-toolchain",
             "CourantKernel/MaxwellLine.lean", "CourantKernel/MaxwellPlane.lean",
             "Tests/R35Signatures.lean", "Tests/MaxwellDeployment.lean",
             "tools/mx_synthesis.py", "tools/test_mx_synthesis.py", "tools/mx_emit_c.py",
             "tools/mx_emit_lean.py", "tools/test_mx_emit_lean.py",
             "solver/mx2.c", "solver/mx2_internal.h", "solver/mx2_spatial.h")
    emitted = {"solver/mx_generated.h": c, "CourantKernel/GeneratedMaxwell.lean": lean}
    for path, expected in emitted.items():
        file = ROOT / path
        require(file.is_file() and file.read_bytes() == expected, f"Generated source differs from {path}")
    return canonical_bytes({
        "format": 2,
        "components": COMPONENTS,
        "partition_order": tuple(PARTITIONS),
        "scalar_cost": SCALAR_COST,
        "cost_model": {"reads": 0, "stores": 0, "ordered_deduplication": "within partition only",
                       "unshared_cost": "tree expansion counts each operation occurrence separately",
                       "rank": ["sum of partition costs after order validation", "lexicographic row permutation",
                                "ordered CSE before unshared evaluation"],
                       "inverse_sum_order": "scan inverse columns right to left before the native order gate",
                       "permutation_origin": "speed -1, 0, +1; supports in component order within each speed"},
        "graph_sha256": _sha(graph.canonical_bytes()),
        "sources_sha256": {path: _sha((ROOT / path).read_bytes()) for path in paths},
        "generated_sha256": {path: _sha(data) for path, data in emitted.items()},
        "axes": [_axis_record(axis) for axis in graph.axes],
        "heldout_z": {**_axis_record(heldout), "check_cases": cases,
                      "checked_operators": ["flux", "reconstruct", "waves", "volume"],
                      "origin": "cyclic coordinate rotation of x flux matrix", "spatial_emission": False},
    })


def main(argv=None):
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", type=Path, default=MANIFEST)
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args(argv)
    try:
        encoded = manifest_bytes()
        if args.check:
            require(args.output.is_file() and args.output.read_bytes() == encoded,
                    f"Generated synthesis manifest differs from {args.output}")
        else:
            args.output.write_bytes(encoded)
    except ValueError as error:
        cli.error(str(error))


if __name__ == "__main__":
    main()
