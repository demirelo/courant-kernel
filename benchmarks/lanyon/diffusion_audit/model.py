"""Independent diffusion formulas and reproducible binary64 input cases."""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
import math
import random
import re

AXES = "xyz"
FAMILIES = {
    "AdvectionDiffusion": ("advection_diffusion_full", "advection_diffusion_iso"),
    "BurgersEquation": ("viscous_burgers_full", "viscous_burgers_isotropic"),
}
EXCLUDED = {"AdvectionDiffusion": "linear_advection", "BurgersEquation": "inviscid_burgers"}


def variants(family):
    return tuple(f"{family}_{n}d{suffix}" for n in (1, 2, 3)
                 for suffix in (("", "_dg_p1", "_dg_p2") if n < 3 else ("",)))


def inventory_keys():
    return {(repository, variant) for repository, families in FAMILIES.items()
            for family in families for variant in variants(family)}


@dataclass(frozen=True)
class Model:
    repository: str
    variant: str
    prefix: str
    axes: str
    tensor: bool

    @property
    def parameter_names(self):
        prefix = "D" if self.repository == "AdvectionDiffusion" else "nu_"
        if self.tensor:
            return tuple(prefix + a + b for a, b in product(self.axes, repeat=2))
        return (prefix.removesuffix("_"),)

    @property
    def advection_names(self):
        if self.repository != "AdvectionDiffusion":
            return ()
        return ("a",) if len(self.axes) == 1 else tuple("a" + axis for axis in self.axes)


def model_for(repository, variant):
    if (repository, variant) not in inventory_keys():
        raise ValueError(f"unexpected diffusion variant {repository}/{variant}")
    prefix = re.sub(r"_dg_p[12]$", "", variant).replace("burgers_isotropic", "burgers_iso")
    return Model(repository, variant, prefix, AXES[:int(prefix[-2])], "_full_" in prefix)


def sites(n, normal):
    """List normal centers, then transverse pairs in physical axis order."""
    slots = [(0, None, 0), (1, None, 0)]
    slots.extend((normal_side, axis, tangent_side)
                 for axis in range(n) if axis != normal
                 for normal_side in (0, 1) for tangent_side in (-1, 1))
    return tuple(slots)


@dataclass(frozen=True)
class Geometry:
    normal: int
    coordinates: tuple
    slots: tuple

    def coordinate(self, slot, axis):
        return self.coordinates[self.slots.index(slot)][axis]


def geometry(n, normal, equal, stretched=False):
    widths = (Q(3, 4),) * n if equal else (Q(1, 2), Q(3, 4), Q(5, 8))[:n]
    origin = (Q(7, 8), Q(-11, 16), Q(9, 32))
    slots = sites(n, normal)
    coordinates = []
    for side, transverse, sign in slots:
        c = list(origin[:n])
        c[normal] += (2 * side - 1) * widths[normal] / 2
        if transverse is not None:
            scale = Q(3, 2) if stretched and side else Q(1)
            c[transverse] += sign * widths[transverse] * scale
        coordinates.append(tuple(float(value) for value in c))
    return Geometry(normal, tuple(coordinates), slots)


def gradient(geo, states):
    """Validate input and return value and absolute quotient sum per component."""
    values = dict(zip(geo.slots, states, strict=True))
    if not all(map(math.isfinite, values.values())) or not all(
            math.isfinite(x) for c in geo.coordinates for x in c):
        raise ValueError("nonfinite stencil data")
    n = len(geo.coordinates[0])
    results = []
    for component in range(n):
        if component == geo.normal:
            pairs = (((0, None, 0), (1, None, 0)),)
        else:
            pairs = tuple(((side, component, -1), (side, component, 1)) for side in (0, 1))
        terms = []
        for lower, upper in pairs:
            gap = Q(geo.coordinate(upper, component)) - Q(geo.coordinate(lower, component))
            if gap <= 0:
                raise ValueError("nonpositive spacing")
            terms.append((Q(values[upper]) - Q(values[lower])) / (len(pairs) * gap))
        results.append((sum(terms), sum(map(abs, terms))))
    return tuple(results)


def tensor(model, parameters):
    n = len(model.axes)
    if len(parameters) != len(model.parameter_names) or not all(map(math.isfinite, parameters)):
        raise ValueError("invalid diffusion coefficients")
    if model.tensor:
        return tuple(tuple(Q(parameters[i * n + j]) for j in range(n)) for i in range(n))
    return tuple(tuple(Q(parameters[0]) if i == j else Q() for j in range(n)) for i in range(n))


def flux(matrix, normal, gradients):
    if not all(map(math.isfinite, gradients)):
        raise ValueError("nonfinite gradient")
    terms = tuple(weight * Q(value) for weight, value in zip(matrix[normal], gradients, strict=True))
    return sum(terms), sum(map(abs, terms))


def symmetric_positive(model, parameters):
    try:
        matrix = tensor(model, parameters)
    except ValueError:
        return False
    n = len(matrix)
    symmetric = [[(matrix[i][j] + matrix[j][i]) / 2 for j in range(n)] for i in range(n)]
    # Exact elimination on the symmetric part. Positive pivots are
    # equivalent to positive leading principal minors.
    for k in range(n):
        pivot = symmetric[k][k]
        if pivot <= 0:
            return False
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                symmetric[i][j] -= symmetric[i][k] * symmetric[k][j] / pivot
    return True


def admissible_parameters(model):
    n = len(model.axes)
    if not model.tensor:
        return {"positive_scalar": (0.375,), "positive_scalar_two": (1.75,)}
    symmetric = ((1.5, 0.375, -0.5), (0.375, 2.75, 0.625), (-0.5, 0.625, 4.25))
    nonsymmetric = ((1.5, 0.625, -0.375), (-0.25, 2.75, 0.5), (0.75, -0.625, 4.25))
    matrices = {"symmetric_spd": symmetric}
    if n > 1:
        matrices["nonsymmetric_spd_part"] = nonsymmetric
    return {label: tuple(matrix[i][j] for i, j in product(range(n), repeat=2))
            for label, matrix in matrices.items()}


def validator_cases(model):
    """Expected harness outcomes for positive and invalid coefficients."""
    valid = admissible_parameters(model)
    cases = [(name, parameters, True) for name, parameters in valid.items()]
    first = next(iter(valid.values()))
    n = len(model.axes)
    for i in range(n if model.tensor else 1):
        diagonal = i * (n + 1)
        for label, value in (("zero", 0.0), ("negative", -0.5), ("nan", math.nan), ("inf", math.inf)):
            q = list(first)
            q[diagonal] = value
            cases.append((f"{label}_{model.parameter_names[diagonal]}", tuple(q), False))
    if model.tensor and n > 1:
        q = list(first)
        q[1], q[n] = 4.0, 4.0
        cases.append(("positive_diagonal_indefinite_sym_part", tuple(q), False))
        q = list(first)
        q[1] = math.inf
        cases.append(("nonfinite_off_diagonal", tuple(q), False))
    return cases


def gradient_inputs(n):
    for j in range(n):
        for sign in (-1, 1):
            for name, magnitude in (("basis", 0.75), ("tiny_basis", 2.0 ** -46)):
                yield f"{name}_{AXES[j]}_{sign:+}", tuple(sign * magnitude if i == j else 0.0 for i in range(n))
    yield "zero_gradient", (0.0,) * n
    yield "mixed_gradient", (0.75, -1.375, 0.5625)[:n]
    yield "small_mixed_gradient", tuple(x * 2 ** -44 for x in (0.75, -1.375, 0.5625)[:n])


RANDOM_CASES = 32


def stencil_inputs(geo):
    n = len(geo.coordinates[0])
    coords = tuple(tuple(map(Q, row)) for row in geo.coordinates)
    affine = (Q(3, 4), Q(-11, 8), Q(9, 16))
    quadratic = (Q(5, 8), Q(-3, 4), Q(7, 8))
    affine_values = tuple(float(Q(-3, 8) + sum(affine[i] * c[i] for i in range(n))) for c in coords)
    yield "constant", "manufactured", (1.125,) * len(coords)
    yield "zero", "manufactured", (0.0,) * len(coords)
    yield "signed_affine", "manufactured", affine_values
    yield "tiny_signed_affine", "manufactured", tuple(v * 2 ** -44 for v in affine_values)
    for i in range(n):
        yield f"square_{AXES[i]}", "manufactured", tuple(float(quadratic[i] * c[i] * c[i]) for c in coords)
    for index, (i, j) in enumerate(combinations(range(n), 2)):
        yield f"mixed_{AXES[i]}{AXES[j]}", "manufactured", tuple(
            float(quadratic[index] * c[i] * c[j]) for c in coords)
    for j in range(n):
        if j == geo.normal:
            continue
        cancel = [0.0] * len(coords)
        for side in (0, 1):
            lower, upper = (side, j, -1), (side, j, 1)
            gap = geo.coordinate(upper, j) - geo.coordinate(lower, j)
            cancel[geo.slots.index(upper)] = (-1 if side else 1) * gap / 4
        yield f"cancel_{AXES[j]}", "cancellation", tuple(cancel)
        low, high = (1, j, -1), (1, j, 1)
        gap = geo.coordinate(high, j) - geo.coordinate(low, j)
        cancel[geo.slots.index(high)] += gap * 2 ** -44
        yield f"near_cancel_{AXES[j]}", "cancellation", tuple(cancel)
    for i in range(len(coords)):
        yield f"impulse_{i}", "impulse", tuple((1.0 if i % 2 else -1.0) if j == i else 0.0
                                             for j in range(len(coords)))
    rng = random.Random(9073 + 17 * n + geo.normal)
    for i in range(RANDOM_CASES):
        sample = [rng.randint(-511, 511) / 128 for _ in coords]
        sample[0] = abs(sample[0]) + 0.125
        sample[1] = -abs(sample[1]) - 0.125
        if i % 2:
            sample[0], sample[1] = -sample[0], -sample[1]
        yield f"random_{i:02}", "random_signed", tuple(sample)
