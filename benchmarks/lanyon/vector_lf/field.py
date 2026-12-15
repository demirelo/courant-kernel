"""Pure exact fixtures and characteristic references for Vlasov and Maxwell."""

from decimal import Decimal, localcontext
from fractions import Fraction as Q
from functools import lru_cache
import math
import random

from models import GEOMETRY, XYZ, reference


SEED = 270932
PRECISION = 72
CELLS = 8
DX = Q(1)
DT = Q(1, 64)


def _decimal(x):
    return Decimal(x.numerator) / Decimal(x.denominator)


def _dot(a, b):
    return sum((x * y for x, y in zip(a, b, strict=True)), Q(0))


def _poly_product(a, b):
    """Multiply coefficient lists in descending degree order."""
    product = [Q(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            product[i + j] += x * y
    return tuple(product)


def _characteristic(matrix):
    """Return det(λI−A), via exact Newton identities on traces of powers."""
    n = len(matrix)
    power = tuple(tuple(Q(i == j) for j in range(n)) for i in range(n))
    columns = tuple(zip(*matrix, strict=True))
    traces, coefficients = [Q(0)], [Q(1)]
    for k in range(1, n + 1):
        power = tuple(tuple(_dot(row, column) for column in columns) for row in power)
        traces.append(sum(power[i][i] for i in range(n)))
        coefficients.append(-sum(coefficients[k - j] * traces[j] for j in range(1, k + 1)) / k)
    return tuple(coefficients)


def _coefficients(model, q):
    names = model.parameters + (GEOMETRY if model.relativistic else ())
    return tuple((name, q[name]) for name in names)


@lru_cache(maxsize=64)
def _matrix_spectrum(model, axis, coefficients):
    coeff = dict(coefficients)
    c = coeff["c"]
    lapse = coeff.get("alpha", Q(1))
    shift = coeff.get("beta_" + axis, Q(0))
    if model.relativistic and (c != 1 or any(coeff["beta_" + a] for a in XYZ if a != axis)):
        raise ValueError("GR Maxwell spectrum requires c=1 and a normal-aligned shift")
    dynamic = tuple(name for name in model.state if name not in GEOMETRY)
    zero = {key: Q(0) for key in model.axes + model.state} | coeff
    cols = []
    for name in dynamic:
        flux = reference(model, axis, {**zero, name: Q(1)})
        if any(flux["flux_" + key] for key in GEOMETRY if key in model.state):
            raise ValueError("GR Maxwell geometry flux should vanish")
        cols.append(tuple(flux["flux_" + key] for key in dynamic))
    matrix = tuple(zip(*cols, strict=True))
    transverse = (Q(1), 2 * shift, shift**2 - (lapse * c)**2)
    expected = _poly_product(transverse, transverse)
    if model.cleaning:
        longitudinal_squares = tuple(c**2 * coeff[name]**2 * lapse for name in ("chi", "gamma"))
        for square in longitudinal_squares:
            expected = _poly_product(expected, (Q(1), Q(0), -square))
    else:
        longitudinal_squares = (Q(0),)
        expected = _poly_product(expected, (Q(1), Q(0), Q(0)))
    actual = _characteristic(matrix)
    if actual != expected:
        raise ValueError(f"{model.prefix}/{axis} characteristic polynomial differs from the exact blocks")
    return dynamic, matrix, actual, lapse * c + abs(shift), longitudinal_squares


def speed(model, axis, q):
    """Return the endpoint spectral radius with at least 60 decimal digits."""
    if axis not in model.axes:
        raise ValueError(f"Invalid normal {axis!r}")
    with localcontext() as ctx:
        ctx.prec = PRECISION
        if model.kind == "vlasov":
            coefficient = q["v" + axis] if axis in XYZ else q["q"] * q["E" + axis[1:]] / q["m"]
            return _decimal(abs(coefficient))
        if model.kind == "maxwell":
            _, _, _, transverse, longitudinal = _matrix_spectrum(model, axis, _coefficients(model, q))
            return max(_decimal(transverse), *(_decimal(square).sqrt() for square in longitudinal))
    raise ValueError(f"Unsupported field model {model.kind!r}")


def _binary64_exact(value):
    if not isinstance(value, Q):
        return False
    try:
        rounded = float(value)
    except OverflowError:
        return False
    return math.isfinite(rounded) and Q(rounded) == value


def validate(model, axis, left, right):
    """Require finite binary64-exact values and admissible frozen coefficients."""
    if axis not in model.axes or model.kind not in ("vlasov", "maxwell"):
        raise ValueError(f"Unsupported field model or normal {model.kind}/{axis}")
    keys = set(model.axes + model.parameters + model.state)
    for q in (left, right):
        if set(q) != keys or not all(map(_binary64_exact, q.values())):
            raise ValueError("Fields must contain all and only binary64-exact fractions")
        if model.kind == "vlasov":
            if q["m"] <= 0 or q["f"] < 0:
                raise ValueError("Vlasov mass must be positive and its distribution nonnegative")
        else:
            if q["c"] <= 0 or (model.cleaning and not all(0 <= q[name] <= q["c"] for name in ("chi", "gamma"))):
                raise ValueError("Maxwell propagation coefficients are outside the public domain")
            if model.relativistic:
                if q["alpha"] <= 0 or sum(q["beta_" + a]**2 for a in XYZ) >= q["alpha"]**2:
                    raise ValueError("GR audit requires positive lapse and sublapse shift")
                if q["c"] != 1 or any(q["beta_" + a] != 0 for a in XYZ if a != axis):
                    raise ValueError("GR audit requires c=1 and normal-aligned shift")
    fixed = model.parameters + tuple(key for key in model.axes if key != axis)
    if model.kind == "vlasov":
        fixed += tuple(key for key in model.state if key != "f")
    elif model.relativistic:
        fixed += GEOMETRY
    if any(left[name] != right[name] for name in fixed):
        raise ValueError("Only the normal coordinate and dynamical state may differ")


def _vlasov_state(model, axis, coefficient, density, case=0):
    q = {name: Q((-1)**i * (3 + 2*i), 16) for i, name in enumerate(model.axes)}
    q.update({name: Q((-1)**i * (3 + 2*i), 8) for i, name in enumerate(model.state[1:])})
    q.update({"q": Q(-1 if case % 2 else 1), "m": Q(1 << (case % 3), 2), "f": density})
    if axis in XYZ:
        q["v" + axis] = coefficient
    else:
        q["E" + axis[1:]] = coefficient * q["m"] / q["q"]
    return q


def _maxwell_state(model, axis, pattern=0):
    q = {name: Q(i + 1, 16) for i, name in enumerate(model.axes)}
    q.update({key: Q(0) for key in model.state})
    q["c"] = Q(1) if model.relativistic else Q(4 + pattern % 3, 4)
    if model.cleaning:
        q.update(chi=Q(3, 4), gamma=Q(1, 2))
    if model.relativistic:
        q["alpha"] = (Q(1), Q(3, 4), Q(5, 4))[pattern % 3]
        q["beta_" + axis] = Q((-1)**pattern, 8)
    return q


def _longitudinal_profile(model, axis, magnetic):
    q = _maxwell_state(model, axis)
    dynamic = tuple(name for name in model.state if name not in GEOMETRY)
    normal = ("B" if magnetic else model.state[0][0]) + axis
    vector = {name: Q(name == normal) for name in dynamic}
    if model.relativistic:
        q["beta_" + axis] = Q(0)
    if model.cleaning:
        q.update(chi=Q(3, 4), gamma=Q(3, 4))
        strength = "gamma" if magnetic else "chi"
        if model.relativistic:
            q.update(alpha=Q(1, 4))
            q[strength], sqrt_lapse = Q(1), Q(1, 2)
        else:
            q["c"] = Q(2)
            q[strength], sqrt_lapse = Q(3, 2), Q(1)
        if magnetic:
            vector["psi"] = q["c"] * sqrt_lapse
        else:
            vector[normal], vector["phi"] = q["c"], sqrt_lapse
        eigenvalue = q["c"] * q[strength] * sqrt_lapse
    else:
        eigenvalue = Q(0)
    return q, vector, eigenvalue


def longitudinal_witness(model, axis, magnetic=False):
    """Provide the exact eigenpair and the separately predicted pin magnitude."""
    q, vector, eigenvalue = _longitudinal_profile(model, axis, magnetic)
    names, matrix, polynomial, transverse, _ = _matrix_spectrum(model, axis, _coefficients(model, q))
    ordered = tuple(vector[name] for name in names)
    image = tuple(_dot(row, ordered) for row in matrix)
    if image != tuple(eigenvalue * value for value in ordered):
        raise ValueError("Longitudinal eigenvector does not satisfy the exact flux matrix")
    return {"axis": axis, "magnetic": magnetic, "fixed_coefficients": dict(_coefficients(model, q)),
            "fields": names, "matrix": matrix, "characteristic_polynomial": polynomial,
            "eigenvector": ordered, "matrix_times_eigenvector": image, "eigenvalue": eigenvalue,
            "local_radius": speed(model, axis, q), "predicted_published_magnitude": transverse}


def _face(axis, base, left, right):
    return {**base, **left, axis: Q(-3, 8)}, {**base, **right, axis: Q(5, 8)}


def _add_reversed(out, label, pair):
    out[label] = pair
    out[label + "_reversed"] = tuple(reversed(pair))


def _vlasov_pairs(model, axis, rng):
    out = {}
    for label, coefficient, density, case in (
        ("equal_positive", Q(5, 8), Q(5, 8), 0),
        ("equal_negative", Q(-7, 8), Q(1, 2), 1),
        ("zero_speed_equal", Q(0), Q(3, 8), 2),
        ("equal_zero_distribution", Q(9, 16), Q(0), 1),
    ):
        q = _vlasov_state(model, axis, coefficient, density, case)
        out[label] = (q, dict(q))
    for label, coefficient, densities, case in (
        ("positive_speed", Q(5, 8), (Q(1, 4), Q(3, 4)), 0),
        ("negative_speed", Q(-7, 8), (Q(3, 8), Q(5, 4)), 1),
        ("zero_speed_unequal", Q(0), (Q(1, 4), Q(7, 8)), 2),
    ):
        base = _vlasov_state(model, axis, coefficient, Q(0), case)
        _add_reversed(out, label, _face(axis, base, {"f": densities[0]}, {"f": densities[1]}))
    for i in range(15):
        coefficient = Q((-1)**i * rng.randint(1, 24), 32)
        base = _vlasov_state(model, axis, coefficient, Q(0), i)
        _add_reversed(out, f"seeded_{i:02d}", _face(axis, base, {"f": Q(rng.randint(1, 47), 32)},
                                                  {"f": Q(rng.randint(49, 95), 32)}))
    return out


def _maxwell_pairs(model, axis, rng):
    out = {}
    dynamic = tuple(name for name in model.state if name not in GEOMETRY)
    for i, label in enumerate(("equal_rest", "equal_active", "equal_negative", "equal_asymmetric")):
        q = _maxwell_state(model, axis, i)
        if i:
            q.update({name: Q((-1)**(i*j) * (i+j+1), 16) for j, name in enumerate(dynamic)})
        out[label] = (q, dict(q))
    for magnetic, label in ((False, "longitudinal"), (True, "longitudinal_magnetic")):
        base, vector, _ = _longitudinal_profile(model, axis, magnetic)
        _add_reversed(out, label, _face(axis, base, {k: -v/4 for k, v in vector.items()},
                                       {k: 3*v/8 for k, v in vector.items()}))
    base = _maxwell_state(model, axis, 2)
    _add_reversed(out, "all_fields_asymmetric",
                  _face(axis, base, {name: Q(i+1, 16) for i, name in enumerate(dynamic)},
                        {name: Q(-2*i-3, 16) for i, name in enumerate(dynamic)}))
    for i in range(15):
        base = _maxwell_state(model, axis, i)
        jump = [{key: Q(rng.randint(-31, 31), 32) for key in dynamic} for _ in range(2)]
        _add_reversed(out, f"seeded_{i:02d}", _face(axis, base, *jump))
    return out


def pairs(model, axis):
    """Return 40 reproducible and distinct ordered interface probes."""
    rng = random.Random(SEED + sum((i + 1) * ord(x) for i, x in enumerate(model.prefix + "/" + axis)))
    if model.kind == "vlasov":
        result = _vlasov_pairs(model, axis, rng)
    elif model.kind == "maxwell":
        result = _maxwell_pairs(model, axis, rng)
    else:
        raise ValueError(f"Unsupported field model {model.kind!r}")
    signatures = {tuple(tuple(sorted(point.items())) for point in pair) for pair in result.values()}
    if len(result) != 40 or len(signatures) != 40:
        raise ValueError(f"Expected 40 distinct ordered fixtures for {model.prefix}/{axis}")
    for left, right in result.values():
        validate(model, axis, left, right)
    return result


def lines(model, axis):
    """Return eight-cell profiles, with unit widths and fixed dt=1/64."""
    signal = (2, 5, -3, 7, -1, -8, 4, -6)
    if model.kind == "vlasov":
        result = {}
        for label, coefficient, case in (("positive_speed", Q(5, 8), 0),
                                         ("negative_speed", Q(-7, 8), 1),
                                         ("zero_speed", Q(0), 2)):
            base = _vlasov_state(model, axis, coefficient, Q(0), case)
            result[label] = [{**base, axis: Q(i) + Q(1, 2), "f": Q(16 + k, 16)} for i, k in enumerate(signal)]
    elif model.kind == "maxwell":
        base = _maxwell_state(model, axis, 1)
        names = tuple(key for key in model.state if key not in GEOMETRY)
        result = {"broadband": [{**base, axis: Q(i) + Q(1, 2),
                                 **{key: Q(signal[(i + j) % CELLS] * (j + 1), 64)
                                    for j, key in enumerate(names)}} for i in range(CELLS)]}
        if model.cleaning:
            for magnetic, label in ((False, "longitudinal"), (True, "longitudinal_magnetic")):
                base, vector, _ = _longitudinal_profile(model, axis, magnetic)
                result[label] = [{**base, axis: Q(i) + Q(1, 2),
                                  **{key: Q(k, 16) * value for key, value in vector.items()}}
                                 for i, k in enumerate(signal)]
    else:
        raise ValueError(f"Unsupported field model {model.kind!r}")
    for profile in result.values():
        for before, after in zip(profile, profile[1:] + profile[:1], strict=True):
            validate(model, axis, before, after)
            if speed(model, axis, before) * _decimal(DT / DX) > Decimal("0.25"):
                raise ValueError("Fixture exceeds the independent Courant limit")
    return result
