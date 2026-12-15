"""Independent tensor Legendre evaluation, quadrature and exact moments."""

from fractions import Fraction as Q
from math import fsum, sqrt

# GL8 supplies the overintegrated reference. GL2 and GL3 represent the
# diagnostic nominal quadrature of the degree-1 and degree-2 pins.
GL8 = (
    (-0.9602898564975363, 0.1012285362903763),
    (-0.7966664774136267, 0.2223810344533745),
    (-0.5255324099163290, 0.3137066458778873),
    (-0.1834346424956498, 0.3626837833783620),
    (0.1834346424956498, 0.3626837833783620),
    (0.5255324099163290, 0.3137066458778873),
    (0.7966664774136267, 0.2223810344533745),
    (0.9602898564975363, 0.1012285362903763),
)
GL4 = (
    (-0.8611363115940526, 0.3478548451374539),
    (-0.3399810435848563, 0.6521451548625461),
    (0.3399810435848563, 0.6521451548625461),
    (0.8611363115940526, 0.3478548451374539),
)
GL2 = ((-1 / sqrt(3), 1.0), (1 / sqrt(3), 1.0))
GL3 = ((-sqrt(3 / 5), 5 / 9), (0.0, 8 / 9), (sqrt(3 / 5), 5 / 9))

LEGENDRE = ((Q(1),), (Q(0), Q(1)), (Q(-1, 2), Q(0), Q(3, 2)))
DIFFERENTIATED = ((Q(0),), (Q(1),), (Q(0), Q(3)))


def modes(p):
    return tuple((i, j) for j in range(p + 1) for i in range(p + 1))


def basis(x):
    return (1, x, (3 * x * x - 1) / 2)


def derivative(x):
    return (0, 1, 3 * x)


def point(p, q, xi, eta):
    x, y = basis(xi), basis(eta)
    return fsum(value * x[i] * y[j] for value, (i, j) in zip(q, modes(p), strict=True))


def trace(p, q, axis, side, tangent):
    xi, eta = (side, tangent) if axis == 0 else (tangent, side)
    return point(p, q, xi, eta)


def quadrature_table(p, rule):
    ordered = modes(p)
    table = []
    for xi, wx in rule:
        px, dx = basis(xi), derivative(xi)
        for eta, wy in rule:
            py, dy = basis(eta), derivative(eta)
            table.append((tuple(px[i] * py[j] for i, j in ordered),
                          tuple((wx * wy) * dx[i] * py[j] for i, j in ordered),
                          tuple((wx * wy) * px[i] * dy[j] for i, j in ordered)))
    return table


def quadrature(q, table):
    terms = [[], []]
    for value, x_test, y_test in table:
        u = fsum(a * b for a, b in zip(q, value, strict=True))
        flux = 0.5 * u * u
        for axis, test in enumerate((x_test, y_test)):
            terms[axis].append(tuple(flux * weight for weight in test))
    return tuple(tuple((fsum(row), fsum(abs(term) for term in row))
                       for row in zip(*axis_terms, strict=True)) for axis_terms in terms)


def moment(test, a, b):
    return sum((u * v * w * Q(2, 1 + i + j + k)
                for i, u in enumerate(test)
                for j, v in enumerate(a)
                for k, w in enumerate(b)
                if (i + j + k) % 2 == 0), Q(0))


def exact_table(p):
    """Return only nonzero rational terms for each output mode and axis."""
    ordinary = {(i, a, b): moment(LEGENDRE[i], LEGENDRE[a], LEGENDRE[b])
                for i in range(p + 1) for a in range(p + 1) for b in range(p + 1)}
    weak = {(i, a, b): moment(DIFFERENTIATED[i], LEGENDRE[a], LEGENDRE[b])
            for i in range(p + 1) for a in range(p + 1) for b in range(p + 1)}
    ordered = modes(p)
    return tuple(tuple(
        tuple((first, second, coefficient)
              for first, (a, b) in enumerate(ordered)
              for second, (c, d) in enumerate(ordered)
              if second >= first and (coefficient := Q(1 if first == second else 2, 2)
                                      * x_moment[i, a, c] * y_moment[j, b, d]))
        for i, j in ordered)
        for x_moment, y_moment in ((weak, ordinary), (ordinary, weak)))


def exact(q, table):
    exact_q = tuple(Q(value) for value in q)
    products = [[a * b for b in exact_q] for a in exact_q]
    return tuple(tuple(sum((coefficient * products[i][j] for i, j, coefficient in row), Q(0))
                       for row in axis_terms) for axis_terms in table)


def llf(left, right):
    """Independent conservative flux and signed wave quantities."""
    l, r = Q(left), Q(right)
    f_l, f_r = l * l / 2, r * r / 2
    speed = max(abs(l), abs(r))
    flux = (f_l + f_r - speed * (r - l)) / 2
    if speed == 0:
        return flux, (f_l, f_r, -speed, speed, None, None, None, None)
    minus, plus = flux - f_l, f_r - flux
    waves = (-minus / speed, plus / speed)
    return flux, (f_l, f_r, -speed, speed, *waves, minus, plus)
