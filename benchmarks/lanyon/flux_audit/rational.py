"""Exact Laurent polynomials of the audited binary64 inputs."""
from collections import defaultdict
from fractions import Fraction


def combine(a, b, sign=1):
    powers = defaultdict(int, a)
    for name, power in b:
        powers[name] += sign * power
    return tuple(sorted((name, power) for name, power in powers.items() if power))


class Polynomial:
    def __init__(self, terms):
        self.terms = {m: c for m, c in terms.items() if c}

    @staticmethod
    def constant(value):
        return Polynomial({(): Fraction(value)})

    @staticmethod
    def variable(name):
        return Polynomial({((name, 1),): Fraction(1)})

    @staticmethod
    def coerce(value):
        return value if isinstance(value, Polynomial) else Polynomial.constant(value)

    def __eq__(self, other):
        return self.terms == self.coerce(other).terms

    def __add__(self, other):
        terms = defaultdict(Fraction, self.terms)
        for monomial, coefficient in self.coerce(other).terms.items():
            terms[monomial] += coefficient
        return Polynomial(terms)

    __radd__ = __add__

    def __neg__(self):
        return Polynomial({m: -c for m, c in self.terms.items()})

    def __sub__(self, other):
        return self + (-self.coerce(other))

    def __rsub__(self, other):
        return self.coerce(other) + (-self)

    def __mul__(self, other):
        terms = defaultdict(Fraction)
        for a, c in self.terms.items():
            for b, d in self.coerce(other).terms.items():
                terms[combine(a, b)] += c * d
        return Polynomial(terms)

    __rmul__ = __mul__

    def __truediv__(self, other):
        terms = self.coerce(other).terms
        if len(terms) != 1:
            raise ValueError("division requires a nonzero monomial")
        (b, d), = terms.items()
        return Polynomial({combine(a, b, -1): c / d for a, c in self.terms.items()})

    def evaluate(self, inputs):
        """Return the exact value and the absolute expanded term sum."""
        total = scale = Fraction()
        for monomial, coefficient in self.terms.items():
            value = coefficient
            for name, power in monomial:
                value *= inputs[name] ** power
            total += value
            scale += abs(value)
        return total, scale

    def coefficients(self):
        return [
            {"powers": dict(monomial), "coefficient": str(coefficient)}
            for monomial, coefficient in sorted(self.terms.items())
        ]
