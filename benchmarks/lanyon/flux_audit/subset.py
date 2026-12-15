"""Fail-closed parser for the pinned straight-line flux subset."""
from dataclasses import dataclass
from fractions import Fraction
import math
import re

from models import STANDARD_AXES
from rational import Polynomial

ALLOWED_INCLUDES = ("math.h", "stdlib.h", "stdbool.h")
ARGUMENTS = {"coordinates": "C", "parameters": "P", "state": "U", "flux": "flux"}
IDENTIFIER = r"[A-Za-z_][A-Za-z_0-9]*"
DOUBLE = r"(?:[0-9]+\.[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?|[0-9]+[eE][+-]?[0-9]+"
TOKENS = re.compile(rf"\s+|{IDENTIFIER}|{DOUBLE}|->|[()=;+*/-]|.", re.DOTALL)
COMMENT_OR_QUOTE = re.compile(r"""//[^\n]*|/\*[\s\S]*?\*/|"[^"\n]*"|'[^'\n]*'""")


class Unsupported(ValueError):
    """The source does not fit the audited subset."""


def without_comments(text):
    return COMMENT_OR_QUOTE.sub(
        lambda match: "\n" * match[0].count("\n") + " " if match[0].startswith("/") else match[0],
        text,
    )


def source_text(data):
    if not data.isascii():
        raise Unsupported("source must be ASCII")
    text = data.decode("ascii")
    if any(spelling in text for spelling in ("\\", "??", "%:")):
        raise Unsupported("unmodeled preprocessing spelling")
    text = without_comments(text)
    includes = []
    for line in text.splitlines():
        if line.lstrip().startswith("#"):
            known = re.fullmatch(r"[ \t]*#[ \t]*include[ \t]+<([a-z.]+)>[ \t]*", line)
            if not known or known[1] not in ALLOWED_INCLUDES:
                raise Unsupported(f"unmodeled directive {line.strip()}")
            includes.append(known[1])
    if len(includes) != len(ALLOWED_INCLUDES) or set(includes) != set(ALLOWED_INCLUDES):
        raise Unsupported("wrong standard include set")
    return text, tuple(includes)


def tokens(text):
    if "++" in text or "--" in text:
        raise Unsupported("unmodeled increment or decrement")
    return tuple(tok for tok in TOKENS.findall(text) if not tok.isspace())


def check_structs(text, model):
    verified = {}
    for role, fields in model.fields.items():
        name = f"{model.prefix}_{role}"
        blocks = re.findall(rf"\btypedef\s+struct\s*\{{([^{{}}]*)\}}\s*{name}\s*;", text)
        pattern = r"(?:\s*double\s+" + IDENTIFIER + r"\s*;)*\s*"
        if len(blocks) != 1 or not re.fullmatch(pattern, blocks[0]):
            raise Unsupported(f"unsupported {name} declaration")
        names = tuple(re.findall(rf"\bdouble\s+({IDENTIFIER})\s*;", blocks[0]))
        if len(names) != len(fields) or set(names) != set(fields):
            raise Unsupported(f"wrong {name} fields")
        verified[role] = names
    return verified


def flux_tokens(text, model, axis):
    name = f"{model.prefix}_{axis}_flux"
    patterns = re.findall(
        rf"\bstatic\s+inline\s+void\s+{name}\s*\(([^{{}}]*)\)\s*\{{([^{{}}]*)\}}",
        text,
    )
    if len(patterns) != 1:
        raise Unsupported(f"unsupported or missing {name} definition")
    declaration = ", ".join(
        f"{'const ' if role != 'flux' else ''}{model.prefix}_{role} *{argument}"
        for role, argument in ARGUMENTS.items()
    )
    if tokens(patterns[0][0]) != tokens(declaration):
        raise Unsupported(f"wrong {name} argument list")
    return tokens(patterns[0][0]), tokens(patterns[0][1])


def check_axis_set(text, model):
    alternatives = "|".join(STANDARD_AXES)
    expected = re.findall(
        rf"\bvoid\s+{model.prefix}_({alternatives})_flux\s*\([^{{}}]*\)\s*\{{", text)
    if len(expected) != len(model.axes) or set(expected) != set(model.axes):
        raise Unsupported("wrong set of axis flux definitions")


@dataclass(frozen=True)
class Expression:
    polynomial: Polynomial
    valid_factor: bool = False


class Body:
    def __init__(self, model, body):
        self.model = model
        self.body = iter(body)
        self.lookahead = next(self.body, None)
        self.locals = set()
        self.outputs = {}
        self.obligations = set()

    def take(self, expected=None):
        got = self.lookahead
        if got is None or (expected is not None and got != expected):
            raise Unsupported(f"expected {expected or 'token'}, found {got!r}")
        self.lookahead = next(self.body, None)
        return got

    def run(self):
        while self.lookahead == "double":
            self.take("double")
            name = self.take()
            self.take("=")
            argument = self.take()
            self.take("->")
            role = next((r for r, a in ARGUMENTS.items() if a == argument and r != "flux"), None)
            if role is None or self.take() != name or name not in self.model.fields[role]:
                raise Unsupported(f"wrong local binding for {name}")
            if name in self.locals:
                raise Unsupported(f"duplicate local {name}")
            self.locals.add(name)
            self.take(";")
        while self.lookahead is not None:
            self.take("flux")
            self.take("->")
            name = self.take()
            if name not in self.model.fields["flux"] or name in self.outputs:
                raise Unsupported(f"unknown or duplicate flux output {name}")
            self.take("=")
            self.outputs[name] = self.sum().polynomial
            self.take(";")
        inputs = self.model.axes + self.model.parameters + self.model.state
        missing_loads = set(inputs) - self.locals
        if missing_loads:
            raise Unsupported("missing local loads " + ", ".join(sorted(missing_loads)))
        missing = set(self.model.fields["flux"]) - self.outputs.keys()
        if missing:
            raise Unsupported("missing flux output " + ", ".join(sorted(missing)))
        return self.outputs, sorted(self.obligations)

    def sum(self):
        value = self.product()
        while self.lookahead in ("+", "-"):
            operator = self.take()
            right = self.product().polynomial
            value = Expression(value.polynomial + right if operator == "+" else value.polynomial - right)
        return value

    def product(self):
        value = self.atom()
        while self.lookahead in ("*", "/"):
            operator = self.take()
            right = self.atom()
            if operator == "*":
                value = Expression(value.polynomial * right.polynomial,
                                   value.valid_factor and right.valid_factor)
            else:
                # Check the original factor grammar and its nonzero coefficient.
                # This rejects sums and nested divisions before normalization.
                if not right.valid_factor or len(right.polynomial.terms) != 1:
                    raise Unsupported("illegal divisor, expected a product of nonzero literals and positive rho or m")
                (powers, coefficient), = right.polynomial.terms.items()
                self.obligations.update(f"{name} > 0" for name, _ in powers)
                if coefficient != 1 or not powers:
                    self.obligations.add(f"{coefficient} != 0")
                value = Expression(value.polynomial / right.polynomial)
        return value

    def atom(self):
        token = self.take()
        if token == "(":
            value = self.sum()
            self.take(")")
            return value
        if token in ("+", "-"):
            value = self.atom()
            return Expression(-value.polynomial if token == "-" else value.polynomial, value.valid_factor)
        if re.fullmatch(DOUBLE, token):
            value = Fraction(token)
            binary = float(token)
            if not math.isfinite(binary) or Fraction.from_float(binary) != value:
                raise Unsupported(f"literal is not exactly representable in binary64: {token}")
            return Expression(Polynomial.constant(value), bool(value))
        if token in self.locals:
            return Expression(Polynomial.variable(token), token in self.model.divisors)
        raise Unsupported(f"unmodeled expression token {token!r}")


def check_expansion(source, expanded, model):
    """Reject substitutions even when the resulting expression would be equivalent."""
    check_axis_set(expanded, model)
    if check_structs(source, model) != check_structs(expanded, model):
        raise Unsupported("preprocessor changed a field declaration")
    for axis in model.axes:
        if flux_tokens(source, model, axis) != flux_tokens(expanded, model, axis):
            raise Unsupported(f"preprocessor changed the {axis} flux")
