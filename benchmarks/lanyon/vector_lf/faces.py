"""Check each signed LF split independently of the physical speed oracle."""
from dataclasses import replace
from fractions import Fraction as Q
from functools import lru_cache
import math

import models
from rational import Polynomial

REL = Q(1, 10**12)
SPEED = Q(1, 10**13)


@lru_cache(maxsize=None)
def fluxes(model, axis):
    expressions = models.reference(model, axis)
    return {k: Polynomial.coerce(expressions["flux_" + k]) for k in model.state}


def physical(model, axis, q):
    return {k: poly.evaluate(q) for k, poly in fluxes(model, axis).items()}


def relation(result, bound):
    lo, hi = result.speed1, result.speed2
    if not (math.isfinite(lo) and math.isfinite(hi) and lo == -hi and hi >= 0):
        return "invalid"
    delta = Q(hi) - Q(bound)
    if abs(delta) <= Q(bound) * SPEED:
        return "equal"
    return "over" if delta > 0 else "under"


def close(actual, expected, scale):
    return math.isfinite(actual) and abs(Q(actual) - expected) <= REL * scale


def check(model, axis, left, right, result, bound):
    if result.status or not bound.is_finite() or bound < 0:
        raise ValueError("invalid predicate or independent speed")
    speed = relation(result, bound)
    speeds = result.speed1, result.speed2
    a = max(abs(Q(v)) for v in speeds) if all(map(math.isfinite, speeds)) else None
    fl, fr = physical(model, axis, left), physical(model, axis, right)
    equal = all(left[k] == right[k] for k in model.state)
    failures = {name: [] for name in ("flux", "sum", "split", "nonfinite")}
    for k in model.state:
        (l, ls), (r, rs) = fl[k], fr[k]
        if not (close(result.flux_left[k], l, ls) and close(result.flux_right[k], r, rs)):
            failures["flux"].append(k)
        m, p = result.minus[k], result.plus[k]
        finite = math.isfinite(m) and math.isfinite(p)
        if not finite or a is None or not all(map(math.isfinite, (result.flux_left[k], result.flux_right[k]))):
            failures["nonfinite"].append(k)
        if a is None or not finite:
            failures["sum"].append(k)
            failures["split"].append(k)
            continue
        scale = ls + rs + a * (abs(left[k]) + abs(right[k]))
        jump = a * (right[k] - left[k])
        if abs(Q(m) + Q(p) - (r - l)) > REL * scale:
            failures["sum"].append(k)
        if (speed == "invalid" or (equal and (m != 0 or p != 0))
                or not close(m, (r - l - jump) / 2, scale / 2)
                or not close(p, (r - l + jump) / 2, scale / 2)):
            failures["split"].append(k)
    return dict(speed=speed, bound=bound, **failures)


def guard(model, axis, left, right, raw, bound):
    """A separate zero-speed Vlasov adapter. Keep raw input and output unchanged."""
    if (model.kind != "vlasov" or raw.status or bound != 0
            or raw.speed1 != 0 or raw.speed2 != 0 or raw.guarded):
        raise ValueError("guard requires a raw stationary Vlasov result")
    fl, fr = physical(model, axis, left), physical(model, axis, right)
    for k in model.state:
        if not (fl[k][0] == fr[k][0] == raw.flux_left[k] == raw.flux_right[k]):
            raise ValueError("zero speed with nonmatching physical flux")
    zeros = dict.fromkeys(model.state, 0.0)
    return replace(raw, minus=zeros, plus=zeros.copy(), guarded=True)
