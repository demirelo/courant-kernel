"""Deliberate faults on a well-conditioned streaming example."""
from dataclasses import replace
from decimal import Decimal
from fractions import Fraction as Q

import faces
import models
from native_lf import Result


def face_controls():
    model = models.model_for("ElectrostaticVlasov", "es_vlasov_1x1v")
    l = dict(x=Q(0), vx=Q(2), Ex=Q(1), q=Q(-1), m=Q(1), f=Q(1))
    r = dict(l, x=Q(1), f=Q(3))
    zero = dict(f=0.0, Ex=0.0)

    def vec(v):
        return dict(zero, f=v)

    raw = Result(0, -2., 2., zero, vec(4.), vec(2.), vec(6.), False)

    def classify(result):
        audit = faces.check(model, "x", l, r, result, Decimal(2))
        return sorted([k for k in ("flux", "sum", "split") if audit[k]]
                      + (["speed"] if audit["speed"] != "equal" else []))

    d = 1.e-9
    changes = {
        "baseline": (raw, []),
        "flux": (replace(raw, flux_left=vec(2*(1+d))), ["flux"]),
        "sum": (replace(raw, plus=vec(4*(1+d))), ["split", "sum"]),
        "split": (replace(raw, minus=vec(-4*d), plus=vec(4*(1+d))), ["split"]),
        "swap": (replace(raw, minus=raw.plus, plus=raw.minus), ["split"]),
        "reversed": (replace(raw, speed1=2., speed2=-2.), ["speed", "split"]),
        "speed": (replace(raw, speed1=-2*(1-d), speed2=2*(1-d),
                          minus=vec(2*d), plus=vec(4-2*d)), ["speed"]),
    }
    outcomes = {k: classify(v) for k, (v, _) in changes.items()}
    if outcomes != {k: expected for k, (_, expected) in changes.items()}:
        raise ValueError(f"fault detection changed {outcomes}")
    return outcomes
