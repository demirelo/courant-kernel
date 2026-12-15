"""Build timed batches without using public waves or cached solutions."""
from dataclasses import asdict
import hashlib
import math
from pathlib import Path
import random
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "vector_lf"))
import vector_run as vector
from vector_run import native_lf
import replay
import models

SEEDS = (2026121501, 2026121502)


def assert_equal(ref, opt):
    """Canonical JSON distinguishes signed zeros and round-trips finite floats."""
    for result in (ref[0], opt[0]):
        groups = (result.minus, result.plus, result.flux_left, result.flux_right)
        if (result.status or result.guarded or not all(math.isfinite(s) for s in (result.speed1, result.speed2))
                or not all(math.isfinite(x) for g in groups for x in g.values())):
            raise ValueError("invalid signed fluctuations")
    if replay.encode((asdict(ref[0]), ref[1])) != replay.encode((asdict(opt[0]), opt[1])):
        raise ValueError("binary64 result or certificate mismatch")


def face(model, axis, left, right):
    def values(q):
        if any(float(v) != v or not math.isfinite(float(v)) for v in q.values()):
            raise ValueError("timed inputs must be exact finite binary64 values")
        fluxes = models.reference(model, axis, q)
        return ({k: float(v) for k, v in q.items()},
                {k: float(fluxes["flux_" + k]) for k in model.state})

    l, fl = values(left)
    r, fr = values(right)
    return model, axis, l, r, fl, fr


def batches(seed):
    if seed not in SEEDS:
        raise ValueError("unknown campaign seed")
    rng = random.Random(seed)
    seen = set()
    options = []
    for pin in replay.pin_expectations():
        model = pin.model
        module = vector.field if model.kind in ("maxwell", "vlasov") else vector.gas
        for axis in model.axes:
            choices = tuple(module.pairs(model, axis).values())
            if len(choices) != 40:
                raise ValueError("incomplete frozen pool")
            options.append((model, axis, choices))
    if len(options) != 72:
        raise ValueError("missing vector directions")
    for mode in ("normal", "stress"):
        order = ["AB", "BA"] * 6
        rng.shuffle(order)
        for index, assignment in enumerate([rng.choice(["AB", "BA"]), *order]):
            cases = [face(model, axis, *points) for model, axis, choices in options
                     for points in rng.sample(choices, 4)]
            rng.shuffle(cases)
            data = replay.encode([(m.prefix, *args) for m, *args in cases])
            digest = hashlib.sha256(data).hexdigest()
            if digest in seen:
                raise ValueError("repeated batch")
            seen.add(digest)
            yield dict(mode=mode, index=index, order=assignment, sha256=digest, faces=tuple(cases))
