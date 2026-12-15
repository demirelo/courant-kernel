"""Compare the generated point operators to independently projected Maxwell fields."""

import argparse
import ctypes as ct
import hashlib
import json
import math
import random
import struct
import subprocess
import tempfile
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
FLAGS = ["-std=c11", "-O3", "-fno-fast-math", "-ffp-contract=off", "-Wall", "-Wextra", "-Wpedantic", "-Werror"]
SEED = 2026122802
ZERO = (0,) * 6


def require(condition, why):
    if not condition:
        raise ValueError(why)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def rotate(axis, v):
    """Cross the coordinate normal with one physical vector."""
    j, k = (axis + 1) % 3, (axis + 2) % 3
    result = [0] * 3
    result[j], result[k] = -v[k], v[j]
    return tuple(result)


def flux(axis, q):
    return tuple(-x for x in rotate(axis, q[3:])) + rotate(axis, q[:3])


def project(axis, sign, q):
    a = flux(axis, q)
    square = flux(axis, a)
    return tuple(Q(x + sign * y, 2) for x, y in zip(square, a, strict=True))


def limit(a, b):
    if a * b <= 0:
        return 0
    return a if abs(a) < abs(b) else b


def traces(axis, window):
    # Project first. Each nonzero projector coordinate is one half
    # of a single signed characteristic, up to an overall sign.
    center, slope = ZERO, ZERO
    for sign in (1, -1):
        lo, mid, hi = [project(axis, sign, q) for q in window]
        center = add(center, mid)
        slope = add(slope, tuple(Q(limit(x, y), 2) for x, y in zip(sub(mid, lo), sub(hi, mid), strict=True)))
    return sub(center, slope), add(center, slope)


def reference(axis, states):
    left, right = traces(axis, states[:3])
    near, far = traces(axis, states[1:])
    jump = sub(near, right)
    minus = tuple(-v for v in project(axis, -1, jump))
    plus = project(axis, 1, jump)
    volume = flux(axis, sub(right, left))
    return (*left, *right, *near, *far, *minus, *plus, *volume)


def windows(axis):
    # Every coordinate is an integer multiple of 1/16, with magnitude at most two.
    for i in range(6):
        for sign in (-1, 1):
            q = tuple(sign * int(j == i) for j in range(6))
            yield "coordinate", (ZERO, q, ZERO, ZERO)
            for speed in (-1, 1):
                wave = project(axis, speed, q)
                if wave != ZERO:
                    yield "pure_mode", (sub(ZERO, wave), ZERO, wave, add(wave, wave))
    # Give every longitudinal input component either sign of zero, independently.
    for background in ("signed_zero", "signed_mixed"):
        for signs in product((0.0, -0.0), repeat=8):
            values = iter(signs)
            yield (
                background,
                tuple(
                    tuple(
                        next(values)
                        if i % 3 == axis
                        else (0 if background == "signed_zero" else Q((7 * j + 3 * i) % 13 - 6, 16))
                        for i in range(6)
                    )
                    for j in range(4)
                ),
            )
    rng = random.Random(SEED + axis)
    for _ in range(384):
        yield "mixed", tuple(tuple(Q(rng.randrange(-32, 33), 16) for _ in range(6)) for _ in range(4))


def compile_probe(folder):
    lib = folder / "probe.so"
    command = ["clang", *FLAGS, "-fPIC", "-shared", "-Isolver", str(HERE / "probe.c"), "-lm", "-o", str(lib)]
    subprocess.run(command, cwd=ROOT, check=True)
    function = ct.CDLL(str(lib)).ck_mx_probe
    function.argtypes = [ct.c_int, ct.c_int, ct.c_void_p, ct.c_void_p]
    function.restype = ct.c_int
    return function


def probe(function, axis, states):
    inputs = (ct.c_double * 24)(*(v for q in states for v in q))
    initial = bytes(inputs)
    records = []
    for generated in (0, 1):
        outputs = (ct.c_double * 42)(*([math.nan] * 42))
        require(function(generated, axis, inputs, outputs) == 0, "rounding or direction")
        require(
            initial == bytes(inputs) and all(map(math.isfinite, outputs)), "input changed or unwritten output"
        )
        records.append(bytes(outputs))
    require(records[0] == records[1], "native point bits differ")
    return records[1]


def check(axis, states, raw):
    values = struct.unpack("=42d", raw)
    exact = reference(axis, tuple(tuple(map(Q, row)) for row in states))
    for i, (x, y) in enumerate(zip(values, exact, strict=True)):
        require(Q(x) == y, f"incorrect rational result for component {i}")
    for i in range(4):
        for j in (axis, axis + 3):
            require(math.copysign(1.0, values[i * 6 + j]) == 1.0, "negative longitudinal trace zero")
    return sum(math.copysign(1.0, x) < 0 and x == 0 for x in values)


def audit():
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        fn = compile_probe(Path(tmp))
        for axis in range(2):
            counts = {}
            neg = 0
            digest = hashlib.sha256()
            for label, s in windows(axis):
                raw = probe(fn, axis, s)
                neg += check(axis, s, raw)
                counts[label] = counts.get(label, 0) + 1
                digest.update(raw)
            require(neg > 0 and counts["signed_mixed"] == counts["signed_zero"] == 256, "signed zero coverage")
            rows.append(
                {
                    "axis": "xy"[axis],
                    "windows": counts,
                    "entries": 42 * sum(counts.values()),
                    "negative_zeros": neg,
                    "sha256": digest.hexdigest(),
                }
            )
    return {"flags": FLAGS, "seed": SEED, "axes": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    out = parser.parse_args().output
    report = json.dumps(audit(), indent=2, allow_nan=False)
    if out:
        with out.open("x") as handle:
            print(report, file=handle)
    else:
        print(report)
