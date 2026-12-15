"""Compare the emitted C with exact fluctuation-form Euler steps on complete five-cell stencils."""

import argparse
import ctypes as ct
import hashlib
import struct
import subprocess
import tempfile
from fractions import Fraction
from itertools import product
from pathlib import Path

from bg_protocol import HERE, ROOT, dump, require, sha

SOURCE = HERE / "generated.c"
DRIVER = ROOT / "solver/burgers.c"
FLAGS = ["-std=c11", "-O3", "-fno-fast-math", "-ffp-contract=off", "-shared", "-fPIC", "-Isolver"]


class Config(ct.Structure):
    _fields_ = [
        ("cells", ct.c_size_t),
        ("length", ct.c_double),
        ("speed_bound", ct.c_double),
        ("time", ct.c_double),
        ("cfl", ct.c_double),
        ("periodic", ct.c_int),
    ]


def reference(q, periodic):
    # Use the median of the two differences and zero instead of the emitted limiter.
    left, right = [], []
    for i, v in enumerate(q):
        low = q[i - 1] if periodic or i else v
        high = q[(i + 1) % len(q)] if periodic or i < len(q) - 1 else v
        half = sorted([v - low, high - v, Fraction(0)])[1] / 2
        left.append(v - half)
        right.append(v + half)
    residual = [(r * r - l * l) / 2 for l, r in zip(left, right, strict=True)]
    for i in range(len(q) - 1 + periodic):
        j = (i + 1) % len(q)
        a, b = right[i], left[j]
        # Factor the flux jump through the exact secant speed.
        speed = max(abs(a), abs(b))
        secant = (a + b) / 2
        residual[i] += (secant - speed) * (b - a) / 2
        residual[j] += (secant + speed) * (b - a) / 2
    transfer = Fraction(0) if periodic else (q[0] ** 2 - q[-1] ** 2) / 2
    require(sum(residual) == -transfer, "reference mass")
    return [v - r / 4 for v, r in zip(q, residual, strict=True)] + [transfer]


def evaluate(lib):
    ptr = ct.c_void_p
    emit = lib.bg_generated_euler
    emit.argtypes = [ptr, ptr, ptr]
    emit.restype = ct.c_double
    lib.burgers_create.argtypes = [ptr, ptr, ptr]
    lib.ck_burgers_plan_destroy.argtypes = [ptr]
    lib.ck_burgers_plan_destroy.restype = None
    count = 0
    digest = hashlib.sha256()
    five = ct.c_double * 5
    for periodic in [0, 1]:
        cfg = Config(5, 5, 1, 0.25, 0.25, periodic)
        p = ptr()
        require(lib.burgers_create(ct.byref(cfg), ct.byref(p), emit) == 0, "invalid plan")
        try:
            for values in product((-8, -3, 0, 2, 8), repeat=5):
                q = [Fraction(x, 8) for x in values]
                expected = reference(q, periodic)
                inp = five(*q)
                out = five(*([float("nan")] * 5))
                rate = emit(p, inp, out)
                require(list(inp) == q and [*out, rate] == expected, "wrong Euler stencil or rate")
                # Compare zero signs separately in the full Lean Float replay.
                digest.update(struct.pack("<6d", *expected))
                count += 1
        finally:
            lib.ck_burgers_plan_destroy(p)
    return {
        "stencils": count,
        "scalars": count * 6,
        "rational_sha256": digest.hexdigest(),
        "source_sha256": sha(SOURCE),
        "driver_sha256": sha(DRIVER),
        "flags": FLAGS,
    }


def check():
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "check.so"
        subprocess.run(
            ["clang", *FLAGS, str(DRIVER), str(SOURCE), "-lm", "-o", str(path)], cwd=ROOT, check=True
        )
        return evaluate(ct.CDLL(str(path)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    dump(parser.parse_args().output, check())
