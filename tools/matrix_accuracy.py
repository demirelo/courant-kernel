"""Measure smooth unit-period cell-average error for emitted matrix kernels."""

import argparse
import ctypes as ct
import json
import hashlib
import math
import platform
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SIZES = (32, 64, 128, 256)
FLAGS = ("-std=c11", "-O3", "-fno-fast-math", "-ffp-contract=off", "-shared", "-fPIC")
PTR = ct.POINTER(ct.c_double)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def build(spec, folder):
    source = folder / "input.json"
    source.write_text(json.dumps(spec))
    emitted = folder / "issued"
    subprocess.run(
        [
            sys.executable,
            "-B",
            "tools/compile_waves.py",
            "--spec",
            str(source),
            "--output",
            str(emitted),
        ],
        cwd=ROOT,
        check=True,
    )
    image = folder / "solver.so"
    src = emitted / "waves.c"
    subprocess.run(["clang", *FLAGS, str(src), "-lm", "-o", str(image)], check=True)
    fn = ct.CDLL(str(image)).ck_linear_wave_solve
    fn.argtypes = (
        [ct.c_size_t] * 3 + [ct.c_double] * 2 + [PTR, PTR, ct.c_void_p, ct.c_void_p]
    )
    fn.restype = ct.c_int
    return fn, hashlib.sha256(src.read_bytes()).hexdigest()


def unlimited(initial, axes):
    # For a mode depending on i+j all rows are cyclic shifts of row zero.
    # Evaluate the centered-slope control on that one periodic line.
    def stage(q):
        slope = (np.roll(q, -1, axis=0) - np.roll(q, 1, axis=0)) * 0.25
        left = q + slope
        right = np.roll(q - slope, -1, axis=0)
        delta = np.zeros_like(q)
        for a in axes:
            flux = ((left + right) @ a.T - (right - left) @ (a @ a).T) * 0.5
            delta += np.roll(flux, 1, axis=0) - flux
        return q + 0.25 * delta

    q = initial.copy()
    for _ in range(len(q)):
        q = 0.5 * (q + stage(stage(q)))
    return q


def errors(fn, matrices, k, v, speed, n):
    axes = [a for a, active in zip(matrices, k, strict=True) if active]
    require(axes and all(j in (0, 1) for j in k), "positive unit wave numbers")
    require(
        np.max(abs(v)) == 1
        and speed != 0
        and np.max(abs(sum(axes) @ v - speed * v)) < 1e-14,
        "eigenpair",
    )
    ny = 1 if len(k) == 1 else n
    y, x = np.mgrid[:ny, :n]
    phase = ((x + 0.5) * k[0] + (y + 0.5) * (k[1] if ny > 1 else 0)) / n
    scale = np.sinc(1 / n) ** sum(k)

    def average(t):
        return np.ascontiguousarray(
            (scale * np.cos(2 * np.pi * (phase - speed * t)))[..., None] * v
        )

    initial, exact = average(0.0), average(0.25)
    before = initial.tobytes()
    out = np.full_like(initial, np.nan)
    status = fn(
        n,
        ny,
        n,
        0.25,
        0 if ny == 1 else 0.25,
        initial.ctypes.data_as(PTR),
        out.ctypes.data_as(PTR),
        None,
        None,
    )
    if status != 0 or initial.tobytes() != before or not np.isfinite(out).all():
        return dict(
            n=n,
            status=status,
            unchanged=initial.tobytes() == before,
            finite=bool(np.isfinite(out).all()),
            failure="invalid generated solve",
        )
    mass = float(abs((out - initial).mean(axis=(0, 1))).max())

    def profile(q):
        return q[0] if k[0] else q[:, 0]

    reference = unlimited(profile(initial), axes)
    return {
        "n": n,
        "mass_drift": mass,
        "initial_sha256": hashlib.sha256(before).hexdigest(),
        "limited": float(np.mean(abs(out - exact), axis=(0, 1)).max()),
        "centered": float(np.mean(abs(reference - profile(exact)), axis=0).max()),
        "field_sha256": hashlib.sha256(out.tobytes()).hexdigest(),
    }


def stationary(fn, vector):
    n = 32
    column = (np.arange(n) - 16) / 16
    initial = np.tile(column[None, :, None] * np.asarray(vector), (n, 1, 1))
    before = initial.tobytes()
    out = np.full_like(initial, np.nan)
    status = fn(
        n,
        n,
        n,
        0.25,
        0.25,
        initial.ctypes.data_as(PTR),
        out.ctypes.data_as(PTR),
        None,
        None,
    )
    return dict(
        status=status,
        initial_sha256=hashlib.sha256(before).hexdigest(),
        field_sha256=hashlib.sha256(out.tobytes()).hexdigest(),
        passed=status == 0
        and initial.tobytes() == before
        and np.array_equal(initial, out),
    )


def record(action, *args):
    try:
        result = action(*args)
        json.dumps(result, allow_nan=False)
        return result
    except Exception as exc:
        return dict(failure=str(exc), exception=type(exc).__name__, passed=False)


def study(spec, cases, folder, stationary_vector=None):
    fn, src = build(spec, folder)
    matrices = np.asarray(spec["matrices"], dtype=float)
    rows = []
    for k, vector, speed in cases:
        table = [
            dict(
                record(
                    errors, fn, matrices, k, np.asarray(vector, dtype=float), speed, n
                ),
                n=n,
            )
            for n in SIZES
        ]
        orders = {}
        passed = all(r.get("mass_drift", math.inf) <= 1e-11 for r in table)
        for method, gate in [("limited", 1.65), ("centered", 1.95)]:
            values = [r.get(method, 0) for r in table]
            if not all(math.isfinite(x) and x > 0 for x in values):
                passed = False
                continue
            seq = [math.log2(a) - math.log2(b) for a, b in zip(values, values[1:])]
            orders[method] = seq
            passed = passed and min(seq) > 0 and seq[-1] >= gate
        rows.append(
            dict(
                k=k,
                vector=vector,
                speed=speed,
                errors=table,
                orders=orders,
                passed=passed,
            )
        )
    result = dict(
        spec=spec,
        generated_sha256=src,
        cases=rows,
        passed=bool(rows) and all(row["passed"] for row in rows),
    )
    if stationary_vector is not None:
        result["stationary"] = record(stationary, fn, stationary_vector)
        result["passed"] &= result["stationary"]["passed"]
    return result


def calibrate():
    a = [[0, -1], [-1, 0]]
    b = [[0, 1], [1, 0]]
    c = [[1, 0, 0], [0, -1, 0], [0, 0, 0]]
    results = []
    for matrices, cases in [
        ([a], [([1], [1, -1], 1), ([1], [1, 1], -1)]),
        ([a, a], [([1, 1], [1, -1], 2)]),
        ([a, b], [([1, 0], [1, -1], 1), ([0, 1], [1, 1], 1)]),
        ([c, c], [([1, 0], [1, 0, 0], 1)]),
    ]:
        with tempfile.TemporaryDirectory() as tmp:
            spec = dict(version=1, matrices=matrices)
            results.append(
                dict(
                    record(
                        study,
                        spec,
                        cases,
                        Path(tmp),
                        [0, 0, 1] if matrices[0] == c else None,
                    ),
                    spec=spec,
                )
            )
    return dict(
        systems=results,
        passed=all(r["passed"] for r in results),
        architecture=platform.machine(),
        os=platform.platform(),
        python=platform.python_version(),
        numpy=np.__version__,
        flags=FLAGS,
        clang=subprocess.check_output(["clang", "--version"], text=True).splitlines()[
            0
        ],
        lean=(ROOT / "lean-toolchain").read_text().strip(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with args.output.open("x") as stream:
        report = record(calibrate)
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    raise SystemExit(0 if report["passed"] else 1)
