#!/usr/bin/env python3
"""Solve periodic 2D advection and isotropic diffusion for a batch of fields."""
import argparse
import ctypes as ct
import json
import math
import operator
import sys
import subprocess
import tempfile
import threading
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FLAGS = ["-std=c11", "-O3", "-fno-fast-math", "-ffp-contract=off", "-shared", "-fPIC"]
PTR = ct.POINTER(ct.c_double)
ERRORS = ["ok", "invalid parameters or time step", "face Peclet number exceeds 2",
          "discrete divergence exceeds tolerance", "allocation failed", "nonfinite data or result"]


class Config(ct.Structure):
    _fields_ = [("n", ct.c_size_t), ("batch", ct.c_size_t),
                ("diffusivity", ct.c_double), ("final_time", ct.c_double),
                ("divergence_tol", ct.c_double), ("east", PTR), ("north", PTR)]


class Info(ct.Structure):
    _fields_ = [("steps", ct.c_size_t), ("dt", ct.c_double),
                ("max_peclet", ct.c_double), ("max_abs_divergence", ct.c_double)]


def ptr(a):
    return a.ctypes.data_as(PTR)


def build(folder, adapter=None):
    target = Path(folder) / "ad2.so"
    files = [str(ROOT / "solver/ck_ad2.c")]
    if adapter is not None:
        files.extend(["-I", str(adapter), str(ROOT / "benchmarks/ad2/adapter.c")])
    subprocess.run(["cc", *FLAGS, "-I", str(ROOT / "solver"), *files, "-o", str(target),
                    "-lm"], check=True)
    return ct.CDLL(str(target.resolve()))


def solve(lib, initial, east, north, diffusivity, final_time, tol=sys.float_info.max, mode=None):
    """Read [y,x,batch] fields. Modes other than None are benchmark-only."""
    if any(np.asarray(v).dtype.kind not in "iuf" for v in (initial, east, north)):
        raise ValueError("use real numeric arrays")
    field, east, north = (np.require(v, dtype=np.float64, requirements=["C", "A"])
                          for v in (initial, east, north))
    if field.ndim != 3 or field.shape[0] != field.shape[1] or field.shape[0] < 3 or not field.shape[2]:
        raise ValueError("expected initial shape [N,N,batch], N >= 3 and batch >= 1")
    if east.shape != field.shape[:2] or north.shape != east.shape:
        raise ValueError("expected east and north face arrays of shape [N,N]")
    cfg = Config(len(field), field.shape[2], diffusivity, final_time, tol, ptr(east), ptr(north))
    out = np.empty_like(field)
    if mode is None:
        plan = ct.c_void_p()
        lib.ck_ad2_plan_create.argtypes = [ct.POINTER(Config), ct.POINTER(ct.c_void_p)]
        lib.ck_ad2_plan_info.argtypes = [ct.c_void_p]
        lib.ck_ad2_plan_info.restype = Info
        lib.ck_ad2_solve.argtypes = [ct.c_void_p, PTR, PTR]
        lib.ck_ad2_plan_destroy.argtypes = [ct.c_void_p]
        lib.ck_ad2_plan_destroy.restype = None
        rc = lib.ck_ad2_plan_create(ct.byref(cfg), ct.byref(plan))
        if rc:
            raise ValueError(ERRORS[rc])
        try:
            info = lib.ck_ad2_plan_info(plan)
            rc = lib.ck_ad2_solve(plan, ptr(field), ptr(out))
        finally:
            lib.ck_ad2_plan_destroy(plan)
    else:
        info = Info()
        lib.compare_solve.argtypes = [ct.c_int, ct.POINTER(Config), PTR, PTR, ct.POINTER(Info)]
        rc = lib.compare_solve(mode, ct.byref(cfg), ptr(field), ptr(out), ct.byref(info))
    if rc:
        raise ValueError(ERRORS[rc])
    metrics = {key: getattr(info, key) for key, _ in Info._fields_}
    # Evaluate the exact-model formulas at the measured divergence. These
    # diagnostics do not include floating-point errors in the stencil.
    per_step = info.dt * info.max_abs_divergence
    # Avoid rounding away a tiny increment before raising to the step count.
    full_run = math.expm1(info.steps * math.log1p(per_step))
    for span, increment in (("per_step", per_step), ("full_run", full_run)):
        metrics[f"sup_growth_increment_{span}"] = increment
        metrics[f"sup_growth_factor_estimate_{span}"] = (
            math.nextafter(1.0 + increment, math.inf) if increment else 1.0)
    return out, metrics


class PreparedSolver:
    """Reuse one plan for fields that share a grid, faces, time step and tolerance.

    This class is optional. Its outputs and metrics match those of solve().
    Use a with block or call close(), because each instance owns a C plan.
    Calls on one instance run one at a time. Changes to the face arrays after
    construction have no effect. Keep the floating-point environment fixed.
    """

    def __init__(self, lib, east, north, diffusivity, final_time, *, batch=1,
                 tol=sys.float_info.max):
        if any(np.asarray(v).dtype.kind not in "iuf" for v in (east, north)):
            raise ValueError("use real numeric arrays")
        east, north = (np.require(v, dtype=np.float64, requirements=["C", "A"])
                       for v in (east, north))
        if (east.ndim != 2 or east.shape[0] != east.shape[1] or len(east) < 3
                or north.shape != east.shape):
            raise ValueError("expected east and north face arrays of shape [N,N], N >= 3")
        batch = operator.index(batch)
        if not 1 <= batch <= ct.c_size_t(-1).value:
            raise ValueError("expected batch within positive size_t range")
        self._lock = threading.Lock()
        self._shape = (*east.shape, batch)
        lib.ck_ad2_plan_create.argtypes = [ct.POINTER(Config), ct.POINTER(ct.c_void_p)]
        lib.ck_ad2_plan_info.argtypes = [ct.c_void_p]
        lib.ck_ad2_plan_info.restype = Info
        lib.ck_ad2_solve.argtypes = [ct.c_void_p, PTR, PTR]
        lib.ck_ad2_plan_destroy.argtypes = [ct.c_void_p]
        lib.ck_ad2_plan_destroy.restype = None
        cfg = Config(len(east), batch, diffusivity, final_time, tol, ptr(east), ptr(north))
        plan = ct.c_void_p()
        rc = lib.ck_ad2_plan_create(ct.byref(cfg), ct.byref(plan))
        if rc:
            raise ValueError(ERRORS[rc])
        self._lib, self._plan = lib, plan

    def __copy__(self):
        raise TypeError("prepared solver owns a noncopyable C plan")

    def __deepcopy__(self, memo):
        raise TypeError("prepared solver owns a noncopyable C plan")

    def __enter__(self):
        if self._plan is None:
            raise ValueError("solver is closed")
        return self

    def __exit__(self, *exc):
        self.close()

    def close(self):
        """Release the plan. Further calls have no effect."""
        with self._lock:
            plan, self._plan = self._plan, None
            if plan is not None:
                self._lib.ck_ad2_plan_destroy(plan)

    def solve(self, initial):
        """Solve one [y,x,batch] field and return (output, metrics)."""
        if np.asarray(initial).dtype.kind not in "iuf":
            raise ValueError("use real numeric arrays")
        field = np.require(initial, dtype=np.float64, requirements=["C", "A"])
        if field.shape != self._shape:
            raise ValueError(f"expected initial shape {list(self._shape)}")
        out = np.empty_like(field)
        with self._lock:
            if self._plan is None:
                raise ValueError("solver is closed")
            info = self._lib.ck_ad2_plan_info(self._plan)
            rc = self._lib.ck_ad2_solve(self._plan, ptr(field), ptr(out))
        if rc:
            raise ValueError(ERRORS[rc])
        # Keep these formulas identical to solve(); the parity test compares them.
        metrics = {key: getattr(info, key) for key, _ in Info._fields_}
        per_step = info.dt * info.max_abs_divergence
        full_run = math.expm1(info.steps * math.log1p(per_step))
        for span, increment in (("per_step", per_step), ("full_run", full_run)):
            metrics[f"sup_growth_increment_{span}"] = increment
            metrics[f"sup_growth_factor_estimate_{span}"] = (
                math.nextafter(1.0 + increment, math.inf) if increment else 1.0)
        return out, metrics


def demo(n):
    if n < 3:
        raise ValueError("use at least three cells per axis")
    y, x = np.indices((n, n)) + 0.5
    q = 0.5 + 0.5*np.sinc(1/n)**2*np.cos(2*np.pi*(x+y)/n)
    return q[:, :, None], np.full_like(q, 0.125), np.full_like(q, -0.0625)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--input", type=Path, help="NPZ containing initial, east, north")
    group.add_argument("--demo", type=int, metavar="N", help="use a periodic Fourier mode")
    p.add_argument("--time", type=float, default=1.0)
    p.add_argument("--diffusivity", type=float, default=0.002)
    p.add_argument("--out", type=Path, required=True, help="new NumPy field file (.npy)")
    args = p.parse_args()
    try:
        if args.input:
            with np.load(args.input, allow_pickle=False) as data:
                arrays = tuple(data[key] for key in ("initial", "east", "north"))
        else:
            arrays = demo(args.demo)
        with tempfile.TemporaryDirectory() as tmp:
            out, report = solve(build(tmp), *arrays, args.diffusivity, args.time)
        report.update(shape=list(out.shape), minimum=float(out.min()), maximum=float(out.max()),
                      final_time=args.time, diffusivity=args.diffusivity,
                      evidence="binary64 numerical result with measured diagnostics")
        delta = out.mean(axis=(0,1)) - arrays[0].mean(axis=(0,1), dtype=np.float64)
        report["max_abs_mass_drift"] = float(np.abs(delta).max())
        message = json.dumps(report, allow_nan=False, indent=2)
        with args.out.open("xb") as f:
            np.save(f, out, allow_pickle=False)
        print(message)
    except (KeyError, ValueError, OSError, subprocess.CalledProcessError, TypeError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
