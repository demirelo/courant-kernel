#!/usr/bin/env python3
"""Solve constant-tensor advection–diffusion on a periodic cubic grid."""

import argparse
import ctypes as ct
import errno
import json
import math
import os
import subprocess
import tempfile
from pathlib import Path

if __name__ != "__main__":  # main() defers this import so --help and usage errors skip it
    import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FLAGS = ["-std=c11", "-O3", "-fno-lto", "-fno-fast-math", "-ffp-contract=off", "-shared", "-fPIC"]
PTR = ct.POINTER(ct.c_double)
POLICIES = {"auto": 0, "direct": 1, "fft": 2}
REASONS = (
    "none", "forced policy", "FFT grid ineligible", "below FFT step threshold", "above FFT step threshold",
    "FFT allocation failed", "FFT arithmetic failed",
)
ERRORS = (
    "ok", "invalid parameters or time step", "size, step count or elapsed time overflows",
    "symmetric tensor is outside the strict diagonal dominance margin",
    "time step exceeds the stability bound", "FFT requires a power-of-two grid of width 8 or greater",
    "allocation failed", "nonfinite result or input outside the numeric range", "work limit exceeded",
)
DEFAULT_A = (0.35, -0.20, 0.10)
DEFAULT_D = (0.005, 0.001, -0.0008, 0.001, 0.007, 0.0012, -0.0008, 0.0012, 0.006)
MAX_STEPS = 1 << 24
MAX_VERIFY_WORK = 1 << 23


class Config(ct.Structure):
    _fields_ = [
        ("n", ct.c_size_t), ("steps", ct.c_size_t), ("dt", ct.c_double),
        ("a", ct.c_double * 3), ("D", ct.c_double * 9),
    ]


class Stats(ct.Structure):
    _fields_ = [(key, ct.c_size_t) for key in (
        "steps", "rhs_evaluations", "forward_ffts", "inverse_ffts", "powered_modes",
    )] + [
        ("dt", ct.c_double), ("auto_threshold", ct.c_double), ("executed", ct.c_int), ("reason", ct.c_int),
    ]


def build(folder, *, fused=False):
    folder = Path(folder)
    target = folder / ("ad3_fused.so" if fused else "ad3.so")
    sources = [ROOT / "solver" / name for name in ("ck_ad3.c", "ck_ad3_fourier.c")]
    extra_flags = []
    if fused:
        if __package__:
            from .fuse_ad3 import render
        else:
            from fuse_ad3 import render
        sources[0] = folder / "ck_ad3_fused.c"
        sources[0].write_bytes(render().encode("utf-8"))
        extra_flags = ["-I", str(ROOT / "solver")]
    subprocess.run(["cc", *FLAGS, *extra_flags, *(str(p) for p in sources), "-lm", "-o", str(target)], check=True)
    lib = ct.CDLL(str(target.resolve()))
    lib.ck_ad3_solve.argtypes = [ct.POINTER(Config), ct.c_int, PTR, PTR, ct.POINTER(Stats)]
    lib.ck_ad3_solve.restype = ct.c_int
    return lib


def make_config(initial, steps, dt, a, diffusion):
    if initial.ndim != 3 or len(set(initial.shape)) != 1 or not 4 <= initial.shape[0] <= 256:
        raise ValueError("use a cubic [z,y,x] field with 4 to 256 cells per side")
    if initial.dtype.kind != "f" or initial.dtype.itemsize != 8:
        raise ValueError("use a NumPy binary64 field")
    if not 1 <= steps <= MAX_STEPS:
        raise ValueError(f"use 1 to {MAX_STEPS} steps")
    n = initial.shape[0]
    if dt is None:
        mixed = abs(diffusion[1] + diffusion[3]) + abs(diffusion[2] + diffusion[6]) + abs(diffusion[5] + diffusion[7])
        rate = n * sum(map(abs, a)) + n * n * (4 * (diffusion[0] + diffusion[4] + diffusion[8]) + mixed)
        if not math.isfinite(rate) or rate <= 0:
            raise ValueError("cannot compute a default time step for these coefficients")
        dt = 0.5 / rate
    return Config(n, steps, dt, (ct.c_double * 3)(*a), (ct.c_double * 9)(*diffusion))


def solve(lib, initial, cfg, policy):
    if initial.shape != (cfg.n, cfg.n, cfg.n) or initial.dtype.kind != "f" or initial.dtype.itemsize != 8:
        raise ValueError("the binary64 field must match the configured cube")
    field = np.require(initial, dtype=np.float64, requirements=["C", "A"])
    out = np.empty_like(field)
    stats = Stats()
    status = lib.ck_ad3_solve(ct.byref(cfg), POLICIES[policy], field.ctypes.data_as(PTR),
                             out.ctypes.data_as(PTR), ct.byref(stats))
    if status:
        raise ValueError(ERRORS[status] if status < len(ERRORS) else f"unknown solver status {status}")
    report = {key: getattr(stats, key) for key, _ in Stats._fields_ if key not in ("executed", "reason")}
    before, after = float(field.mean()), float(out.mean())
    report.update(
        method=("none", "direct", "fft")[stats.executed], reason=REASONS[stats.reason],
        final_time=stats.dt * stats.steps, shape=list(field.shape), a=list(cfg.a), tensor=list(cfg.D),
        initial_mass=before, final_mass=after, absolute_mass_drift=abs(after - before),
    )
    return out, report


def demo(n):
    if not 4 <= n <= 256:
        raise ValueError("use 4 to 256 cells per side")
    centers = (np.arange(n) + 0.5) * (2 * np.pi / n)
    x, y, z = centers[None, None, :], centers[None, :, None], centers[:, None, None]
    return 0.12 + 0.32 * np.sin(x + 2 * y - z) + 0.19 * np.cos(3 * z - x) - 0.13 * np.sin(y + z)


def central_difference(field, axis, out):
    """Write the next minus the previous periodic neighbor along one axis."""
    f, o = field.swapaxes(0, axis), out.swapaxes(0, axis)
    np.subtract(f[2:], f[:-2], out=o[1:-1])
    np.subtract(f[1], f[-1], out=o[0])
    np.subtract(f[0], f[-2], out=o[-1])


def second_difference(field, axis, out, work):
    """Write (next - field) + (previous - field) along one periodic axis."""
    f, o, w = (v.swapaxes(0, axis) for v in (field, out, work))
    np.subtract(f[1:], f[:-1], out=o[:-1])
    np.subtract(f[0], f[-1], out=o[-1])
    np.subtract(f[:-1], f[1:], out=w[1:])
    np.subtract(f[-1], f[0], out=w[0])
    np.add(out, work, out=out)


def numpy_reference(initial, cfg):
    """Apply tensor differences via independent periodic slices and reused buffers."""
    if cfg.steps * initial.size > MAX_VERIFY_WORK:
        raise ValueError(f"verification requires at most {MAX_VERIFY_WORK} cell steps")
    axes = (2, 1, 0)
    n = cfg.n
    D = np.array(cfg.D).reshape(3, 3)

    u = np.array(initial, dtype=np.float64, order="C")
    delta, term, difference, stage = (np.empty_like(u) for _ in range(4))

    def rhs(u):
        delta.fill(0)
        for i, axis in enumerate(axes):
            second_difference(u, axis, term, difference)
            np.multiply(cfg.dt * D[i, i] * n * n, term, out=term)
            np.add(delta, term, out=delta)
            central_difference(u, axis, difference)
            np.multiply(cfg.dt * cfg.a[i] * n / 2, difference, out=term)
            np.subtract(delta, term, out=delta)
            for j in range(i + 1, 3):
                weight = cfg.dt * (D[i, j] + D[j, i]) * n * n / 4
                if weight:
                    central_difference(difference, axes[j], term)
                    np.multiply(weight, term, out=term)
                    np.add(delta, term, out=delta)
        return delta

    with np.errstate(over="raise", invalid="raise"):
        for _ in range(cfg.steps):
            np.add(u, rhs(u), out=stage)
            stage += rhs(stage)
            stage *= 0.25
            np.multiply(0.75, u, out=term)
            np.add(term, stage, out=stage)
            stage += rhs(stage)
            stage *= 2 / 3
            u /= 3
            u += stage
    return u


def verify(initial, out, cfg):
    expected = numpy_reference(initial, cfg)
    discrepancy = float(np.max(np.abs(out - expected)))
    tolerance = 1e-9 * max(1, float(np.max(np.abs(initial))))
    if not discrepancy <= tolerance:
        raise ValueError(f"verification failed with error {discrepancy:.6g} and tolerance {tolerance:.6g}")
    return {"max_abs_difference": discrepancy, "tolerance": tolerance}


def output_error(exc, path):
    """Explain an output failure while keeping its errno and exception type."""
    if isinstance(exc, FileExistsError):
        hint = "output already exists, choose a new path"
    else:
        hint = f"cannot create output ({exc.strerror}); use a valid name in a writable directory that supports hard links"
    return OSError(exc.errno, hint, str(path))


def check_output(path):
    """Reject an unusable output early; the link in save_new remains the no-clobber gate."""
    if path.suffix != ".npy":
        raise ValueError("use a .npy output path")
    try:
        if not path.parent.is_dir():
            raise FileNotFoundError(errno.ENOENT, "output parent is not an existing directory")
        try:
            os.lstat(path)
        except FileNotFoundError:
            pass
        else:
            raise FileExistsError(errno.EEXIST, os.strerror(errno.EEXIST))
    except OSError as exc:
        raise output_error(exc, path) from exc


def save_new(path, out):
    if path.suffix != ".npy":
        raise ValueError("use a .npy output path")
    try:
        with tempfile.NamedTemporaryFile(dir=path.parent) as temporary:
            np.save(temporary, out, allow_pickle=False)
            temporary.flush()
            os.link(temporary.name, path)
    except OSError as exc:
        raise output_error(exc, path) from exc


def main():
    global np
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--input", type=Path, help="cubic [z,y,x] binary64 .npy field")
    inputs.add_argument("--demo", type=int, metavar="N", help="use a mixed periodic field")
    parser.add_argument("--policy", choices=POLICIES, default="auto")
    parser.add_argument("--fused", action="store_true", help="fuse the updates of the direct backend")
    parser.add_argument("--steps", type=int, default=64)
    parser.add_argument("--dt", type=float, help="step size, defaults to half the spectral stability bound")
    parser.add_argument("--a", type=float, nargs=3, default=DEFAULT_A, metavar=("AX", "AY", "AZ"))
    parser.add_argument("--tensor", "--D", type=float, nargs=9, default=DEFAULT_D, metavar="D",
                        help="nine tensor entries in row-major x,y,z order")
    parser.add_argument("--verify", action="store_true", help="check against the NumPy direct solver before writing")
    parser.add_argument("--out", type=Path, required=True, help="new .npy output path")
    args = parser.parse_args()
    try:
        check_output(args.out)
        if args.input is not None and args.input.suffix != ".npy":
            raise ValueError("use a .npy input path")
        if args.demo is not None and not 4 <= args.demo <= 256:
            raise ValueError("use 4 to 256 cells per side")
        if not 1 <= args.steps <= MAX_STEPS:
            raise ValueError(f"use 1 to {MAX_STEPS} steps")
        import numpy as np
        if args.input is not None:
            initial = np.load(args.input, mmap_mode="r", allow_pickle=False)
        else:
            initial = demo(args.demo)
        cfg = make_config(initial, args.steps, args.dt, args.a, args.tensor)
        if args.verify and cfg.steps * initial.size > MAX_VERIFY_WORK:
            raise ValueError(f"verification requires at most {MAX_VERIFY_WORK} cell steps")
        with tempfile.TemporaryDirectory() as scratch:
            result, report = solve(build(scratch, fused=args.fused), initial, cfg, args.policy)
        if args.fused:
            report["fused_direct_build"] = True
        if args.verify:
            report["verification"] = verify(initial, result, cfg)
        message = json.dumps(report, indent=2, allow_nan=False)
        save_new(args.out, result)
        print(message)
    except (ValueError, TypeError, OSError, FloatingPointError, subprocess.CalledProcessError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
