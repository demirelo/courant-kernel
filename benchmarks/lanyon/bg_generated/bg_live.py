"""Compile and validate the one shared Burgers driver on the measurement host."""

import ctypes as ct
import hashlib
import os
import platform
import runpy
import shlex
import subprocess
import sys

import numpy as np
from bg_protocol import (
    BLOB,
    CASES,
    FACE,
    HERE,
    PIN,
    REV,
    ROOT,
    command,
    digest,
    plan,
    read,
    require,
    sha,
)


class Result(ct.Structure):
    _fields_ = [
        ("steps", ct.c_size_t),
        ("dx", ct.c_double),
        ("dt", ct.c_double),
        ("scale", ct.c_double),
        ("mass", ct.c_double),
        ("address", ct.c_size_t),
    ]

    def values(self):
        return {k: getattr(self, k) for k in ("steps", "dt", "dx", "scale")}


def host():
    threading = {
        name: os.getenv(name)
        for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
    }
    require(set(threading.values()) == {"1"}, "set thread variables to one")
    return {
        "thread_limits": threading,
        "cpu": subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip(),
        "platform": platform.platform(),
        "threads": 1,
        "clock": "CLOCK_MONOTONIC_RAW",
        "numpy": np.__version__,
        "python": platform.python_version(),
    }


def build(folder, pins, study=FACE):
    require(
        platform.system() == "Darwin" and platform.machine() == "arm64" and sys.byteorder == "little",
        "unreviewed host",
    )
    folder = folder.resolve()
    header = "inviscid_burgers_1d.c"
    buf = (pins / header).read_bytes()
    blob = hashlib.sha1(b"blob " + str(len(buf)).encode() + b"\0" + buf).hexdigest()
    inventory = read(HERE.parent / "upstream.json")["BurgersEquation"]
    require(
        digest(buf) == PIN
        and blob == BLOB == inventory["variants"]["inviscid_burgers_1d"]["C"]
        and inventory["revision"] == REV,
        "public file mismatch",
    )
    include = folder / "public"
    include.mkdir()
    (include / header).write_bytes(buf)
    args = command(folder, study)
    dry = subprocess.run([*args, "-###"], cwd=ROOT, text=True, capture_output=True, check=True)
    jobs = [shlex.split(line) for line in dry.stderr.splitlines() if '"-cc1"' in line]
    unsafe = {
        "-ffast-math",
        "-fno-signed-zeros",
        "-ffp-contract=fast",
        "-ffp-contract=on",
        "-menable-unsafe-fp-math",
        "-menable-no-infs",
        "-menable-no-nans",
        "-fapprox-func",
        "-freciprocal-math",
        "-funsafe-math-optimizations",
        "-fassociative-math",
        "-ffinite-math-only",
    }
    require(
        len(jobs) == len(study.sources)
        and all("-ffp-contract=off" in row and not unsafe.intersection(row) for row in jobs),
        "unexpected compiler actions",
    )
    subprocess.run(args, cwd=ROOT, check=True)
    require(sha(include / header) == PIN, "public pin drift")
    return {
        "command": command("$BUILD", study),
        "compiler": subprocess.check_output(["clang", "--version"], text=True).strip(),
        "library_sha256": sha(folder / "field.dylib"),
        "revision": REV,
        "git_blob": BLOB,
        "source_sha256": PIN,
    }


model = runpy.run_path(str(HERE.parent / "burgers/run.py"))
cases = {case.name: case for case in model["CASES"]}


def config(name, n=128):
    c = model["config"](cases[name], n)
    require(c.final_time == CASES[name] and bool(c.periodic) == name.startswith("sine"), "wrong fixture")
    return c


def load(path):
    lib = ct.CDLL(str(path.resolve()))
    ptr = ct.c_void_p
    lib.bg_fresh.argtypes = [ptr, ptr, ptr, ptr, ct.POINTER(Result)]
    lib.bg_time.argtypes = lib.bg_fresh.argtypes + [ct.POINTER(ct.c_uint64)]
    lib.burgers_create.argtypes = [ptr, ptr, ptr]
    lib.ck_burgers_plan_destroy.argtypes = [ptr]
    lib.ck_burgers_plan_destroy.restype = None
    lib.ck_burgers_step.argtypes = [ptr, ptr, ptr]
    lib.ck_burgers_boundary_mass.argtypes = [ptr]
    lib.ck_burgers_boundary_mass.restype = ct.c_double
    return lib


def pointer(fn):
    return ct.cast(fn, ct.c_void_p).value


def solve(lib, update, name, inputs):
    n = len(inputs)
    cfg = config(name, n)
    initial = inputs.tobytes()
    row = np.full(n + 1, np.nan, dtype="<f8")
    r = Result()
    status = lib.bg_fresh(update, ct.byref(cfg), inputs.ctypes.data, row.ctypes.data, ct.byref(r))
    row[n] = r.mass
    require(
        status == 0 and r.values() == plan(name, n) and inputs.tobytes() == initial and np.isfinite(row).all(),
        "incorrect solve",
    )
    return row, r.address


def counted(lib, key, name, initial, study=FACE):
    callback = ct.CFUNCTYPE(ct.c_double, ct.c_void_p, ct.c_void_p, ct.c_void_p)
    target = callback((study.symbols[key], lib))
    calls = []

    @callback
    def wrapper(p, q, out):
        calls.append(p)
        return target(p, q, out)

    row, address = solve(lib, wrapper, name, initial)
    require(
        len(calls) == 2 * plan(name, len(initial))["steps"]
        and len(set(calls)) == 1
        and address == pointer(wrapper),
        "inactive operator",
    )
    return row, len(calls)


def trajectory(lib, target, name, initial, endpoint):
    n = len(initial)
    cfg = config(name, n)
    p = ct.c_void_p()
    steps = plan(name, n)["steps"]
    frames = np.full((1 + steps, n), np.nan)
    frames[0] = initial
    flux = np.full(steps, np.nan)
    require(lib.burgers_create(ct.byref(cfg), ct.byref(p), target) == 0, "create")
    try:
        for i in range(steps):
            require(lib.ck_burgers_step(p, frames[i].ctypes.data, frames[i + 1].ctypes.data) == 0, "step")
            flux[i] = lib.ck_burgers_boundary_mass(p)
    finally:
        lib.ck_burgers_plan_destroy(p)
    total = np.cumsum(flux)
    require(
        np.isfinite(frames).all()
        and np.isfinite(total).all()
        and frames[-1].tobytes() == endpoint[:n].tobytes()
        and total[-1].tobytes() == endpoint[n].tobytes()
        and frames[0].tobytes() == initial.tobytes(),
        "step and full field or mass differ",
    )
    tv = np.abs(np.diff(frames, axis=1)).sum(axis=1)
    if cfg.periodic:
        tv += np.abs(frames[:, 0] - frames[:, -1])
        require(np.all(flux == 0), "periodic influx")
    metrics = {
        "tv_rise": max(0.0, float(np.diff(tv).max())),
        "box": max(
            0.0,
            float(frames.max() - initial.max()),
            float(initial.min() - frames.min()),
            float(np.diff(frames.max(axis=1)).max()),
            float(-np.diff(frames.min(axis=1)).min()),
        ),
        "mass": float(np.max(np.abs(frames[1:].mean(axis=1) - initial.mean() - total))),
        "energy_rise": max(0.0, float(np.diff(0.5 * np.mean(frames**2, axis=1)).max())),
    }
    require(max(metrics[k] for k in ("tv_rise", "box", "mass")) <= 1e-11, "trajectory drift")
    return metrics


def preflight(lib, folder, study=FACE):
    tests = []
    gaps = {}
    for name, case in cases.items():
        for n in (64, 128, 256, 512):
            initial, ref, shock = model["phases"](case, n)
            length = 256 if n == 128 else 1
            inputs = initial[None, :] * (1 - np.arange(length)[:, None] / 65536)
            if n == 128:
                (folder / f"initial-{name}.f64").write_bytes(inputs.tobytes())
            paths = []
            for key, symbol in study.symbols.items():
                target = getattr(lib, symbol)
                canonical, calls = counted(lib, key, name, initial, study)
                rows = []
                checks = []
                for inp in inputs:
                    endpoint, address = solve(lib, target, name, inp)
                    require(address == pointer(target), "substituted operator")
                    checks.append(trajectory(lib, target, name, inp, endpoint))
                    rows.append(endpoint)
                require(canonical.tobytes() == rows[0].tobytes(), "different callback")
                table = np.asarray(rows)
                paths.append(table)
                if n == 128:
                    (folder / f"{key}-{name}.f64").write_bytes(table.tobytes())
                errors = abs(canonical[:n] - ref)
                location = None if shock is None else int(np.argmax(-np.diff(canonical[:n]))) + 1
                delta = None if shock is None else abs(shock * n - location)
                tests.append(
                    {
                        "case": name,
                        "n": n,
                        "method": key,
                        "calls": calls,
                        "fields": length,
                        "steps": plan(name, n)["steps"],
                        "endpoint_sha256": digest(canonical.tobytes()),
                        "worst": {k: max(c[k] for c in checks) for k in checks[0]},
                        "l1": float(errors.mean()),
                        "linf": float(errors.max()),
                        "shock_cells": delta,
                    }
                )
            if study.extra:
                require(paths[0].tobytes() == paths[1].tobytes(), "native wave gap")
            gap = float(np.ptp(np.stack(paths), axis=0).max())
            require(gap <= 1e-10, "cross-path endpoint")
            for d in tests[-len(study.symbols) :]:
                d["gap"] = gap
            if n == 128:
                gaps[name] = gap
    return gaps, tests


def negative(folder, study=FACE):
    import bg_audit as audit

    before = (HERE / "timing.c").read_text()
    anchor = "    ck_burgers_plan *p = NULL;"
    require(before.count(anchor) == 1, "negative control anchor")
    src = folder / "negative.c"
    src.write_text(
        before.replace(
            anchor,
            "    extern double burgers_native_euler(ck_burgers_plan *, const double *, double *);\n    update = burgers_native_euler;\n"
            + anchor,
        )
    )
    binary = folder / "negative.dylib"
    args = command(folder.resolve(), study)
    args[args.index(study.sources[-1])] = str(src.resolve())
    args[-1] = str(binary.resolve())
    subprocess.run(args, cwd=ROOT, check=True)
    lib = load(binary)
    try:
        counted(lib, "generated", "sine_pre_shock", np.zeros(128, dtype="<f8"), study)
    except ValueError as e:
        require(str(e) == "inactive operator", "unexpected control failure")
    else:
        raise ValueError("substitution escaped callback")
    code, locs = audit.loaded(binary, lib, study)
    try:
        audit.inspect(code, locs, study)
    except ValueError as e:
        require(str(e) == "operator dispatch", "wrong structural failure: " + str(e))
    else:
        raise ValueError("substitution escaped static audit")
    return {
        "calls_rejected": True,
        "assembly_rejected": True,
        "source_sha256": sha(src),
        "assembly_sha256": digest(code.encode()),
    }
