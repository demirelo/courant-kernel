"""Compile and validate the one shared Maxwell driver on the measurement host."""

import ctypes as ct
import hashlib
import platform
import runpy
import shlex
import subprocess
import sys

import numpy as np
from mx_protocol import (
    BLOB,
    HERE,
    PIN,
    REV,
    ROOT,
    SOURCES,
    SYMBOLS,
    command,
    digest,
    plan,
    read,
    require,
    sha,
    shift,
)


class Result(ct.Structure):
    _fields_ = [
        ("n", ct.c_size_t),
        ("steps", ct.c_size_t),
        ("dt", ct.c_double),
        ("cfl", ct.c_double),
        ("scale", ct.c_double),
        ("address", ct.c_size_t),
        ("ns", ct.c_uint64),
    ]

    def values(self):
        return {k: getattr(self, k) for k in ("n", "steps", "dt", "cfl", "scale")}


def host():
    return {
        "cpu": subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip(),
        "platform": platform.platform(),
        "threads": 1,
        "clock": "CLOCK_MONOTONIC_RAW",
        "numpy": np.__version__,
        "python": platform.python_version(),
    }


def build(folder, pins):
    require(
        platform.system() == "Darwin" and platform.machine() == "arm64" and sys.byteorder == "little",
        "unreviewed host",
    )
    folder = folder.resolve()
    header = "maxwell_2d.c"
    buf = (pins / header).read_bytes()
    blob = hashlib.sha1(b"blob " + str(len(buf)).encode() + b"\0" + buf).hexdigest()
    inventory = read(HERE.parent / "upstream.json")["MaxwellEquations"]
    require(
        digest(buf) == PIN
        and blob == BLOB == inventory["variants"]["maxwell_2d"]["C"]
        and inventory["revision"] == REV,
        "public file mismatch",
    )
    include = folder / "public"
    include.mkdir()
    (include / header).write_bytes(buf)
    args = command(folder)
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
        len(jobs) == 4 and all("-ffp-contract=off" in row and not unsafe.intersection(row) for row in jobs),
        "unexpected compiler actions",
    )
    subprocess.run(args, cwd=ROOT, check=True)
    require(sha(include / header) == PIN, "public pin drift")
    return {
        "command": command("$BUILD"),
        "compiler": subprocess.check_output(["clang", "--version"], text=True).strip(),
        "library_sha256": sha(folder / "field.dylib"),
        "revision": REV,
        "git_blob": BLOB,
        "source_sha256": PIN,
    }


def load(path):
    lib = ct.CDLL(str(path.resolve()))
    for fn in (lib.mx_time, lib.mx_fresh):
        fn.argtypes = [
            ct.c_void_p,
            ct.c_size_t,
            ct.c_double,
            ct.c_double,
            ct.c_void_p,
            ct.c_void_p,
            ct.POINTER(Result),
        ]
        fn.restype = ct.c_int
    return lib


def pointer(fn):
    return ct.cast(fn, ct.c_void_p).value


def empty(n):
    return np.full((n, n, 6), np.nan, dtype="<f8")


def solve(lib, update, inputs):
    n = len(inputs)
    initial = inputs.tobytes()
    output = empty(n)
    r = Result()
    code = lib.mx_fresh(update, n, 0.137, 0.4, inputs.ctypes.data, output.ctypes.data, ct.byref(r))
    require(
        code == 0 and r.values() == plan(n) and initial == inputs.tobytes() and np.isfinite(output).all(),
        "incorrect solve",
    )
    return output, r.address


def counted(lib, key, initial):
    callback = ct.CFUNCTYPE(None, ct.c_void_p, ct.c_void_p, ct.c_void_p)
    target = callback((SYMBOLS[key], lib))
    calls = []

    @callback
    def wrapper(p, q, out):
        calls.append(p)
        target(p, q, out)

    field, address = solve(lib, wrapper, initial)
    require(
        len(calls) == 2 * plan(len(initial))["steps"] and len(set(calls)) == 1 and address == pointer(wrapper),
        "inactive operator",
    )
    return field, len(calls)


def accuracy(model, n, initial, out, exact, waves):
    metrics = model["metrics"](initial, out, exact)
    mean = metrics["max_component_mean_drift"]
    require(mean < 3e-14, "component drift")
    if n == 100:
        reverse = model["field"](n, -0.137, waves)
        ratio = metrics["component_l1"][2] / np.mean(abs(out[:, :, 2] - reverse[:, :, 2]))
        require(
            ratio < 0.2
            and np.max(abs(out[:, :, (0, 1, 5)])) == 0
            and metrics["relative_energy_loss"] >= -2e-13,
            "diagonal accuracy",
        )
        metrics.update(phase_ratio=float(ratio))
    else:
        excite = float(np.min(np.max(abs(out), axis=(0, 1))))
        require(max(metrics["component_l1"]) < 0.04 and excite > 0.1, "mixed accuracy")
        metrics.update(minimum_peak=excite)
    return metrics


def preflight(lib, folder):
    model = runpy.run_path(str(HERE.parent / "maxwell/run.py"))
    gaps = {}
    tests = []
    for n in (100, 64):
        modes = [("tm", 2, 2, 1.0, 0.0)]
        if n == 64:
            modes.append(("te", -1, 3, 0.7, 0.37))
        initial = model["field"](n, 0.0, modes)
        exact = model["field"](n, 0.137, modes)
        (folder / f"initial-{n}.f64").write_bytes(initial.tobytes())
        endpoints = {}
        for key, symbol in SYMBOLS.items():
            target = getattr(lib, symbol)
            field, count = counted(lib, key, initial)
            endpoint = endpoints[key] = field.tobytes()
            (folder / f"{key}-{n}.f64").write_bytes(endpoint)
            info = accuracy(model, n, initial, field, exact, modes)
            shifts = []
            for j in [*range(24), 25]:
                inp = np.roll(initial, j, axis=1)
                result, address = solve(lib, target, inp)
                require(address == pointer(target), "substituted operator")
                require(
                    inp.tobytes() == shift(initial.tobytes(), n, j)
                    and result.tobytes() == shift(endpoint, n, j),
                    "translation drift",
                )
                shifts.append(
                    {
                        "shift": j,
                        "input_sha256": digest(inp.tobytes()),
                        "output_sha256": digest(result.tobytes()),
                    }
                )
            tests.append({"n": n, "method": key, "calls": count, "accuracy": info, "shifts": shifts})
        require(endpoints["generated"] == endpoints["native"], "native bits")
        gap = float(
            np.max(
                abs(
                    np.frombuffer(endpoints["generated"], dtype="<f8")
                    - np.frombuffer(endpoints["projected"], dtype="<f8")
                )
            )
        )
        require(gap < 3e-13, "component mismatch")
        gaps[str(n)] = gap
    return gaps, tests


def negative(folder):
    import mx_audit as audit

    before = (HERE / "timing.c").read_text()
    anchor = "    ck_mx2_plan *p = NULL;"
    require(before.count(anchor) == 1, "negative control anchor")
    src = folder / "negative.c"
    src.write_text(
        before.replace(
            anchor,
            "    extern void mx2_native_euler(ck_mx2_plan *, const ck_mx2_state *, ck_mx2_state *);\n    update = mx2_native_euler;\n"
            + anchor,
        )
    )
    binary = folder / "negative.dylib"
    args = command(folder.resolve())
    args[args.index(SOURCES[-1])] = str(src.resolve())
    args[-1] = str(binary.resolve())
    subprocess.run(args, cwd=ROOT, check=True)
    lib = load(binary)
    try:
        counted(lib, "generated", np.zeros((64, 64, 6), dtype="<f8"))
    except ValueError as e:
        require(str(e) == "inactive operator", "unexpected control failure")
    else:
        raise ValueError("substitution escaped callback")
    code, locs = audit.loaded(binary, lib)
    try:
        audit.inspect(code, locs)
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
