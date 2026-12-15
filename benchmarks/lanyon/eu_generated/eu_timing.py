"""Prepare one frozen image, then execute one fresh process per run on Apple arm64."""

import argparse
import ctypes as ct
import gc
import json
import os
import platform
import shlex
import subprocess
import sys
from pathlib import Path

import eu_audit as a
import numpy as np
import run_full as full
from eu_audit import HERE, ROOT, SYMS, require, sha

base = full.base


def host():
    return {
        "cpu": subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip(),
        "os": platform.platform(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "clock": "CLOCK_MONOTONIC_RAW",
    }


def compile_image(folder, src, pin):
    require(platform.machine() == "arm64" and sys.platform == "darwin", "unsupported timing environment")
    upstream = folder / "upstream.c"
    upstream.write_bytes(full.public_file(pin))
    args = [
        "clang",
        *full.FLAGS,
        "-Wno-unused-function",
        "-Wno-unused-variable",
        "-Wno-unused-parameter",
        "-Wno-strict-prototypes",
        "-I",
        str(folder),
        "-I",
        str(full.OLD),
        "-shared",
        "-Wl,-install_name,@rpath/quadrant.dylib",
        str(src),
        str(full.OLD / "probe.c"),
        str(HERE / "timing.c"),
        "-lm",
        "-o",
        str(folder / "quadrant.dylib"),
    ]
    dry = subprocess.run([*args, "-###"], cwd=ROOT, text=True, capture_output=True, check=True)
    jobs = [shlex.split(line) for line in dry.stderr.splitlines() if '"-cc1"' in line]
    unsafe = {
        "-ffast-math",
        "-ffp-contract=fast",
        "-ffp-contract=on",
        "-fno-signed-zeros",
        "-menable-unsafe-fp-math",
        "-menable-no-infs",
        "-menable-no-nans",
        "-fassociative-math",
        "-ffinite-math-only",
        "-freciprocal-math",
        "-fapprox-func",
    }
    require(
        len(jobs) == 3
        and all(
            "-ffp-contract=off" in job
            and {"-O3", "-std=c11", "-emit-llvm-bc", "-flto=full"} <= set(job)
            and not unsafe.intersection(job)
            for job in jobs
        ),
        "unsafe compiler",
    )
    subprocess.run(args, cwd=ROOT, check=True)
    return {
        "args": [x.replace(str(folder), "$BUILD").replace(str(ROOT), "$ROOT") for x in args],
        "library_sha256": sha(folder / "quadrant.dylib"),
        "spliced_sha256": sha(src),
        "source_sha256": sha(upstream),
        "compiler": subprocess.check_output(["clang", "--version"], text=True).splitlines()[0],
    }


def load(folder):
    path = folder / "quadrant.dylib"
    lib = ct.CDLL(str(path))
    raw = subprocess.check_output(["otool", "-tvV", str(path)], text=True)
    code = "".join(s.rstrip() + "\n" for s in raw.split("(__TEXT,__text) section\n")[-1].splitlines())
    nm = subprocess.check_output(["nm", "-gU", str(path)], text=True)
    entries = {
        name: int(pc, 16)
        for pc, t, name in (line.split() for line in nm.splitlines() if len(line.split()) == 3)
        if t == "T"
    }
    pcs = {k: entries["_" + s] for k, s in SYMS.items()}
    paths = {k: full.typed(getattr(lib, s)) for k, s in SYMS.items()}
    slides = {full.address(fn) - pcs[k] for k, fn in paths.items()}
    require(len(slides) == 1 and len(set(pcs.values())) == 2, "pointer mismatch")
    lib.eu_timed.argtypes = [
        ct.c_void_p,
        ct.POINTER(base.Config),
        base.PTR,
        base.PTR,
        ct.POINTER(base.Report),
        ct.POINTER(ct.c_size_t),
        ct.POINTER(ct.c_uint64),
    ]
    lib.eu_timed.restype = ct.c_int
    return lib, paths, code, pcs, slides.pop()


def warm(paths):
    initial = base.quadrant(100)
    return {key: full.invoke(fn, fn, initial, 0.05, 8)[1] for key, fn in paths.items()}


def diagnostics(q, out, r):
    info = full.validate(q, out, r, 8)
    p = base.pressure(out)
    rho = out[:, :, 0]
    info.update(
        rho_symmetry=float(np.max(abs(rho - rho.T))),
        pressure_symmetry=float(np.max(abs(p - p.T))),
        input_sha256=full.digest(q.tobytes()),
    )
    a.check_report(info)
    return info


def check_pointer(seen, expected, slide):
    require(seen - slide == expected, "incorrect live solver")


def negative(lib, paths, pcs, slide):
    q = base.quadrant(8)
    out = np.full_like(q, np.nan)
    r = base.Report()
    address = ct.c_size_t()
    ns = ct.c_uint64()
    config = base.Config(8, 8, 0.01, 8)
    status = lib.eu_timed(
        paths["public"],
        ct.byref(config),
        base.pointer(q),
        base.pointer(out),
        ct.byref(r),
        ct.byref(address),
        ct.byref(ns),
    )
    require(
        status == 0 and address.value == full.address(paths["public"]) and np.isfinite(out).all(),
        "inactive control",
    )
    try:
        check_pointer(address.value, pcs["generated"], slide)
    except ValueError:
        return True
    raise ValueError("wrong solver escaped the pointer check")


def prepare(folder, source, reference):
    folder.mkdir(parents=True, exist_ok=False)
    require(sha(reference) == a.RAW, "wrong 800 field")
    before = a.sources()
    validated = a.evidence()
    src = full.make_driver(folder)
    build = compile_image(folder, src, source)
    require(build["spliced_sha256"] == validated["build"]["spliced_sha256"], "changed solver")
    lib, paths, code, pcs, slide = load(folder)
    (folder / "driver.s").write_text(code)
    asm = a.inspect(code, pcs)
    probe = full.checks.probe_components(lib)
    require(probe["all_match_threshold"], "pinned component mismatch")
    control = negative(lib, paths, pcs, slide)
    small = warm(paths)
    q = base.quadrant(800)
    ref = np.load(reference, allow_pickle=False)
    results = {}
    fields = {}
    for key, fn in paths.items():
        out = fields[key] = np.full_like(q, np.nan)
        config = base.Config(800, 800, 0.8, 8)
        r = base.Report()
        print("Checking complete field", key, flush=True)
        start = q.tobytes()
        status = fn(ct.byref(config), base.pointer(q), base.pointer(out), ct.byref(r))
        require(status == 0 and q.tobytes() == start, "invalid reference solve")
        results[key] = diagnostics(q, out, r)
        if key == "generated":
            require(
                ref.shape == out.shape and ref.dtype == out.dtype and ref.tobytes() == out.tobytes(),
                "original field bits",
            )
        a.dump(folder / (key + "-check.json"), results[key])
    x, y = fields["generated"], fields["public"]
    gaps = {
        "conserved": float(np.max(abs(x - y))),
        "pressure": float(np.max(abs(base.pressure(x) - base.pressure(y)))),
    }
    require(max(gaps.values()) <= 5e-8, "public endpoint")
    require(
        before == a.sources() and sha(folder / "quadrant.dylib") == build["library_sha256"], "source drift"
    )
    a.dump(
        folder / "freeze.json",
        {
            "sources": before,
            "build": build,
            "reference": sha(reference),
            "negative": control,
            "warm": small,
            "host": host(),
            "assembly": asm,
            "pcs": pcs,
            "public_probe": probe,
            "results": results,
            "gaps": gaps,
        },
    )
    a.freeze(folder)


def pair(lib, paths, pcs, slide, first, expected, rows):
    order = [first, *[k for k in paths if k != first]]
    row = {"order": order}
    rows.append(row)
    template = base.quadrant(800)
    q = np.empty_like(template)
    out = np.empty_like(q)
    r = base.Report()
    config = base.Config(800, 800, 0.8, 8)
    address = ct.c_size_t()
    ns = ct.c_uint64()
    for key in order:
        print(len(rows), key, flush=True)
        address.value = ns.value = 0
        q[:] = template
        out.fill(np.nan)
        ct.memset(ct.byref(r), 255, ct.sizeof(r))
        status = lib.eu_timed(
            paths[key],
            ct.byref(config),
            base.pointer(q),
            base.pointer(out),
            ct.byref(r),
            ct.byref(address),
            ct.byref(ns),
        )
        result = row[key] = {"status": status, "ns": ns.value, "pc": address.value - slide}
        require(status == 0 and ns.value > 0 and q.tobytes() == template.tobytes(), "failed timed call")
        check_pointer(address.value, pcs[key], slide)
        result["diagnostics"] = diagnostics(q, out, r)
        require(result["diagnostics"] == expected[key], "changed timed output")
        print("Verified", round(ns.value / 1e9, 3), flush=True)


def measure(folder, run):
    checksum = sha(folder / "freeze.json")
    f = a.freeze(folder)
    binary = folder / "quadrant.dylib"
    require(f["build"]["library_sha256"] == sha(binary) and f["host"] == host(), "different host or image")
    if run == 2:
        a.check_run(a.read(folder / "run-1.json"), 1, f, checksum)
    lib, paths, code, pcs, slide = load(folder)
    require(f["pcs"] == pcs and f["assembly"] == a.inspect(code, pcs), "loaded assembly changed")
    r = {
        "complete": False,
        "run": run,
        "seed": a.SEEDS[run - 1],
        "host": host(),
        "freeze_sha256": checksum,
        "library_sha256": sha(binary),
        "load_before": os.getloadavg(),
        "pairs": [],
    }
    with (folder / f"run-{run}.json").open("x") as stream:
        gc.disable()
        try:
            r["warm"] = warm(paths)
            require(r["warm"] == f["warm"], "warm-up drift")
            for first in a.schedule(run):
                pair(lib, paths, pcs, slide, first, f["results"], r["pairs"])
            r["load_after"] = os.getloadavg()
            require(
                sha(binary) == r["library_sha256"]
                and a.sources() == f["sources"]
                and sha(folder / "freeze.json") == checksum,
                "image drift",
            )
            r["complete"] = True
            a.check_run(r, run, f, checksum)
        except BaseException as exc:
            r.update(complete=False, error=str(exc))
            raise
        finally:
            gc.enable()
            json.dump(r, stream, indent=2, allow_nan=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action", choices=("prepare", "1", "2"))
    ap.add_argument("folder", type=Path)
    ap.add_argument("--source", type=Path)
    ap.add_argument("--reference", type=Path)
    args = ap.parse_args()
    folder = args.folder.resolve()
    if args.action == "prepare":
        if not (args.source and args.reference):
            ap.error("Specify both source and reference")
        prepare(folder, args.source.resolve(), args.reference.resolve())
    else:
        measure(folder, int(args.action))
