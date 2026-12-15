"""Freeze an untimed audit and measure paired viscous Burgers solves in two fresh processes."""

import argparse
import ctypes as ct
import gc
import json
import os
import platform
import subprocess
import sys
from pathlib import Path

import count
import fixtures
import machine
import native
import numpy as np
import verify
from analysis import check_freeze, check_result, validate
from protocol import (
    BACKGROUNDS,
    HERE,
    PLANAR,
    ROOT,
    SEEDS,
    case_id,
    require,
    schedule,
    sha,
)


def dump(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")


def sources():
    files = [
        HERE / s
        for s in (
            "protocol.py",
            "analysis.py",
            "audit.py",
            "verify.py",
            "reference.py",
            "fixtures.py",
            "machine.py",
            "count.py",
            "clock.c",
            "timing.py",
            "synthesis.json",
        )
    ]
    files.extend(
        [
            PLANAR,
            ROOT / "tools/generate_viscous_line.py",
            ROOT / "tools/generate_burgers_cube.py",
            ROOT / "tools/synthesize_viscous_line.py",
            ROOT / "specs/R33-STATEMENTS-v1.txt",
            ROOT / "tools/synthesize_burgers_plane.py",
            ROOT / "docs/BURGERS-CUBE-PRD.md",
            ROOT / "docs/BURGERS-PLANE-PRD.md",
            ROOT / "docs/VISCOUS-LINE-PRD.md",
            ROOT / "tools/synthesize_viscous_grids.py",
            ROOT / "tools/generate_viscous_grids.py",
            ROOT / "CourantKernel/ViscousLine.lean",
            ROOT / "CourantKernel/ColeHopf.lean",
            ROOT / "CourantKernel/ViscousGrids.lean",
            ROOT / "docs/VISCOUS-GRIDS-PRD.md",
            ROOT / "docs/COLE-HOPF-PRD.md",
        ]
    )
    return {**native.sources(), **{str(p.relative_to(ROOT)): sha(p) for p in files}}


def host():
    return {
        "cpu": subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip(),
        "platform": platform.platform(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "flint": __import__("flint").__version__,
        "clock": "CLOCK_MONOTONIC_RAW",
        "threads": 1,
    }


def prepare(folder, source_dir):
    folder.mkdir(parents=True, exist_ok=False)
    before = sources()
    path, metadata = native.build(folder, source_dir)
    diagnostic = folder / "normal"
    diagnostic.mkdir()
    normal, other = native.build(diagnostic, source_dir, normal_only=True)
    normal_listing = machine.listing(normal)
    (folder / "normal.s").write_text(normal_listing)
    listing, assembly = machine.inspect_text(machine.listing(path), normal_listing)
    (folder / "stages.s").write_text(listing)
    lib = native.open_library(path)
    scratch = machine.scratch_checks(lib)
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(HERE / "count.py"),
            "--pin-dir",
            str(source_dir),
            "--out",
            str(folder / "counts.json"),
        ],
        check=True,
    )
    counts = json.loads((folder / "counts.json").read_bytes())
    for row in counts["rows"]:
        values = count.initial_state(row["d"], row["n"], row["background"])
        cfg = native.config(row["d"], row["n"], row["background"])
        status, out, stats = verify.plain_solve(lib, row["provider"], cfg, values)
        require(
            status == 0
            and stats.steps == cfg.steps
            and native.field_sha256(out) == row["output_sha256"]
            and native.field_sha256(values) == row["initial_sha256"],
            "instrumentation changed the solution",
        )
    print("Checked assembly, work counts and scratch fields", flush=True)
    accuracy = verify.run_suite(lib)
    dump(folder / "validation.json", accuracy)
    require(accuracy["passed"] is True, "accuracy gate failed")
    print("Checked all accuracy cases", flush=True)
    inputs = {}
    for proof in verify.preflight_timing(lib):
        identity = case_id({**proof, "path": proof["provider"]})
        require(identity not in inputs, "duplicate case")
        inputs[identity] = proof
    manifest = {
        "build": metadata,
        "normal_build": other,
        "normal_sha256": sha(folder / "normal.s"),
        "binary_sha256": sha(path),
        "host": host(),
        "library": path.name,
        "sources": before,
        "assembly": assembly,
        "scratch": scratch,
        "inputs": inputs,
        "correctness_passed": True,
        "validation_sha256": sha(folder / "validation.json"),
        "assembly_sha256": sha(folder / "stages.s"),
        "counts_sha256": sha(folder / "counts.json"),
    }
    require(before == sources(), "source changed during preflight")
    check_freeze(folder, manifest)
    dump(folder / "freeze.json", manifest)


def solve(lib, method, initial, field, out, row, key):
    cfg = native.config(row["d"], row["n"], BACKGROUNDS[row["name"]])
    stats = native.Stats()
    duration = ct.c_uint64()
    symbol = machine.ENTRY_POINTS[method]
    require(native.PROVIDERS[method] == symbol, "unreviewed entry point")
    function = getattr(lib, symbol)
    args = (
        ct.cast(function, ct.c_void_p),
        ct.byref(cfg),
        native.pointer(field),
        native.pointer(out),
        ct.byref(stats),
        ct.byref(duration),
    )
    # Both members of a pair use the same pages. Time only the plain solver call in C.
    np.copyto(field, initial)
    out.fill(np.nan)
    status = lib.ck_viscous_grids_measure(*args)
    result = row[key] = {
        "symbol": symbol,
        "ns": duration.value,
        "status": status,
        "config": {name: getattr(cfg, name) for name, _ in cfg._fields_},
        "steps": stats.steps,
        "time": stats.time,
        "rhs_evaluations": stats.rhs_evaluations,
        "boundary_mass": stats.boundary_mass,
        "first_stage_flux": stats.first_stage_flux,
        "second_stage_flux": stats.second_stage_flux,
        "input_sha256": native.field_sha256(field),
        "output_sha256": native.field_sha256(out),
    }
    check_result(result, method, row["preflight"])
    require(np.isfinite(out).all(), "nonfinite timed output")


def measure(folder, run):
    freeze = folder / "freeze.json"
    manifest = json.loads(freeze.read_bytes())
    inputs = manifest["inputs"]
    path = folder / manifest["library"]
    require(
        sha(path) == manifest["binary_sha256"]
        and sources() == manifest["sources"]
        and host() == manifest["host"],
        "changed library, sources or host",
    )
    listing, asm = machine.inspect_text(machine.listing(path), (folder / "normal.s").read_text())
    require(listing == (folder / "stages.s").read_text() and asm == manifest["assembly"], "assembly differs")
    check_freeze(folder, manifest)
    if run == 2:
        validate(json.loads((folder / "run-1.json").read_bytes()), 1, manifest, sha(freeze))
    lib = native.open_library(path)
    clock = lib.ck_viscous_grids_measure
    clock.argtypes = [
        ct.c_void_p,
        ct.POINTER(native.Config),
        ct.POINTER(ct.c_double),
        ct.POINTER(ct.c_double),
        ct.POINTER(native.Stats),
        ct.POINTER(ct.c_uint64),
    ]
    clock.restype = ct.c_int
    report = {
        "run": run,
        "seed": SEEDS[run - 1],
        "complete": False,
        "host": host(),
        "freeze_sha256": sha(freeze),
        "binary_sha256": sha(path),
        "load_before": os.getloadavg(),
        "warm": [],
        "pairs": [],
    }
    with (folder / f"run-{run}.json").open("x") as dest:
        gc.disable()
        try:
            for section, items in zip(("warm", "pairs"), schedule(run), strict=True):
                for spec in items:
                    proof = inputs[case_id(spec)]
                    initial = fixtures.timing_initial(spec["name"], spec["d"], spec["n"], spec["variant"])
                    require(native.field_sha256(initial) == proof["initial_sha256"], "wrong periodic shift")
                    row = {**spec, "preflight": proof}
                    report[section].append(row)
                    field, out = np.empty_like(initial), np.empty_like(initial)
                    addresses = field.ctypes.data, out.ctypes.data
                    methods = [("ck", "generated"), ("public", spec["path"])]
                    if spec["first"] == "public":
                        methods.reverse()
                    for key, method in methods:
                        require(addresses == (field.ctypes.data, out.ctypes.data), "changed field addresses")
                        solve(lib, method, initial, field, out, row, key)
            report["load_after"] = os.getloadavg()
            require(
                sha(path) == report["binary_sha256"]
                and sha(freeze) == report["freeze_sha256"]
                and sources() == manifest["sources"],
                "campaign changed during run",
            )
            report["complete"] = True
            validate(report, run, manifest, sha(freeze))
        except BaseException as exc:
            report.update(complete=False, failure=str(exc))
            raise
        finally:
            gc.enable()
            json.dump(report, dest, indent=2, allow_nan=False)
            dest.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("prepare", "1", "2"))
    parser.add_argument("directory", type=Path)
    parser.add_argument("--source-dir", type=Path)
    args = parser.parse_args()
    for env in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
        require(os.getenv(env) == "1", "set " + env + "=1")
    if args.phase == "prepare":
        if args.source_dir is None:
            parser.error("prepare requires --source-dir")
        prepare(args.directory, args.source_dir)
    else:
        measure(args.directory, int(args.phase))
