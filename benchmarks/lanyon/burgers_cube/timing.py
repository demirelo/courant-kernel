"""Freeze one macOS arm64 image, verify all fixtures, and measure paired solves."""

import argparse
import ctypes as ct
import gc
import hashlib
import json
import os
import platform
import re
import subprocess
import sys
from pathlib import Path
from time import perf_counter_ns

import fixtures
import native
import numpy as np
import verify
from analysis import (
    HERE,
    PLANAR,
    ROOT,
    SEEDS,
    case_id,
    check_evidence,
    check_validation,
    require,
    schedule,
    sha,
    validate,
)


def dump(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")


def sources():
    names = [
        HERE / n for n in ("analysis.py", "timing.py", "adapter.h", "fixtures.py", "reference.py", "verify.py")
    ]
    names.extend(
        [
            PLANAR,
            ROOT / "docs/BURGERS-PLANE-PRD.md",
            ROOT / "solver/burgers_cube_spatial.inc",
            ROOT / "CourantKernel/BurgersCube.lean",
        ]
    )
    return {**native.sources(), **{str(f.relative_to(ROOT)): sha(f) for f in names}}


def disassemble(library):
    require(platform.machine() == "arm64" and platform.system() == "Darwin", "Expected Apple Silicon")
    raw = subprocess.check_output(["otool", "-tvV", str(library)], text=True)
    stages = {}
    for method in ("generated", "public_guarded", "public_raw"):
        sym = "_ck_burgers_cube_" + method + "_stage"
        match = re.search(r"^" + sym + r":\n((?:[0-9a-f]{16}\s+[^\n]+\n)+)", raw, re.MULTILINE)
        require(match is not None, f"Cannot read {sym}")
        body = match.group(1)
        lines = body.splitlines()
        ops = [line.split()[1] for line in lines]
        calls = [line for line, op in zip(lines, ops) if op in ("bl", "blr", "br", "blraa", "blrab")]
        require(len(lines) > 50 and "ret" in ops and not calls, f"Inspect {sym} disassembly: {calls[:3]}")
        stages[method] = {
            "instructions": len(lines),
            "calls": calls,
            "divisions": ops.count("fdiv"),
            "sha256": hashlib.sha256(body.encode()).hexdigest(),
        }
    return stages


def host():
    return {
        "cpu": subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip(),
        "platform": platform.platform(),
        "python": platform.python_version(),
        "numpy": np.__version__,
    }


def prepare(folder, source):
    folder.mkdir(parents=True, exist_ok=False)
    before = sources()
    path, metadata = native.build(folder, source)
    asm = disassemble(path)
    lib = native.open_library(path)
    correctness = verify.run_suite(lib)
    check_validation(correctness)
    dump(folder / "validation.json", correctness)
    checked = {}
    for proof in verify.preflight_timing(lib):
        spec = {"name": proof["name"], "n": proof["n"], "variant": proof["variant"], "path": proof["provider"]}
        digest = native.field_sha256(fixtures.timing_initial(spec["name"], spec["n"], spec["variant"]))
        entry = {"input_sha256": digest, "preflight": proof}
        check_evidence(entry, spec)
        require(case_id(spec) not in checked, "duplicate preflight row")
        checked[case_id(spec)] = entry
    expected = {case_id(s) for section in schedule(1) for s in section}
    require(set(checked) == expected, "missing paired inputs")
    require(before == sources() and sha(path) == metadata["library_sha256"], "source or image changed")
    dump(
        folder / "freeze.json",
        {
            "sources": before,
            "host": host(),
            "disassembly": asm,
            "binary_sha256": sha(path),
            "correctness_passed": True,
            "validation_sha256": sha(folder / "validation.json"),
            "build": metadata,
            "library": path.name,
            "inputs": checked,
        },
    )


def solve(lib, method, initial, field, out, row, key):
    cfg = native.config(initial.shape[0], "0.1")
    stats = native.Stats()
    function = getattr(lib, native.PROVIDERS[method])
    args = (ct.byref(cfg), native.pointer(field), native.pointer(out), ct.byref(stats), native.Observer(), None)
    # Condition the same pages in the same order. No method retains a pointer or plan.
    np.copyto(field, initial)
    out.fill(np.nan)
    start = perf_counter_ns()
    status = function(*args)
    ns = perf_counter_ns() - start
    entry = row[key] = {
        "ns": ns,
        "status": status,
        "steps": stats.steps,
        "rhs_evaluations": stats.rhs_evaluations,
        "time": stats.time,
        "boundary_mass": stats.boundary_mass,
        "input_sha256": native.field_sha256(field),
        "output_sha256": native.field_sha256(out),
    }
    require(
        ns > 0 and status == 0 and stats.steps == cfg.steps and stats.rhs_evaluations == 2 * cfg.steps,
        "invalid duration or work",
    )
    require(stats.boundary_mass == 0 and abs(stats.time - 0.1) < 1e-14, "invalid duration or transfer")
    require(
        np.isfinite(out).all()
        and entry["input_sha256"] == row["input_sha256"]
        and entry["output_sha256"] == row["preflight"][key + "_sha256"],
        "incorrect timed output or input mutation",
    )


def measure(folder, run):
    freeze = folder / "freeze.json"
    manifest = json.loads(freeze.read_text())
    checked = manifest.pop("inputs")
    path = folder / manifest["library"]
    require(
        manifest["binary_sha256"] == sha(path) and manifest["disassembly"] == disassemble(path),
        "changed image or disassembly",
    )
    require(manifest["sources"] == sources() and manifest["host"] == host(), "changed sources or host")
    require(manifest["validation_sha256"] == sha(folder / "validation.json"), "changed validation")
    if run == 2:
        first = json.loads((folder / "run-1.json").read_text())
        validate(first, 1)
        require(first["freeze_sha256"] == sha(freeze), "freeze changed after run 1")
    report = dict(
        **manifest,
        complete=False,
        run=run,
        seed=SEEDS[run - 1],
        freeze_sha256=sha(freeze),
        pairs=[],
        warm=[],
        load_before=os.getloadavg(),
    )
    lib = native.open_library(path)
    # An existing file prevents a second attempt, even after an interrupted run.
    with (folder / f"run-{run}.json").open("x") as dest:
        gc.disable()
        print("Started process", run, file=sys.stderr, flush=True)
        try:
            for section, entries in zip(("warm", "pairs"), schedule(run)):
                for item in entries:
                    row = dict(**item, **checked[case_id(item)])
                    report[section].append(row)
                    initial = fixtures.timing_initial(item["name"], item["n"], item["variant"])
                    require(native.field_sha256(initial) == row["input_sha256"], "changed fixture")
                    field, out = np.empty_like(initial), np.empty_like(initial)
                    methods = [("ck", "generated"), ("public", item["path"])]
                    if item["first"] == "public":
                        methods.reverse()
                    for key, method in methods:
                        solve(lib, method, initial, field, out, row, key)
                    if section == "pairs" and len(report["pairs"]) % 24 == 0:
                        print("Completed pairs", len(report["pairs"]), file=sys.stderr, flush=True)
            require(
                sha(path) == manifest["binary_sha256"]
                and sources() == manifest["sources"]
                and sha(freeze) == report["freeze_sha256"],
                "changed campaign",
            )
            report["load_after"] = os.getloadavg()
            report["complete"] = True
            validate(report, run)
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
    parser.add_argument("--source", type=Path)
    args = parser.parse_args()
    if args.phase == "prepare":
        prepare(args.directory, args.source)
    else:
        measure(args.directory, int(args.phase))
