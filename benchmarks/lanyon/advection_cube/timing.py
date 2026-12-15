"""Freeze one macOS arm64 image, verify all fixtures, and measure paired solves."""

import argparse
import ctypes as ct
import gc
import json
import os
import platform
import subprocess
import sys
from pathlib import Path
from time import perf_counter_ns

import fixtures
import machine
import native
import numpy as np
import verify
from analysis import (
    HERE,
    PLANAR,
    ROOT,
    SEEDS,
    SPEEDS,
    WITHHELD,
    case_id,
    check_evidence,
    check_freeze,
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
        HERE / n
        for n in (
            "traversal.py",
            "audit.py",
            "synthesis.json",
            "machine.py",
            "analysis.py",
            "timing.py",
            "count.py",
            "adapter.h",
            "fixtures.py",
            "reference.py",
            "verify.py",
        )
    ]
    names.extend(
        [
            PLANAR,
            ROOT / "tools/synthesize_advection_cube.py",
            ROOT / "docs/BURGERS-PLANE-PRD.md",
            ROOT / "docs/BURGERS-CUBE-PRD.md",
            ROOT / "solver/advection_cube_spatial.inc",
            ROOT / "CourantKernel/AdvectionCube.lean",
        ]
    )
    return {**native.sources(), **{str(f.relative_to(ROOT)): sha(f) for f in names}}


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
    listing, asm = machine.disassemble(path)
    (folder / "sweeps.s").write_text(listing)
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(HERE / "count.py"),
            "--pin",
            str(folder / "linear_advection_3d.c"),
            "--out",
            str(folder / "counts.json"),
        ],
        check=True,
    )
    print("Checked traversal counts and sweep targets", flush=True)
    lib = native.open_library(path)
    require(not hasattr(lib, "ck_advection_cube_count_reset"), "unexpected counters in measured image")
    scratch = machine.scratch_checks(lib)
    # Confirm the counter build produces the same bits as the measured image.
    for row in json.loads((folder / "counts.json").read_bytes())["rows"]:
        n = row["n"]
        field = (np.arange(n**3, dtype=np.int64).reshape(n, n, n) % 23 - 11) / 16.0
        cfg = native.config(n, row["velocity"])
        status, out, stats = verify.plain_solve(lib, row["provider"], cfg, field)
        require(
            status == 0
            and stats.steps == n
            and native.field_sha256(out) == row["output_sha256"]
            and native.field_sha256(field) == row["initial_sha256"],
            "counter build output differs",
        )
    correctness = verify.run_suite(lib)
    print("Checked independent accuracy trajectories", flush=True)
    check_validation(correctness)
    dump(folder / "validation.json", correctness)
    checked = {}
    for proof in verify.preflight_timing(lib):
        spec = {
            "velocity": proof["velocity"],
            "name": proof["name"],
            "n": proof["n"],
            "variant": proof["variant"],
            "path": proof["provider"],
        }
        digest = native.field_sha256(fixtures.timing_initial(spec["name"], spec["n"], spec["variant"]))
        entry = {"input_sha256": digest, "preflight": proof}
        check_evidence(entry, spec)
        require(case_id(spec) not in checked, "duplicate preflight row")
        checked[case_id(spec)] = entry

    require(before == sources() and sha(path) == metadata["library_sha256"], "source or image changed")
    manifest = {
        "withheld": WITHHELD,
        "sources": before,
        "host": host(),
        "disassembly": asm,
        "scratch_checks": scratch,
        "assembly_sha256": sha(folder / "sweeps.s"),
        "counts_sha256": sha(folder / "counts.json"),
        "binary_sha256": sha(path),
        "correctness_passed": True,
        "validation_sha256": sha(folder / "validation.json"),
        "build": metadata,
        "library": path.name,
    }
    check_freeze(folder, manifest, checked)
    dump(folder / "freeze.json", {**manifest, "inputs": checked})


def solve(lib, method, initial, field, out, row, key):
    cfg = native.config(initial.shape[0], SPEEDS[row["velocity"]])
    stats = native.Stats()
    machine.check_providers(native.PROVIDERS)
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
        "velocity": list(cfg.velocity),
        "boundary_mass": stats.boundary_mass,
        "input_sha256": native.field_sha256(field),
        "output_sha256": native.field_sha256(out),
    }
    require(
        ns > 0 and status == 0 and stats.steps == cfg.steps and stats.rhs_evaluations == 2 * cfg.steps,
        "invalid duration or work",
    )
    require(
        stats.boundary_mass == 0 and stats.time == 0.125 and tuple(cfg.velocity) == SPEEDS[row["velocity"]],
        "invalid duration or transfer",
    )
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
    assembly, details = machine.disassemble(path)
    require(
        manifest["assembly_sha256"] == sha(folder / "sweeps.s")
        and assembly == (folder / "sweeps.s").read_text(),
        "changed assembly",
    )
    require(manifest["counts_sha256"] == sha(folder / "counts.json"), "changed loop counts")
    require(
        manifest["binary_sha256"] == sha(path) and manifest["disassembly"] == details,
        "changed image or disassembly",
    )
    require(manifest["sources"] == sources() and manifest["host"] == host(), "changed sources or host")
    require(manifest["validation_sha256"] == sha(folder / "validation.json"), "changed validation")
    check_freeze(folder, manifest, checked)
    for group in schedule(run):
        for item in group:
            check_evidence(checked[case_id(item)], item)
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
                    addresses = field.ctypes.data, out.ctypes.data
                    methods = [("ck", "generated"), ("public", item["path"])]
                    if item["first"] == "public":
                        methods.reverse()
                    for key, method in methods:
                        require(addresses == (field.ctypes.data, out.ctypes.data), "changed field addresses")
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
