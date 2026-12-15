"""Freeze one macOS arm64 image, verify all fixtures, and measure paired solves."""
import argparse
import ctypes as ct
import gc
import hashlib
import json
from pathlib import Path
import platform
import re
import subprocess
from time import perf_counter_ns

import numpy as np

from analysis import HERE, ROOT, SEEDS, require, schedule, sha, validate
import fixtures
import native
import verify


def dump(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")


def sources():
    names = [HERE / n for n in ("analysis.py", "timing.py", "audit.py", "adapter.h")]
    names.extend([ROOT / "solver/burgers_plane_spatial.inc", ROOT / "CourantKernel/BurgersPlane.lean"])
    return {**native.sources(), **{str(f.relative_to(ROOT)): sha(f) for f in names}}


def disassemble(library):
    require(platform.machine() == "arm64" and platform.system() == "Darwin", "Expected Apple Silicon")
    raw = subprocess.check_output(["otool", "-tvV", str(library)], text=True)
    stages = {}
    for method in ("generated", "public_guarded", "public_raw"):
        sym = "_ck_burgers_plane_" + method + "_stage"
        match = re.search(r"^" + sym + r":\n((?:[0-9a-f]{16}\s+[^\n]+\n)+)", raw, re.M)
        require(match is not None, f"Cannot read {sym}")
        body = match.group(1)
        lines = body.splitlines()
        ops = [line.split()[1] for line in lines]
        calls = [line for line, op in zip(lines, ops) if op in ("bl", "blr", "br", "blraa", "blrab")]
        require(len(lines) > 50 and "ret" in ops and not calls, f"Inspect {sym} disassembly: {calls[:3]}")
        stages[method] = dict(instructions=len(lines), calls=calls, divisions=ops.count("fdiv"),
                              sha256=hashlib.sha256(body.encode()).hexdigest())
    return stages


def host():
    return {"cpu": subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip(),
            "platform": platform.platform(), "python": platform.python_version(), "numpy": np.__version__}


def prepare(folder, source):
    folder.mkdir(parents=True, exist_ok=False)
    before = sources()
    path, metadata = native.build(folder, source)
    asm = disassemble(path)
    lib = native.open_library(path)
    correctness = verify.run_suite(lib)
    dump(folder / "validation.json", correctness)
    seen = set()
    checked = {}
    for run in (1, 2):
        for section in schedule(run):
            for spec in section:
                name, n, key, method = (spec[k] for k in ("name", "n", "variant", "path"))
                digest = native.field_sha256(fixtures.timing_initial(name, n, key))
                require(digest not in seen, "repeated field")
                seen.add(digest)
                proof = verify.check_timing_input(lib, name, n, key, method)
                require(proof["initial_sha256"] == digest and 0 <= proof["max_gap"] <= 1e-10
                        and proof["steps"] == native.config(n, "0.1").steps
                        and proof["observed_frames"] == proof["steps"] + 1
                        and proof["rhs_evaluations"] == 2 * proof["steps"],
                        "untimed validation failed")
                require(method != "raw" or proof["minimum_trace"] > 0, "raw stage could divide by zero")
                checked[str(key)] = {"input_sha256": digest, "preflight": proof}
                if len(checked) % 50 == 0:
                    print("Validated", len(checked), "distinct pairs", flush=True)
    require(before == sources() and sha(path) == metadata["library_sha256"], "source or image changed")
    dump(folder / "freeze.json", dict(sources=before, host=host(), disassembly=asm, binary_sha256=sha(path),
         correctness_passed=True, validation_sha256=sha(folder / "validation.json"), build=metadata,
         library=path.name, inputs=checked))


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
    entry = row[key] = dict(ns=ns, status=status, steps=stats.steps, rhs_evaluations=stats.rhs_evaluations,
                            time=stats.time, boundary_mass=stats.boundary_mass, input_sha256=native.field_sha256(field),
                            output_sha256=native.field_sha256(out))
    require(ns > 0 and status == 0 and stats.steps == cfg.steps and stats.rhs_evaluations == 2 * cfg.steps,
            "invalid duration or work")
    require(stats.boundary_mass == 0 and abs(stats.time - 0.1) < 1e-14, "invalid duration or transfer")
    require(np.isfinite(out).all() and entry["input_sha256"] == row["input_sha256"] and
            entry["output_sha256"] == row["preflight"][key + "_sha256"], "incorrect timed output or input mutation")


def measure(folder, run):
    freeze = folder / "freeze.json"
    manifest = json.loads(freeze.read_text())
    checked = manifest.pop("inputs")
    path = folder / manifest["library"]
    require(manifest["binary_sha256"] == sha(path) and manifest["disassembly"] == disassemble(path),
            "changed image or disassembly")
    require(manifest["sources"] == sources() and manifest["host"] == host(), "changed sources or host")
    require(manifest["validation_sha256"] == sha(folder / "validation.json"), "changed validation")
    if run == 2:
        first = json.loads((folder / "run-1.json").read_text())
        validate(first, 1, set())
        require(first["freeze_sha256"] == sha(freeze), "freeze changed after run 1")
    report = dict(**manifest, complete=False, run=run, seed=SEEDS[run - 1], freeze_sha256=sha(freeze),
                  pairs=[], warm=[])
    lib = native.open_library(path)
    # An existing file prevents a second attempt, even after an interrupted run.
    with (folder / f"run-{run}.json").open("x") as dest:
        gc.disable()
        try:
            for section, entries in zip(("warm", "pairs"), schedule(run)):
                for item in entries:
                    row = dict(**item, **checked[str(item["variant"])])
                    report[section].append(row)
                    initial = fixtures.timing_initial(item["name"], item["n"], item["variant"])
                    require(native.field_sha256(initial) == row["input_sha256"], "changed fixture")
                    field, out = np.empty_like(initial), np.empty_like(initial)
                    methods = [("ck", "generated"), ("public", item["path"])]
                    if item["first"] == "public":
                        methods.reverse()
                    for key, method in methods:
                        solve(lib, method, initial, field, out, row, key)
            require(sha(path) == manifest["binary_sha256"] and sources() == manifest["sources"]
                    and sha(freeze) == report["freeze_sha256"], "changed campaign")
            report["complete"] = True
            validate(report, run, set())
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
