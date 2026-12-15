#!/usr/bin/env python3
"""Reproduce the Euler Riemann examples with the native CK solver."""

import argparse
import ctypes as c
from datetime import UTC, datetime
import hashlib
import json
import os
from pathlib import Path
import platform
import shlex
import subprocess
import tempfile
import time
import urllib.request

import numpy as np

from reference import conserved, pressure


HERE = Path(__file__).resolve().parent
SOLVER = HERE.parents[2] / "solver"
PIN = "a736aa5f8b17efd225c4692404e2442361d06729"
DIGEST = "57c04f1aedeb877363c1814a1d79aa792cd6423fc3e95b9393b179c0333393a6"
FLAGS = ("-std=c11", "-O3", "-flto", "-fPIC", "-ffp-contract=off", "-fno-fast-math")
PTR = c.POINTER(c.c_double)


class Config(c.Structure):
    _fields_ = [("nx", c.c_size_t), ("ny", c.c_size_t),
                ("final_time", c.c_double), ("workers", c.c_size_t)]


class Report(c.Structure):
    _fields_ = [(key, c.c_size_t) for key in ("steps", "retries", "flattened", "workers")] + [
        (key, c.c_double) for key in ("min_density", "min_pressure", "max_stage_cfl")] + [
        ("boundary_change", c.c_double * 4)]


def pointer(array):
    return array.ctypes.data_as(PTR)


def build(folder, path, include_probe):
    compiler = shlex.split(os.environ.get("CC", "cc"))
    flags = [*FLAGS, "-Wall", "-Wextra", "-Werror", "-I", str(SOLVER)]
    lib = folder / "euler.so"
    inputs = [str(SOLVER / "euler.c")]
    if include_probe:
        if path is None:
            url = f"https://raw.githubusercontent.com/lanyonai/CompressibleEuler/{PIN}/implementations/compressible_euler_2d.c"
            with urllib.request.urlopen(url, timeout=30) as response:
                source = response.read()
        else:
            source = path.read_bytes()
        if hashlib.sha256(source).hexdigest() != DIGEST:
            raise ValueError("Upstream Euler source fails the pinned digest")
        (folder / "upstream.c").write_bytes(source)
        obj = folder / "probe.o"
        subprocess.run([
            *compiler, *flags, "-I", str(folder), "-I", str(HERE), "-Wno-unused-function", "-Wno-unused-variable",
            "-Wno-unused-parameter", "-Wno-strict-prototypes", "-c", str(HERE / "probe.c"), "-o", str(obj),
        ], check=True)
        inputs.append(str(obj))
    subprocess.run([*compiler, *flags, "-shared", *inputs, "-lm", "-o", str(lib)], check=True)
    version = subprocess.check_output([*compiler, "--version"], text=True).splitlines()[0]
    library = c.CDLL(str(lib))
    entries = [library.ck_euler_solve]
    if include_probe:
        entries.append(library.lanyon_euler_solve)
    for entry in entries:
        entry.argtypes = (c.POINTER(Config), PTR, PTR, c.POINTER(Report))
        entry.restype = c.c_int
    return library, version


def advance(library, initial, end_time, workers, method="ck_euler_solve"):
    initial = np.ascontiguousarray(initial)
    ny, nx, _ = initial.shape
    config = Config(nx, ny, end_time, workers)
    out = np.empty_like(initial)
    report = Report()
    entry = getattr(library, method)
    args = config, pointer(initial), pointer(out), c.byref(report)
    start_utc = datetime.now(UTC).isoformat()
    before = time.perf_counter()
    status = entry(*args)
    duration = time.perf_counter() - before
    end_utc = datetime.now(UTC).isoformat()
    if status != 0 or not np.isfinite(out).all() or min(report.min_density, report.min_pressure) <= 0:
        raise RuntimeError(f"Numerical solve failed for {nx} x {ny}, status {status}")
    stats = {key: getattr(report, key) for key, _ in Report._fields_ if key != "boundary_change"}
    stats["boundary_change"] = list(report.boundary_change)
    stats["balance_residual"] = ((out - initial).mean(axis=(0, 1)) - stats["boundary_change"]).tolist()
    stats["seconds_native_call"] = duration
    stats["start_utc"] = start_utc
    stats["end_utc"] = end_utc
    if np.max(np.abs(stats["balance_residual"])) > 1e-9:
        raise AssertionError(f"Conserved state violates boundary-flux balance: {stats}")
    return out, stats


def quadrant(side):
    split = side * 4 // 5
    out = np.empty((side, side, 4))
    out[split:, :split] = conserved(0.5323, 1.206, 0.0, 0.3)
    out[split:, split:] = conserved(1.5, 0.0, 0.0, 1.5)
    out[:split, :split] = conserved(0.138, 1.206, 1.206, 0.029)
    out[:split, split:] = conserved(0.5323, 0.0, 1.206, 0.3)
    return out


def restrict(field):
    ny, nx, components = field.shape
    return field.reshape(ny // 2, 2, nx // 2, 2, components).mean(axis=(1, 3))


def quadrant_series(library, sizes, workers):
    cases = []
    previous = None
    for side in sizes:
        out, stats = advance(library, quadrant(side), 0.8, workers)
        delta = out - out.transpose(1, 0, 2)[:, :, [0, 2, 1, 3]]
        rho = out[:, :, 0]
        p = pressure(out)
        stats.update({
            "side": side, "density": [float(rho.min()), float(rho.max())],
            "pressure": [float(p.min()), float(p.max())],
            "diag_density_linf": float(np.abs(delta[:, :, 0]).max()),
            "diag_pressure_linf": float(np.abs(p - p.T).max()),
            "diag_conserved_linf": float(np.abs(delta).max()),
        })
        if max(stats["diag_density_linf"], stats["diag_pressure_linf"]) > 5e-7:
            raise AssertionError(f"Quadrant lost diagonal symmetry: {stats}")
        if previous is not None and previous.shape[0] * 2 == side:
            coarse = restrict(out)
            stats["delta_vs_previous"] = {
                "density_l1": float(np.mean(np.abs(previous[:, :, 0] - coarse[:, :, 0]))),
                "pressure_l1": float(np.mean(np.abs(pressure(previous) - pressure(coarse)))),
            }
        cases.append(stats)
        previous = out
        print(f"{side} x {side}: {stats['steps']} steps, {stats['seconds_native_call']:.2f} s", flush=True)
    changes = [case["delta_vs_previous"] for case in cases if "delta_vs_previous" in case]
    for coarse, fine in zip(changes, changes[1:]):
        if not all(fine[name] < coarse[name] for name in coarse):
            raise AssertionError(f"Quadrant failed to improve under restriction: {coarse}, {fine}")
    return cases, out


def save_figures(folder, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    folder.mkdir(parents=True, exist_ok=True)
    for label, values, colors in (("Density", out[:, :, 0], "viridis"), ("Pressure", pressure(out), "magma")):
        fig, ax = plt.subplots(figsize=(6.5, 5.4), dpi=170, layout="constrained")
        image = ax.imshow(values, origin="lower", interpolation="nearest", extent=(0, 1, 0, 1), cmap=colors)
        ax.set(xlabel="x", ylabel="y", title=f"{label} at t = 0.8 · 800 × 800 Euler")
        fig.colorbar(image, ax=ax, label=label)
        fig.savefig(folder / (label.lower() + "-800.png"))
        plt.close(fig)


def compare(library, side, workers, baseline=None):
    names = ["ck_euler_solve", "lanyon_euler_solve"]
    warmup = quadrant(40)
    for method in names:
        advance(library, warmup, 0.05, workers, method)
    initial = quadrant(side)
    records = []
    for order in (names, list(reversed(names))):
        pair, output = {"first": order[0]}, {}
        for method in order:
            output[method], pair[method] = advance(library, initial, 0.8, workers, method)
            print(f"{side} x {side} {method}: {pair[method]['steps']} steps, "
                  f"{pair[method]['seconds_native_call']:.2f} s", flush=True)
        policy_keys = ("steps", "retries", "flattened", "workers")
        pair["equal_step_policy_counts"] = all(pair[names[0]][key] == pair[names[1]][key] for key in policy_keys)
        lhs, rhs = (output[method] for method in names)
        if baseline is not None:
            pair["matches_frozen_native"] = bool(np.array_equal(lhs.view(np.uint64), baseline.view(np.uint64)))
        err = np.abs(lhs - rhs)
        pe = np.abs(pressure(lhs) - pressure(rhs))
        pair["mean_conserved_diff"] = err.mean(axis=(0, 1)).tolist()
        pair["max_conserved_diff"] = err.max(axis=(0, 1)).tolist()
        pair["mean_pressure_diff"] = float(pe.mean())
        pair["max_pressure_diff"] = float(pe.max())
        pair["final_fields_within_gate"] = bool(max(np.max(err), np.max(pe)) <= 5e-8)
        records.append(pair)
        print(f"Paired endpoint max differences, conserved {max(pair['max_conserved_diff']):.3g}, "
              f"pressure {pair['max_pressure_diff']:.3g}", flush=True)
        if (not pair["equal_step_policy_counts"] or not pair["final_fields_within_gate"] or
                not pair.get("matches_frozen_native", True)):
            break
        pair["pinned_over_ck"] = pair[names[1]]["seconds_native_call"] / pair[names[0]]["seconds_native_call"]
    return {"side": side, "workers_requested": workers, "end_time": 0.8,
            "initial_conserved_sha256": hashlib.sha256(initial.view(np.uint8)).hexdigest(), "pairs": records}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--grid", type=int, choices=(100, 200, 400, 800), default=800)
    parser.add_argument("--quadrant-only", action="store_true")
    parser.add_argument("--checks-only", action="store_true")
    parser.add_argument("--compare", action="store_true", help="Run both paired orders on only the selected grid")
    parser.add_argument("--baseline-field", type=Path, help="Check CK against this frozen field on a paired run")
    parser.add_argument("--raw", type=Path, help="Write the largest field as a NumPy .npy file")
    parser.add_argument("--figure-dir", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.workers < 1 or args.workers > 64 or sum((args.checks_only, args.quadrant_only, args.compare)) > 1:
        parser.error("Choose 1–64 workers and one optional run mode")
    if args.figure_dir and args.grid != 800:
        parser.error("The figures require the full 800 × 800 grid")
    if args.baseline_field and not args.compare:
        parser.error("Use --baseline-field with --compare")
    baseline = None if args.baseline_field is None else np.load(args.baseline_field, mmap_mode="r", allow_pickle=False)
    if baseline is not None and baseline.shape != (args.grid, args.grid, 4):
        parser.error("The baseline shape must match the selected grid")

    with tempfile.TemporaryDirectory(prefix="ck-lanyon-euler-") as temp:
        lib, compiler = build(Path(temp), args.source, include_probe=not args.quadrant_only)
        data = {"compiler": compiler, "flags": FLAGS, "platform": platform.platform(),
                "upstream_pin": PIN, "upstream_sha256": DIGEST, "numpy": np.__version__}
        if platform.system() == "Darwin":
            data["cpu"] = subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
        data["source_sha256"] = {
            file.name: hashlib.sha256(file.read_bytes()).hexdigest()
            for file in (SOLVER / "euler.c", SOLVER / "euler.h", HERE / "probe.c", HERE / "euler_pinned.inc", Path(__file__))
        }
        if args.baseline_field:
            with args.baseline_field.open("rb") as handle:
                data["frozen_native_raw_sha256"] = hashlib.file_digest(handle, "sha256").hexdigest()
        if not args.quadrant_only:
            from verify import checks
            data.update(checks(lib, advance, quadrant, Config, Report))
        if args.compare:
            if not data["public_component_probes"]["all_match_threshold"]:
                raise RuntimeError("The pinned component equivalence gate failed")
            data["paired_comparison"] = compare(lib, args.grid, args.workers, baseline)
        elif not args.checks_only:
            sizes = [n for n in (100, 200, 400, 800) if n <= args.grid]
            data["quadrant"], field = quadrant_series(lib, sizes, args.workers)
            if args.raw:
                with args.raw.open("xb") as handle:
                    np.save(handle, field)
            if args.figure_dir:
                save_figures(args.figure_dir, field)
        if args.output:
            with args.output.open("x") as handle:
                json.dump(data, handle, indent=2, allow_nan=False)
                handle.write("\n")


if __name__ == "__main__":
    main()
