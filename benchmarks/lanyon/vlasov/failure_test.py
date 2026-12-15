#!/usr/bin/env python3
"""Replay the runner with controlled Euler, solve and pinned-source failures."""

import argparse
import json
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch
import urllib.request

import pinned
import run


def copy_verified_sources(destination, local):
    manifest = json.loads(pinned.MANIFEST.read_text())["ElectrostaticVlasov"]
    revision = manifest["revision"]
    for name, digests in manifest["variants"].items():
        filename = name + ".c"
        if local:
            data = (local / filename).read_bytes()
        else:
            url = f"https://raw.githubusercontent.com/lanyonai/ElectrostaticVlasov/{revision}/implementations/{filename}"
            with urllib.request.urlopen(url, timeout=25) as response:
                data = response.read()
        pinned.verify(data, digests["C"])
        (destination / filename).write_bytes(data)


def replay(source, output):
    args = ["run.py", "--source-dir", str(source), "--output", str(output)]
    with patch.object(sys, "argv", args):
        status = run.main()
    return status, json.loads(output.read_text())


def inject(source, output):
    solve, euler = run.solve, run.euler

    def fail_solve(lib, cfg, electric, start, time):
        if cfg.spatial_dims == 2 and cfg.velocity_dims == 2 and cfg.charge < 0:
            raise run.KernelError("Injected SSPRK2 solve failure", 4)
        return solve(lib, cfg, electric, start, time)

    def fail_euler(lib, cfg, electric, start, dt):
        if cfg.spatial_dims == 1 and cfg.velocity_dims == 2:
            raise run.KernelError("Injected Euler stage failure", 3)
        return euler(lib, cfg, electric, start, dt)

    damaged = source / "es_vlasov_2x3v.c"
    damaged.write_bytes(damaged.read_bytes() + b"\n")
    with patch.object(run, "solve", fail_solve), patch.object(run, "euler", fail_euler):
        return replay(source, output)


def differences(clean, injected):
    native = injected["variants"]
    first = native["1x2v"]["first_euler_stage"]
    second = native["2x2v"]["smooth"]["negative"]
    damaged = injected["pinned"]["2x3v"]
    unaffected_variants = all(native[key] == clean["variants"][key] for key in native
                              if key not in ("1x2v", "2x2v"))
    unaffected_smooth = (native["1x2v"]["smooth"] == clean["variants"]["1x2v"]["smooth"]
                         and native["2x2v"]["first_euler_stage"] == clean["variants"]["2x2v"]["first_euler_stage"]
                         and all(native["2x2v"]["smooth"][key] == clean["variants"]["2x2v"]["smooth"][key]
                                 for key in ("free_streaming", "positive")))
    unaffected_native = all(injected[key] == clean[key] for key in ("boundary_outflow", "input_validation", "well"))
    unaffected_pinned = all(injected["pinned"][key] == clean["pinned"][key]
                            for key in injected["pinned"] if key != "2x3v")
    gates = {"euler_error_recorded": first.get("kernel_status") == 3 and first.get("status") == "error",
             "solve_error_recorded": second.get("kernel_status") == 4 and second.get("status") == "error",
             "blob_error_recorded": "Git blob mismatch" in damaged.get("failure", "") and damaged["status"] == "error",
             "unaffected_variants_identical": unaffected_variants and unaffected_smooth,
             "unaffected_native_checks_identical": unaffected_native,
             "unaffected_pinned_probes_identical": unaffected_pinned,
             "aggregate_failure_recorded": not injected["native_pass"] and not injected["pinned_pass"]}
    return {"gates": gates, "first_euler_failure": first, "full_solve_failure": second, "pinned_blob_failure": damaged}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, help="verify pinned C files from this directory")
    parser.add_argument("--output", type=Path, required=True, help="write the failure replay JSON")
    opts = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="ck-vlasov-inject-") as work:
        temp = Path(work)
        source = temp / "source"
        source.mkdir()
        copy_verified_sources(source, opts.source_dir)
        clean_status, clean = replay(source, temp / "clean.json")
        status, result = inject(source, temp / "injected.json")
    report = differences(clean, result)
    report.update({"baseline_exit_status": clean_status, "injected_exit_status": status})
    report["pass"] = clean_status == 0 and status == 1 and all(report["gates"].values())
    opts.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return 0 if report["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
