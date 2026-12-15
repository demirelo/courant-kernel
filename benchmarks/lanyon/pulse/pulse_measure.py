"""Prepare a checked pulse campaign, then execute each balanced order in a new process."""

import argparse
import gc
import os
import platform
import subprocess
from pathlib import Path

import pulse_machine as machine
import pulse_native as native
from pulse_protocol import (
    RECORDS,
    SEEDS,
    check_freeze,
    dump,
    read,
    require,
    schedule,
    sha,
    sources,
    validate_run,
)


def host():
    return {
        "cpu": subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip(),
        "platform": platform.platform(),
        "python": platform.python_version(),
        "clock": "CLOCK_MONOTONIC_RAW",
        "threads": 1,
    }


def prepare(folder, pins, evidence):
    folder.mkdir(parents=True, exist_ok=False)
    before = sources()
    library, build = native.build(folder, pins)
    lib = native.load(library)
    text = machine.listing(library)
    names = machine.addresses(library, lib)
    (folder / "pulse.s").write_text(text)
    assembly = machine.inspect(text, names)
    proof = read(evidence)
    dump(folder / "reproducibility.json", proof)
    accuracy = native.compare_suite(lib)
    dump(folder / "accuracy.json", accuracy)
    fields = native.preflight(lib, folder)
    dispatch = native.check_dispatch(lib, folder)
    mutation = native.dead_dispatch(folder, build)
    manifest = {
        "dispatch": dispatch,
        "dead_control": mutation,
        "build": build,
        "assembly": assembly,
        "host": host(),
        "sources": before,
        "records": {p: sha(folder / p) for p in sorted(RECORDS)},
        **fields,
    }
    require(before == sources() and sha(library) == build["library_sha256"], "changed preflight")
    check_freeze(folder, manifest)
    dump(folder / "freeze.json", manifest)


def measure(folder, run):
    freeze_path = folder / "freeze.json"
    library = folder / "pulse.dylib"
    freeze = read(freeze_path)
    expected_hash = sha(freeze_path)
    require(
        sha(library) == freeze["build"]["library_sha256"]
        and sources() == freeze["sources"]
        and host() == freeze["host"],
        "changed binary, sources or host",
    )
    inputs, tables = check_freeze(folder, freeze)
    if run == 2:
        validate_run(read(folder / "run-1.json"), 1, freeze, expected_hash, inputs, tables)
    lib = native.load(library)
    require(
        machine.inspect(machine.listing(library), machine.addresses(library, lib)) == freeze["assembly"],
        "loaded code differs",
    )
    report = {
        "run": run,
        "seed": SEEDS[run - 1],
        "host": host(),
        "freeze_sha256": expected_hash,
        "library_sha256": sha(library),
        "load_before": os.getloadavg(),
        "complete": False,
        "warm": [],
        "pairs": [],
    }
    with (folder / f"run-{run}.json").open("x") as stream:
        gc.disable()
        try:
            for section, items in zip(("warm", "pairs"), schedule(run), strict=True):
                for item in items:
                    native.batch_pair(
                        lib, item, inputs, tables, report[section], freeze["assembly"]["addresses"]
                    )
            report["load_after"] = os.getloadavg()
            require(
                sha(library) == report["library_sha256"]
                and sha(freeze_path) == expected_hash
                and sources() == freeze["sources"],
                "changed campaign",
            )
            report["complete"] = True
            validate_run(report, run, freeze, expected_hash, inputs, tables)
        except BaseException as error:
            report.update(complete=False, failure=str(error))
            raise
        finally:
            gc.enable()
            import json

            json.dump(report, stream, indent=2, allow_nan=False)
            stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("prepare", "1", "2"))
    parser.add_argument("folder", type=Path)
    parser.add_argument("--pins", type=Path)
    parser.add_argument("--evidence", type=Path)
    args = parser.parse_args()
    if args.phase == "prepare":
        if args.pins is None or args.evidence is None:
            parser.error("prepare needs --pins and --evidence")
        prepare(args.folder, args.pins, args.evidence)
    else:
        measure(args.folder, int(args.phase))
