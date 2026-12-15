"""Collect six independent pulse builds and one full numerical suite."""

import argparse
import subprocess
import sys
import time
from pathlib import Path

from pulse_protocol import ROOT, dump, read, require, sha

COMPILER = ROOT / "tools/compile_pulse.py"
INPUTS = {name: ROOT / f"examples/pulse-{name}.json" for name in ("short", "explicit")}


def invoke(directory, arguments):
    start = time.perf_counter_ns()
    subprocess.run(
        [sys.executable, "-B", str(COMPILER), *map(str, arguments), "--output", str(directory)],
        cwd=ROOT,
        check=True,
    )
    elapsed = time.perf_counter_ns() - start
    manifest = read(directory / "manifest.json")
    for name, digest in manifest["artifacts"].items():
        require(sha(directory / name) == digest, "generated bundle changed")
    return {"elapsed_ns": elapsed, "manifest": manifest, "costs": read(directory / "costs.json")}


def collect(folder):
    folder = folder.resolve()
    folder.mkdir(exist_ok=False, parents=True)
    builds = []
    reference = None
    # Alternate which syntax starts a round. Launch one new interpreter and
    # compile fresh C, real Lean and Lean Float source in every directory.
    for trial in (1, 2, 3):
        for name in list(INPUTS) if trial % 2 else list(reversed(INPUTS)):
            spec = INPUTS[name]
            path = folder / f"{name}-{trial}"
            build = invoke(path, ["build", spec])
            hashes = build["manifest"]["reproducible_artifacts"]
            if reference is None:
                reference = hashes
            require(hashes == reference, "generated output drift")
            builds.append({"form": name, "trial": trial, "input_sha256": sha(spec), **build})
            print(f"{name} {trial} passed", flush=True)
    suite = invoke(folder / "suite", ["suite"])
    suite["data"] = read(folder / "suite/suite.json")
    record = {"builds": builds, "suite": suite}
    dump(folder / "evidence.json", record)
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    collect(parser.parse_args().directory)
