"""Verify complete signed-transport workloads before comparing the paired timings."""

import argparse
import json
import math
import random
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

from audit import check_validation
from traversal import check_machine

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
# Use the previously published 2D estimator and 2% equivalence band unchanged.
PLANAR = HERE.parent / "burgers_plane" / "analysis.py"
spec = spec_from_file_location("plane_stats", PLANAR)
plane = module_from_spec(spec)
spec.loader.exec_module(plane)
require, sha, check_digest = plane.require, plane.sha, plane.check_digest
decision, summarize = plane.decision, plane.summarize
PAIRS, MARGIN = plane.PAIRS, plane.MARGIN
PIN = "df5d9b5e72769d1a61a92f2f4cf839d5f808f2a6"
SPEEDS = {
    "forward": (1.0, -0.5, 0.25),
    "reverse": (-1.0, 0.5, -0.25),
    "partial": (1.0, 0.0, -0.5),
}
ALL_CASES = [
    (name, n, velocity, "guarded" if velocity == "partial" else "raw")
    for n in (32, 64)
    for name in ("mixed", "patch")
    for velocity in SPEEDS
]
CONDITIONS = [case for case in ALL_CASES if case[-1] == "raw"]
WITHHELD = [
    {
        "name": name,
        "n": n,
        "velocity": v,
        "path": path,
        "decision": "withheld",
        "reason": "bulk zero in guarded sweep",
    }
    for name, n, v, path in ALL_CASES
    if path == "guarded"
]
SEEDS = (2026121510, 2026121511)


def interval_seed(run, index):
    return 2026121600 + 100 * run + index


def schedule(run):
    """Return a distinct balanced shuffle for each process."""
    require(run in (1, 2), "unexpected process")
    rng = random.Random(SEEDS[run - 1])
    warm, pairs = [], []
    for index, (name, n, velocity, path) in enumerate(CONDITIONS):
        job = {"name": name, "n": n, "velocity": velocity, "path": path}
        warm.append({**job, "variant": 25, "first": "ck" if (run + index) % 2 else "public"})
        orders = ["ck", "public"] * (PAIRS // 2)
        rng.shuffle(orders)
        for j, first in enumerate(orders):
            pairs.append({**job, "variant": j, "first": first})
    rng.shuffle(warm)
    rng.shuffle(pairs)
    return warm, pairs


def case_id(row):
    return "{name}-{n}-{velocity}-{path}-{variant}".format(**row)


def check_evidence(evidence, row):
    check = evidence["preflight"]
    steps, j = row["n"], row["variant"]
    require(
        (check["name"], check["n"], check["variant"], check["velocity"], check["provider"])
        == (row["name"], steps, j, row["velocity"], row["path"]),
        "wrong preflight case",
    )
    require(tuple(check["velocity_xyz"]) == SPEEDS[row["velocity"]], "wrong velocity components")
    require(tuple(check["shift_xyz"]) == (j, 3 * j, 5 * j), "wrong translation")
    require(check["observed_frames"] == 3 * steps + 1, "missing stages")
    for method in ("generated", "public"):
        require(0 <= check[f"max_{method}_translation_gap"] <= 1e-11, "translation mismatch")
        for diagnostic in ("mean_drift", "range_excess"):
            require(0 <= check[f"{method}_max_{diagnostic}"] <= 1e-12, "failed physical check")
    require(evidence["input_sha256"] == check["initial_sha256"], "input mismatch")
    for key in ("initial_sha256", "ck_sha256", "public_sha256"):
        check_digest(check[key])
    require(check["steps"] == steps and check["rhs_evaluations"] == 2 * steps, "wrong work")
    require(0 <= check["max_gap"] <= 1e-11, "field mismatch")


def validate(report, run):
    require(report["run"] == run and report["seed"] == SEEDS[run - 1], "wrong run")
    require(report["complete"] is True and report["correctness_passed"] is True, "incomplete campaign")
    for key in ("binary_sha256", "freeze_sha256", "validation_sha256", "assembly_sha256"):
        check_digest(report[key])
    require(report["build"]["public_pin"]["git_blob_sha1"] == PIN, "wrong public pin")
    require(report["binary_sha256"] == report["build"]["library_sha256"], "binary mismatch")
    require(
        all(report["sources"].get(k) == v for k, v in report["build"]["sources_sha256"].items()),
        "unbound build sources",
    )
    for path, digest in report["sources"].items():
        require(sha(ROOT / path) == digest, f"changed source {path}")
    for key in ("load_before", "load_after"):
        require(len(report[key]) == 3 and all(math.isfinite(x) and x >= 0 for x in report[key]), "missing load")
    trials = {}
    for section, expected in zip(("warm", "pairs"), schedule(run), strict=True):
        require(len(report[section]) == len(expected), "missing or extra pairs")
        for row, item in zip(report[section], expected, strict=True):
            require(all(row[k] == v for k, v in item.items()), "pair assignment differs")
            check_evidence(row, row)
            identity = (row["name"], row["n"], row["variant"])
            require(
                trials.setdefault(identity, row["input_sha256"]) == row["input_sha256"],
                "field changed by speed",
            )
            steps = row["n"]
            for key in ("ck", "public"):
                result = row[key]
                require(
                    result["status"] == 0
                    and result["steps"] == steps
                    and result["rhs_evaluations"] == 2 * steps,
                    "incorrect work",
                )
                require(tuple(result["velocity"]) == SPEEDS[row["velocity"]], "changed velocity")
                require(result["input_sha256"] == row["input_sha256"], "input changed")
                require(result["output_sha256"] == row["preflight"][key + "_sha256"], "wrong field")
                require(result["boundary_mass"] == 0 and result["time"] == 0.125, "mass or time error")
                require(type(result["ns"]) is int and result["ns"] > 0, "invalid time")
    require(len(set(trials.values())) == len(trials) == 4 * (PAIRS + 1), "duplicate shifted input")


def check_freeze(folder, manifest, inputs):
    check_machine(manifest, folder, SPEEDS, sha)
    require(manifest["withheld"] == WITHHELD and manifest["correctness_passed"] is True, "incorrect exclusions")
    require(
        manifest["build"]["flags"]
        == [
            "-std=c11",
            "-O3",
            "-flto",
            "-fPIC",
            "-shared",
            "-fno-fast-math",
            "-ffp-contract=off",
            "-fno-math-errno",
            "-Wl,-install_name,@rpath/advection-cube.dylib",
        ],
        "changed flags",
    )
    require(len(inputs) == len(ALL_CASES) * (PAIRS + 1), "missing preflight")
    validation = json.loads((folder / "validation.json").read_bytes())
    check_validation(validation)
    cases = {(r["name"], r["n"], r["velocity"]): r for r in validation["cases"]}
    for name, n, velocity, path in ALL_CASES:
        ref = cases[name, n, velocity]["providers"]
        for j in (*range(PAIRS), 25):
            spec = {"name": name, "n": n, "velocity": velocity, "path": path, "variant": j}
            entry = inputs[case_id(spec)]
            check_evidence(entry, spec)
            proof = entry["preflight"]
            for k, m in [("ck", "generated"), ("public", path)]:
                require(
                    proof["baseline_" + k + "_sha256"]
                    == ref[m]["final_sha256"]
                    == proof["undo_" + k + "_sha256"],
                    "shift baseline differs",
                )
                if j == 0:
                    require(
                        proof[k + "_sha256"] == ref[m]["final_sha256"]
                        and proof["initial_sha256"] == ref[m]["initial_sha256"],
                        "unshifted input or output changed",
                    )


def check_archive(folder):
    freeze, validation = folder / "freeze.json", folder / "validation.json"
    manifest = json.loads(freeze.read_bytes())
    require(manifest["validation_sha256"] == sha(validation), "changed validation")
    require(manifest["assembly_sha256"] == sha(folder / "sweeps.s"), "changed disassembly")

    inputs = manifest.pop("inputs")
    check_freeze(folder, manifest, inputs)
    paths = [folder / f"run-{i}.json" for i in (1, 2)]
    reports = [json.loads(p.read_bytes()) for p in paths]
    for run, report in enumerate(reports, 1):
        require(report["freeze_sha256"] == sha(freeze), "changed freeze")
        require(all(report[k] == v for k, v in manifest.items()), "changed campaign metadata")
        validate(report, run)
        for row in report["warm"] + report["pairs"]:
            require(
                inputs[case_id(row)] == {k: row[k] for k in ("input_sha256", "preflight")}, "changed evidence"
            )
    findings = []
    for index, (name, n, velocity, path) in enumerate(CONDITIONS):
        stats = []
        for run, report in enumerate(reports, 1):
            rows = [
                r
                for r in report["pairs"]
                if (r["name"], r["n"], r["velocity"], r["path"]) == (name, n, velocity, path)
            ]
            seed = interval_seed(run, index)
            stats.append({**summarize(rows, seed), "interval_seed": seed})
        findings.append(
            {
                "name": name,
                "n": n,
                "velocity": velocity,
                "path": path,
                "runs": stats,
                "decision": decision(stats),
            }
        )
    return {
        "unique_inputs_including_warmup": 4 * (PAIRS + 1),
        "timed_solves": 4 * PAIRS * len(CONDITIONS),
        "ratio": "public_ns / ck_ns per pair",
        "margin": MARGIN,
        "conditions": findings,
        "withheld": WITHHELD,
        "archive_sha256": list(map(sha, paths)),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    folder = parser.parse_args().directory
    result = check_archive(folder)
    with (folder / "paired.json").open("x") as f:
        f.write(json.dumps(result, indent=2, allow_nan=False) + "\n")
