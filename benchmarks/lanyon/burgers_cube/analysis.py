"""Check every 3D Burgers trial against the frozen workload before computing ratios."""

import argparse
import json
import math
import random
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
# Reuse the exact estimator and decision rule of the frozen planar experiment.
PLANAR = HERE.parent / "burgers_plane" / "analysis.py"
spec = spec_from_file_location("planar_stats", PLANAR)
plane = module_from_spec(spec)
spec.loader.exec_module(plane)
require, sha, check_digest = plane.require, plane.sha, plane.check_digest
decision, summarize = plane.decision, plane.summarize
PAIRS, MARGIN = plane.PAIRS, plane.MARGIN
CONDITIONS = [
    (name, n, path)
    for n in (32, 64)
    for name, path in (("mixed", "guarded"), ("mixed", "raw"), ("patch", "guarded"))
]
SEEDS = (2026121506, 2026121507)


def schedule(run):
    """Use 24 translations and one disjoint warm-up in each condition."""
    rng = random.Random(SEEDS[run - 1])
    warm, pairs = [], []
    for index, (name, n, path) in enumerate(CONDITIONS):
        orders = ["ck", "public"] * (PAIRS // 2)
        rng.shuffle(orders)
        warm.append(
            {
                "name": name,
                "n": n,
                "path": path,
                "variant": 25,
                "first": "ck" if (run + index) % 2 else "public",
            }
        )
        for j, first in enumerate(orders):
            pairs.append({"name": name, "n": n, "path": path, "variant": j, "first": first})
    rng.shuffle(warm)
    rng.shuffle(pairs)
    return warm, pairs


def case_id(row):
    return "{name}-{n}-{path}-{variant}".format(**row)


def check_evidence(evidence, row):
    check = evidence["preflight"]
    steps = row["n"]
    j = row["variant"]
    require(
        (check["name"], check["n"], check["variant"], check["provider"])
        == (row["name"], row["n"], j, row["path"]),
        "incorrect fixture",
    )
    require(tuple(check["shift_xyz"]) == (j, 3 * j, 5 * j), "changed shift")
    require(check["observed_frames"] == 3 * steps + 1, "missing stage")
    for method in ("generated", "public"):
        require(0 <= check[f"max_{method}_translation_gap"] <= 1e-11, "translation mismatch")
        for diagnostic in ("mean_drift", "range_excess"):
            require(0 <= check[f"{method}_max_{diagnostic}"] <= 1e-12, "failed physical check")
    require(evidence["input_sha256"] == check["initial_sha256"], "input mismatch")
    for key in ("initial_sha256", "ck_sha256", "public_sha256"):
        check_digest(check[key])
    require(check["steps"] == steps and check["rhs_evaluations"] == 2 * steps, "wrong work")
    require(0 <= check["max_gap"] <= 1e-11, "field mismatch")
    if row["path"] == "raw":
        require(row["name"] == "mixed" and 0 < check["minimum_trace"] <= 1, "raw zero risk")


def check_validation(data):
    require(data["passed"] is True and data["case_count"] == len(data["cases"]) == 28, "missing cases")
    require([entry["n"] for entry in data["rational_cases"]] == [1, 2, 3, 5], "missing exact test")
    require(data["public_probes"]["raw_zero_output_unchanged"] is True, "raw zero acceptance")
    require(len(data["public_probes"]["pairs"]) == 60, "missing interface probe")
    for wave in ("smooth_diagonal", "stationary_diagonal"):
        for provider in ("generated", "guarded"):
            values = data["convergence"][wave][provider]
            a, b, c = values["errors"]
            require(a > b > c > 0 and math.log2(b / c) >= 1.3, "failed convergence")
    for example in data["cases"]:
        require(max(example["max_final_gaps"].values()) <= 1e-11, "failed comparison")
        for provider in example["providers"].values():
            require(provider["observed_frames"] == 3 * example["steps"] + 1, "incomplete stage history")
            require(max(provider["max_mean_drift"], provider["max_range_excess"]) <= 1e-12, "physical failure")


def validate(report, run):
    require(report["run"] == run and report["seed"] == SEEDS[run - 1], "wrong run")
    require(report["complete"] is True and report["correctness_passed"] is True, "incomplete campaign")
    for key in ("binary_sha256", "freeze_sha256", "validation_sha256"):
        check_digest(report[key])
    require(
        report["build"]["public_pin"]["git_blob_sha1"] == "b0efcdc3ce3de533272aefae8542af76d4b6afbb",
        "wrong public pin",
    )
    require(report["binary_sha256"] == report["build"]["library_sha256"], "changed binary")
    require(
        all(report["sources"].get(k) == v for k, v in report["build"]["sources_sha256"].items()),
        "unbound build sources",
    )
    for path, digest in report["sources"].items():
        require(sha(ROOT / path) == digest, f"changed source {path}")
    for key in ("load_before", "load_after"):
        require(len(report[key]) == 3 and all(math.isfinite(x) and x >= 0 for x in report[key]), "missing load")
    stages = report["disassembly"]
    require(set(stages) == {"generated", "public_guarded", "public_raw"}, "missing stage")
    for item in stages.values():
        require(item["instructions"] > 50 and item["calls"] == [], "unexpected stage calls")
        check_digest(item["sha256"])
    trials = {}
    for section, expected in zip(("warm", "pairs"), schedule(run), strict=True):
        require(len(report[section]) == len(expected), "missing or extra pairs")
        for row, spec in zip(report[section], expected, strict=True):
            require(all(row[k] == v for k, v in spec.items()), "pair assignment differs")
            check_evidence(row, row)
            identity = (row["name"], row["n"], row["variant"])
            require(
                trials.setdefault(identity, row["input_sha256"]) == row["input_sha256"],
                "guard and raw fixtures differ",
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
                require(result["input_sha256"] == row["input_sha256"], "input changed")
                require(result["output_sha256"] == row["preflight"][key + "_sha256"], "wrong field")
                require(
                    result["boundary_mass"] == 0 and abs(result["time"] - 0.1) < 1e-14, "mass or time error"
                )
                require(type(result["ns"]) is int and result["ns"] > 0, "invalid time")
    require(len(set(trials.values())) == len(trials) == 4 * (PAIRS + 1), "duplicate shifted input")


def check_archive(reports, freeze, validation):
    require(len(reports) == 2, "expected two processes")
    manifest = json.loads(freeze.read_bytes())
    require(manifest["validation_sha256"] == sha(validation), "changed validation")
    check_validation(json.loads(validation.read_bytes()))
    inputs = manifest.pop("inputs")
    require(len(inputs) == len(CONDITIONS) * (PAIRS + 1), "preflight count")
    for run, report in enumerate(reports, 1):
        require(report["freeze_sha256"] == sha(freeze), "changed freeze")
        require(all(report[k] == v for k, v in manifest.items()), "changed campaign metadata")
        validate(report, run)
        for row in report["warm"] + report["pairs"]:
            require(
                inputs[case_id(row)] == {k: row[k] for k in ("input_sha256", "preflight")}, "changed evidence"
            )
    findings = []
    for index, (name, n, path) in enumerate(CONDITIONS):
        stats = []
        for report in reports:
            rows = [r for r in report["pairs"] if (r["name"], r["n"], r["path"]) == (name, n, path)]
            stats.append(summarize(rows, report["seed"] + index))
        findings.append({"name": name, "n": n, "path": path, "runs": stats, "decision": decision(stats)})
    return {
        "unique_inputs_including_warmup": 4 * (PAIRS + 1),
        "timed_solves": 4 * PAIRS * len(CONDITIONS),
        "ratio": "public_ns / ck_ns per pair",
        "margin": MARGIN,
        "conditions": findings,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    folder = parser.parse_args().directory
    paths = [folder / f"run-{i}.json" for i in (1, 2)]
    result = check_archive(
        [json.loads(p.read_bytes()) for p in paths], folder / "freeze.json", folder / "validation.json"
    )
    result["archive_sha256"] = list(map(sha, paths))
    with (folder / "paired.json").open("x") as f:
        f.write(json.dumps(result, indent=2, allow_nan=False) + "\n")
