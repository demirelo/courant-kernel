"""Replay every frozen viscous-line input, work record, solver selection and paired decision."""

import argparse
import json
import math
from pathlib import Path

from audit import check_validation
from machine import ENTRY_POINTS, check_machine
from protocol import (
    BACKGROUNDS,
    CONDITIONS,
    PAIRS,
    PINS,
    ROOT,
    SEEDS,
    case_id,
    check_digest,
    estimates,
    parameters,
    require,
    schedule,
    sha,
)


def check_evidence(proof, row):
    n, j, path = row["n"], row["variant"], row["path"]
    expected = parameters(n, BACKGROUNDS[row["name"]])
    require(path in PINS and (row["name"], n, path) in CONDITIONS, "unknown comparison")
    require(j in (*range(PAIRS), 25), "invalid translation")
    expected.update(
        name=row["name"],
        provider=path,
        variant=j,
        shift=j,
        b=BACKGROUNDS[row["name"]],
        time=expected["dt"] * expected["steps"],
        rhs_evaluations=2 * expected["steps"],
        observed_frames=1 + 3 * expected["steps"],
    )
    require(all(proof[k] == v for k, v in expected.items()), "preflight parameter mismatch")
    for key in ("generated", "public"):
        require(0 < proof[f"{key}_min_signed_cell"] <= 0.75, "nonpositive face speed bound")
        require(0 <= proof[f"{key}_max_reference_field_gap"] <= 1e-11, "flux reference mismatch")
        require(0 <= proof[f"max_{key}_translation_gap"] <= 1e-11, "translation gap")
        for diagnostic, tolerance in [("mean_drift", 1e-12), ("range_excess", 1e-11), ("tv_growth", 1e-11)]:
            require(0 <= proof[f"{key}_max_{diagnostic}"] <= tolerance, "physical invariant")
    check_digest(proof["initial_sha256"])
    for method in ("ck", "public"):
        for prefix in ("", "baseline_", "undo_"):
            check_digest(proof[prefix + method + "_sha256"])
        if j == 0:
            require(proof[method + "_sha256"] == proof["baseline_" + method + "_sha256"], "wrong baseline")
        if proof["max_" + ("generated" if method == "ck" else "public") + "_translation_gap"] == 0:
            require(
                proof["baseline_" + method + "_sha256"] == proof["undo_" + method + "_sha256"],
                "translation bits disagree",
            )
    require(0 <= proof["max_gap"] <= 1e-11, "public vs generated field")


def check_inputs(inputs, baselines):
    trials = {}
    require(len(inputs) == len(CONDITIONS) * (PAIRS + 1), "missing or extra preflight")
    for section in schedule(1):
        for row in section:
            proof = inputs[case_id(row)]
            check_evidence(proof, row)
            key = (row["name"], row["n"], row["variant"])
            pair = (proof["initial_sha256"], proof["ck_sha256"])
            require(trials.setdefault(key, pair) == pair, "input or CK result differs between public sources")
            base = baselines[key[:2]]
            for label, method in [("ck", "generated"), ("public", row["path"])]:
                require(
                    base[method]["final_sha256"] == proof["baseline_" + label + "_sha256"], "accuracy linkage"
                )
                if key[2] == 0:
                    require(base[method]["initial_sha256"] == pair[0], "initial hash")
    require(len({a for a, b in trials.values()}) == len(trials) == 4 * (PAIRS + 1), "repeated shifts")


def check_freeze(folder, manifest):
    build = manifest["build"]
    require(manifest["binary_sha256"] == build["library_sha256"], "binary changed")
    check_digest(manifest["binary_sha256"])
    require(manifest["correctness_passed"] is True, "failed accuracy")
    for key, digest in PINS.items():
        pin = build["public_pins"][key.split("_")[0]]
        require(pin["git_blob_sha1"] == digest, "wrong viscosity source")
    require(all(manifest["sources"].get(k) == v for k, v in build["sources_sha256"].items()), "unbound build")
    for path, digest in manifest["sources"].items():
        require(sha(ROOT / path) == digest, "changed source " + path)
    for k, name in (("validation", "validation.json"), ("counts", "counts.json"), ("assembly", "stages.s")):
        require(manifest[k + "_sha256"] == sha(folder / name), "changed " + name)
    check_machine(folder, manifest)
    baselines = check_validation(json.loads((folder / "validation.json").read_bytes()))
    check_inputs(manifest["inputs"], baselines)


def check_result(result, method, proof):
    label = "ck" if method == "generated" else "public"
    expected = parameters(proof["n"], proof["b"])
    require(type(result["ns"]) is int and result["ns"] > 0, "invalid elapsed time")
    require(
        result["symbol"] == ENTRY_POINTS[method] and result["config"] == expected, "unexpected entry or config"
    )
    require(
        result["status"] == 0
        and result["steps"] == expected["steps"]
        and result["rhs_evaluations"] == 2 * expected["steps"],
        "wrong work",
    )
    require(
        result["time"] == expected["steps"] * expected["dt"] and result["boundary_mass"] == 0,
        "time or boundary",
    )
    require(
        result["input_sha256"] == proof["initial_sha256"]
        and result["output_sha256"] == proof[label + "_sha256"],
        "input mutation or wrong solution",
    )


def validate(report, run, manifest, freeze_hash):
    require(report["run"] == run and report["seed"] == SEEDS[run - 1], "wrong run")
    require(
        report["freeze_sha256"] == freeze_hash and report["binary_sha256"] == manifest["binary_sha256"],
        "wrong image",
    )
    require(
        report["host"] == manifest["host"] and report["complete"] is True, "changed host or incomplete process"
    )
    for k in ("load_before", "load_after"):
        require(len(report[k]) == 3 and all(math.isfinite(x) and x >= 0 for x in report[k]), "missing load")
    for section, expected in zip(("warm", "pairs"), schedule(run), strict=True):
        require(len(report[section]) == len(expected), "pair count")
        for row, spec in zip(report[section], expected, strict=True):
            require(all(row[k] == v for k, v in spec.items()), "schedule differs")
            proof = manifest["inputs"][case_id(row)]
            require(row["preflight"] == proof, "changed witness")
            check_result(row["ck"], "generated", proof)
            check_result(row["public"], row["path"], proof)


def check_archive(folder):
    freeze = folder / "freeze.json"
    manifest = json.loads(freeze.read_bytes())
    check_freeze(folder, manifest)
    paths = [folder / f"run-{i}.json" for i in (1, 2)]
    reports = [json.loads(p.read_bytes()) for p in paths]
    for i, report in enumerate(reports, 1):
        validate(report, i, manifest, sha(freeze))
    return {**estimates(reports), "archive_sha256": [sha(p) for p in paths]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    folder = parser.parse_args().directory
    result = check_archive(folder)
    with (folder / "paired.json").open("x") as f:
        f.write(json.dumps(result, indent=2, allow_nan=False) + "\n")
