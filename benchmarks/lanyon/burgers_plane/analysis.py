"""Recompute paired 2D Burgers decisions from unfiltered observations."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import random
import re
from statistics import median

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
CONDITIONS = [(name, n, path) for n in (64, 128)
              for name, path in (("mixed", "guarded"), ("mixed", "raw"), ("patch", "guarded"))]
SEEDS = (8240519, 1391713)
MARGIN = 1.02
PAIRS = 24


def require(ok, label):
    if not ok:
        raise ValueError(label)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def schedule(run):
    """Separate variant ranges for all runs, conditions, warm-ups and timings."""
    rng = random.Random(SEEDS[run - 1])
    warm, pairs = [], []
    for index, (name, n, path) in enumerate(CONDITIONS):
        orders = ["ck", "public"] * (PAIRS // 2)
        rng.shuffle(orders)
        for k, first in enumerate(["ck" if (run + index) % 2 else "public", *orders]):
            offset = ((run - 1) * len(CONDITIONS) + index) * (PAIRS + 1) + k + 1
            item = dict(name=name, n=n, path=path, variant=(offset * 7919) % 65536, first=first)
            (pairs if k else warm).append(item)
    rng.shuffle(warm)
    rng.shuffle(pairs)
    return warm, pairs


def interval(groups, seed):
    rng = random.Random(seed)
    a, b = groups
    samples = sorted(median(rng.choices(a, k=len(a)) + rng.choices(b, k=len(b))) for _ in range(10000))
    return [samples[249], samples[9750]]


def summarize(rows, seed):
    def ratio(row):
        return row["public"]["ns"] / row["ck"]["ns"]
    groups = [[ratio(row) for row in rows if row["first"] == first] for first in ("ck", "public")]
    require([len(group) for group in groups] == [PAIRS // 2] * 2, "unbalanced pair order")
    return dict(ck_ns=median(r["ck"]["ns"] for r in rows), public_ns=median(r["public"]["ns"] for r in rows),
                paired_median=median(map(ratio, rows)), ck_first=median(groups[0]), public_first=median(groups[1]),
                interval_95=interval(groups, seed), max_gap=max(r["preflight"]["max_gap"] for r in rows))


def decision(stats):
    require(len(stats) == 2, "two independent runs required")
    points = [v for s in stats for v in (*s["interval_95"], s["ck_first"], s["public_first"])]
    if min(points) > MARGIN:
        return "CK faster"
    if max(points) < 1 / MARGIN:
        return "Public faster"
    if min(points) >= 1 / MARGIN and max(points) <= MARGIN:
        return "Match"
    return "Inconclusive"


def check_digest(value):
    require(re.fullmatch("[0-9a-f]{64}", value), "invalid SHA-256")


def validate(report, run, seen):
    require(report["run"] == run and report["seed"] == SEEDS[run - 1], "unexpected run")
    require(report["complete"] and report["correctness_passed"], "incomplete correctness or timing run")
    check_digest(report["binary_sha256"])
    check_digest(report["freeze_sha256"])
    require(report["binary_sha256"] == report["build"]["library_sha256"], "unbound library")
    require(all(report["sources"].get(path) == digest
                for path, digest in report["build"]["sources_sha256"].items()), "unbound source")
    require(len(report["disassembly"]) == 3, "missing stage")
    for stage in report["disassembly"].values():
        require(stage["instructions"] > 50 and stage["calls"] == [], "unexpected stage calls")
    for path, digest in report["sources"].items():
        require(sha(ROOT / path) == digest, f"source change in {path}")
    for section, entries in zip(("warm", "pairs"), schedule(run)):
        require(len(report[section]) == len(entries), "missing or extra pair")
        for row, expected in zip(report[section], entries):
            require(all(row[k] == v for k, v in expected.items()), "pair assignment differs")
            check_digest(row["input_sha256"])
            require(row["input_sha256"] not in seen, "reused initial field")
            seen.add(row["input_sha256"])
            steps = math.ceil(2 * row["n"] / 3)
            check = row["preflight"]
            require(row["input_sha256"] == check["initial_sha256"] and check["steps"] == steps
                    and check["rhs_evaluations"] == 2 * steps and check["observed_frames"] == steps + 1,
                    "unverified fixture or steps")
            require(0 <= check["max_gap"] <= 1e-10, "field mismatch")
            if row["path"] == "raw":
                require(row["name"] == "mixed" and 0 < check["minimum_trace"] <= 1, "raw zero risk")
            for key in ("ck", "public"):
                result = row[key]
                require(result["status"] == 0 and result["steps"] == steps and result["rhs_evaluations"] == 2 * steps,
                        "incorrect work")
                require(result["input_sha256"] == row["input_sha256"], "input changed")
                check_digest(result["output_sha256"])
                require(result["output_sha256"] == check[key + "_sha256"], "unverified final field")
                require(result["boundary_mass"] == 0 and abs(result["time"] - 0.1) < 1e-14, "time or mass")
                require(type(result["ns"]) is int and result["ns"] > 0, "invalid time")


def check_archive(reports, freeze, validation):
    manifest = json.loads(freeze.read_bytes())
    require(manifest["validation_sha256"] == sha(validation), "unbound validation")
    inputs = manifest.pop("inputs")
    require(len(inputs) == 2 * len(CONDITIONS) * (PAIRS + 1), "preflight count changed")
    for report in reports:
        require(report["freeze_sha256"] == sha(freeze), "changed freeze")
        require(all(report[k] == v for k, v in manifest.items()), "changed campaign metadata")
        for row in report["warm"] + report["pairs"]:
            evidence = inputs[str(row["variant"])]
            require(evidence == {k: row[k] for k in ("input_sha256", "preflight")}, "preflight mismatch")
    return review(reports)


def review(reports):
    require(len(reports) == 2, "missing process")
    seen = set()
    for run, report in enumerate(reports, 1):
        validate(report, run, seen)
    for key in ("sources", "host", "disassembly", "binary_sha256", "freeze_sha256", "validation_sha256", "build"):
        require(reports[0][key] == reports[1][key], f"inconsistent {key}")
    findings = []
    for i, (name, n, path) in enumerate(CONDITIONS):
        stats = []
        for report in reports:
            rows = [r for r in report["pairs"] if (r["name"], r["n"], r["path"]) == (name, n, path)]
            stats.append(summarize(rows, report["seed"] + i))
        findings.append(dict(name=name, n=n, path=path, runs=stats, decision=decision(stats)))
    return {"unique_inputs_including_warmup": len(seen), "timed_solves": 4 * PAIRS * len(CONDITIONS),
            "ratio": "public_ns / ck_ns per pair", "margin": MARGIN, "conditions": findings}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reports", type=Path, nargs=2)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    base = args.reports[0].parent
    result = check_archive([json.loads(p.read_text()) for p in args.reports],
                           base / "freeze.json", base / "validation.json")
    result["archive_sha256"] = [sha(p) for p in args.reports]
    with args.out.open("x") as f:
        f.write(json.dumps(result, indent=2, allow_nan=False) + "\n")
