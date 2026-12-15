"""Freeze an AD3 route choice from reviewed training pairs, then score held-out step counts."""
import argparse
import hashlib
import json
from fractions import Fraction
from itertools import product
from pathlib import Path
from statistics import median

TRAIN = (1, 4, 16, 64)
HOLDOUT = (2, 8, 32)
GROUPS = tuple(product((32, 64), ("iso", "full")))
SEEDS = {TRAIN: [42131, 85703], HOLDOUT: [51787, 93427]}
ROUTES = (("direct", "fft"), ("public_derived", "fft"), ("public_derived", "direct"))


def encode(data):
    return (json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def decision(pairs):
    for sign, result in ((1, "contender faster"), (-1, "control faster")):
        if all(sign * (a - b) > 2 and sign * (a - b) * 50 > max(a, b) for a, b in pairs):
            return result
    return "inconclusive"


def check_case(case, seeds):
    comparisons = case["comparisons"]
    require(case["preflight_verified"] is True and len(comparisons) == 3, "incomplete case")
    observations = {}
    for control, contender in ROUTES:
        comparison = comparisons[f"{contender}_vs_{control}"]
        require(comparison["eligible"] is True and comparison["control"] == control
                and comparison["contender"] == contender, "invalid comparison")
        rows = comparison["pairs"]
        require([(x["seed"], x["block"]) for x in rows] == list(product(seeds, range(1, 13))),
                "expected exactly 24 ordered pairs")
        times = []
        for row in rows:
            a, b = row["control_ticks"], row["contender_ticks"]
            require(all(type(t) is int and t > 0 for t in (a, b)), "invalid Mach ticks")
            for name, ticks in ((control, a), (contender, b)):
                key = row["seed"], row["block"], name
                require(observations.setdefault(key, ticks) == ticks, "inconsistent shared measurement")
            times.append((a, b))
        require(decision(times) == comparison["decision"], "decision disagrees with ticks")
        require(median(a / b for a, b in times) == comparison["median_paired_control_over_contender"],
                "ratio disagrees with ticks")
    return comparisons


def read_report(path, steps):
    raw = path.read_bytes()
    report = json.loads(raw)
    require(report["mode"] == "timing" and report["seeds"] == SEEDS[steps]
            and report["all_preflight_checks_verified"] is True and report["all_timed_calls_verified"] is True,
            "expected paired, verified timings for this split")
    rows = report["cases"]
    ids = [(r["n"], r["tensor"], r["steps"]) for r in rows]
    require(ids == [(n, t, k) for n, t in GROUPS for k in steps], "wrong or missing cases")
    return digest(raw), report["host"], {key: check_case(r, SEEDS[steps]) for key, r in zip(ids, rows)}


def predict(training_path):
    sha, host, results = read_report(training_path, TRAIN)
    thresholds = []
    for n, tensor in GROUPS:
        first = None
        for k in reversed(TRAIN):
            result = results[n, tensor, k]
            if any(result[name]["decision"] != "contender faster"
                   for name in ("fft_vs_direct", "fft_vs_public_derived")):
                break
            first = k
        thresholds.append({"n": n, "tensor": tensor, "fft_from": first})
    return {"training_sha256": sha, "selector_sha256": digest(Path(__file__).read_bytes()), "host": host,
            "thresholds": thresholds, "holdout_steps": list(HOLDOUT), "holdout_seeds": SEEDS[HOLDOUT]}


def score(training_path, selection_path, holdout_path):
    predicted = predict(training_path)
    frozen = selection_path.read_bytes()
    require(frozen == encode(predicted), "selection does not match training data and rule")
    sha, host, results = read_report(holdout_path, HOLDOUT)
    require(host == predicted["host"], "host changed")
    cases = []
    for rule in predicted["thresholds"]:
        n, tensor, threshold = rule["n"], rule["tensor"], rule["fft_from"]
        for k in HOLDOUT:
            fft = threshold is not None and k >= threshold
            comp = results[n, tensor, k]["fft_vs_direct"]
            ratios = [Fraction(x["contender_ticks"], x["control_ticks"]) for x in comp["pairs"]]
            # For even sample counts invert each pair before taking the median.
            relative = median(ratios if fft else [1 / r for r in ratios])
            loss = comp["decision"] == ("control faster" if fft else "contender faster")
            cases.append({"n": n, "tensor": tensor, "steps": k, "selected": "fft" if fft else "direct",
                          "decision": comp["decision"], "decisive_loss": loss,
                          "median_selected_over_other": float(relative),
                          "passed": not loss and relative <= Fraction(21, 20)})
    return {"selection_sha256": digest(frozen), "holdout_sha256": sha, "cases": cases,
            "recommend": all(case["passed"] for case in cases)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("training", type=Path)
    parser.add_argument("--selection", type=Path)
    parser.add_argument("--holdout", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if bool(args.selection) != bool(args.holdout):
        parser.error("supply both --selection and --holdout for scoring")
    result = score(args.training, args.selection, args.holdout) if args.holdout else predict(args.training)
    with args.output.open("xb") as stream:
        stream.write(encode(result))
