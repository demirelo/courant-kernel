"""Check two volume timing captures and apply the frozen direction rule."""

import argparse
from collections import Counter
import itertools
import json
from pathlib import Path


CANDIDATES = ("synthesized", "native_gauss", "public_gauss")
PAIRS = tuple(itertools.combinations(CANDIDATES, 2))


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def inspect(report):
    require(all(report["gates"].values()), "Timing capture has failed checks")
    conditions = {}
    for group in report["timing"]["conditions"]:
        key = group["degree"], group["condition"]
        trials = group["sets"]
        require(key not in conditions and len(trials) == 12, f"Incorrect set count for {key}")
        counts = Counter(tuple(trial["order"]) for trial in trials)
        require(counts == Counter({order: 2 for order in itertools.permutations(CANDIDATES)}),
                f"Orders were not balanced for {key}")
        inputs = {trial["input_sha256"] for trial in trials}
        require(len(inputs) == 12 and group["warmup_sha256"] not in inputs,
                f"Timed and warm-up inputs overlap in {key}")
        require(all(value["pass"] for value in group["warmup"].values()), f"Warm-up failed for {key}")
        for trial in trials:
            for name in CANDIDATES:
                result = trial["candidates"][name]
                require(result["pass"] and result["ns"] > 0 and
                        result["ns_per_cell"] == result["ns"] / group["cells"],
                        f"Invalid timing or output for {key}, {name}")
        conditions[key] = group
    require(set(conditions) == set(itertools.product((1, 2), ("cache_resident", "512MiB_sweep"))),
            "Missing degree or cache condition")
    return conditions


def compare(first, second):
    require(first["timing"]["seed"] != second["timing"]["seed"], "Independent runs must have distinct seeds")
    require(first["sources"] == second["sources"] and first["build"] == second["build"],
            "Source files or build settings changed between runs")
    before, after = inspect(first), inspect(second)
    report = []
    for (degree, condition), a in before.items():
        b = after[degree, condition]
        require(a["cells"] == b["cells"] and a["stride_bytes"] == b["stride_bytes"],
                "The runs used different batch layouts")
        inputs = [{trial["input_sha256"] for trial in record["sets"]} | {record["warmup_sha256"]}
                  for record in (a, b)]
        require(inputs[0].isdisjoint(inputs[1]), "Input batches repeat across the captures")
        decisions = {}
        for left, right in PAIRS:
            pair = f"{left}_over_{right}"
            ratios = []
            for run in (a, b):
                for trial in run["sets"]:
                    values = trial["candidates"]
                    computed = values[left]["ns"] / values[right]["ns"]
                    require(trial["paired_time_ratios"][pair] == computed, f"Wrong recorded time ratio for {pair}")
                    ratios.append(computed)
            low, high = min(ratios), max(ratios)
            winner = left if high < 1 else right if low > 1 else "inconclusive"
            decisions[pair] = {"all_sets_min": low, "all_sets_max": high, "lower_time": winner}
        report.append({"degree": degree, "condition": condition, "decisions": decisions,
                       "run_1_ns_per_cell": a["ns_per_cell"], "run_2_ns_per_cell": b["ns_per_cell"]})
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run1", type=Path)
    parser.add_argument("run2", type=Path)
    args = parser.parse_args()
    reports = [json.loads(p.read_text(encoding="utf-8")) for p in (args.run1, args.run2)]
    print(json.dumps(compare(*reports), indent=2))


if __name__ == "__main__":
    main()
