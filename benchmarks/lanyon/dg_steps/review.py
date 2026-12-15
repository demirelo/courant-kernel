"""Replay the balanced timing audit and the two-tick, two-percent decision rule."""

import argparse
from collections import Counter
import json
from pathlib import Path
import statistics


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def check_problem(problem):
    blocks, name = problem["blocks"], problem["case"]
    labels = set(problem["warmup"])
    require(len(blocks) == 12 and len(labels) == 6 and
            all(len(b["order"]) == 6 and set(b["order"]) == labels for b in blocks), f"Wrong blocks for {name}")
    for position in range(6):
        require(Counter(b["order"][position] for b in blocks) == Counter({x: 2 for x in labels}),
                f"Unbalanced positions for {name}")
    neighbors = Counter(neighbor for b in blocks for neighbor in zip(b["order"], b["order"][1:]))
    require(len(neighbors) == 30 and set(neighbors.values()) == {2}, f"Unbalanced neighbors for {name}")
    require(problem["input_sha256"] != problem["warmup_sha256"], f"Warm-up input repeats for {name}")
    for block in blocks:
        for pair, spec in problem["pairs"].items():
            a, b = [block["candidates"][spec[name]] for name in ("first", "second")]
            value = block["eligible_paired_ratios"].get(pair)
            eligible = spec["eligible"] and a["validation_pass"] and b["validation_pass"]
            require((value == a["ticks"] / b["ticks"]) if eligible else value is None,
                    f"Unexpected pair ratio for {name} and {pair}")


def compare(records):
    first, second = records
    require(first["sources"] == second["sources"] and first["original_archives"] == second["original_archives"],
            "Source files or original archives changed between runs")
    for name in ("driver_audit", "flags", "public_pins"):
        require(first["build"][name] == second["build"][name], f"Build {name} changed between runs")
    for name in ("timed", "counted"):
        require(first["build"]["linked_objects"][name][::-1] == second["build"]["linked_objects"][name],
                f"Process 2 {name} link order must reverse process 1")
    timing = [r["timing"] for r in records]
    require([r["seed"] for r in timing] == [47729, 83239], "Wrong independent timing seeds")
    for run in timing:
        require(run["status"] == "complete" and run["clock"]["valid"] and
                run["clock"]["smallest_positive_interval_ns"] < 100 and not run["clock"]["overhead_subtracted"],
                "Timing run failed the clock or completeness check")
        for problem in run["problems"]:
            check_problem(problem)
    a, b = [{p["case"]: p for p in run["problems"]} for run in timing]
    require(len(a) == 4 and list(a)[::-1] == list(b), "Process 2 must reverse all four problem orders")
    compared = []
    for name, p in a.items():
        q = b[name]
        for property_name in ("degree", "cells", "limited", "input_sha256", "warmup_sha256", "pairs"):
            require(p[property_name] == q[property_name], f"{name} {property_name} changed between processes")
        relations = {}
        for pair, spec in p["pairs"].items():
            if not spec["eligible"]:
                relations[pair] = {"decision": "descriptive_only", "eligibility": spec}
                continue
            readings = []
            counts = Counter()
            for problem, run in zip((p, q), timing, strict=True):
                for idx, block in enumerate(problem["blocks"], 1):
                    values = block["candidates"]
                    left, right = values[spec["first"]]["ticks"], values[spec["second"]]["ticks"]
                    close = abs(left - right) <= 2 or 100 * abs(left - right) <= 2 * max(left, right)
                    if not values[spec["first"]]["validation_pass"] or not values[spec["second"]]["validation_pass"]:
                        direction = "invalid_output"
                    elif close:
                        direction = "tie"
                    else:
                        direction = spec["first"] if left < right else spec["second"]
                    counts[direction] += 1
                    readings.append({"seed": run["seed"], "block": idx, "first_ticks": left, "second_ticks": right,
                                     "ratio": block["eligible_paired_ratios"].get(pair), "direction": direction})
            require(len(readings) == 24, f"Wrong pair count for {name} and {pair}")
            ratios = [row["ratio"] for row in readings if row["ratio"] is not None]
            decision = next((k for k in (spec["first"], spec["second"]) if counts[k] == 24), "inconclusive")
            relations[pair] = {"decision": decision, "eligibility": spec, "direction_counts": dict(counts),
                               "ratio_range": [min(ratios), max(ratios)] if ratios else None,
                               "ratio_median": statistics.median(ratios) if ratios else None, "pairs": readings}
        compared.append({"case": name, "comparisons": relations, "run_1_elapsed_ns": p["elapsed_ns"],
                         "run_2_elapsed_ns": q["elapsed_ns"]})
    return {"numeric_gate_failures": first["numerical_gate_failures"], "margins": {"ticks": 2, "relative": 0.02},
            "cases": compared}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run1", type=Path)
    parser.add_argument("run2", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    rows = [json.loads(path.read_text(encoding="utf-8")) for path in (args.run1, args.run2)]
    data = json.dumps(compare(rows), indent=2) + "\n"
    if args.output is None:
        print(data, end="")
    else:
        args.output.write_text(data, encoding="utf-8")


if __name__ == "__main__":
    main()
