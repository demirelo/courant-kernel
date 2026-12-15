"""Check the raw captures and apply the two-tick decision rule across four runs."""

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import runpy


HERE = Path(__file__).resolve().parent
BASE = runpy.run_path(str(HERE.parent / "review_runs.py"))
REQUIRE = BASE["require"]


def run_info(report, original):
    timing = report["timing"]
    if original:
        REQUIRE(timing["timer"] == "clock_gettime(CLOCK_MONOTONIC)", "Wrong original timer")
        return {"seed": timing["seed"], "ns_for_tie_tick": 1000}
    REQUIRE(timing["timer"] == "mach_absolute_time" and timing["status"] == "complete", "Wrong replication timer")
    calibration = timing["calibration"]["consecutive_clock_reads_in_ticks"]
    interval = timing["smallest_positive_measured_interval_ns"]
    numerator, denominator = timing["timebase"]["numerator"], timing["timebase"]["denominator"]
    REQUIRE(0 < interval < 100 and interval == calibration["positive_min"] * (numerator / denominator),
            "Replication timer failed calibration")
    REQUIRE(not timing["calibration"]["overhead_subtracted"], "Unexpected correction to measured time")
    for group in timing["conditions"]:
        for trial in group["sets"]:
            for result in trial["candidates"].values():
                REQUIRE(result["raw_ticks"] * numerator // denominator == result["ns"],
                        "Raw ticks and reported nanoseconds disagree")
    tie_tick = math.ceil(max(interval, numerator / denominator))
    return {"seed": timing["seed"], "ns_for_tie_tick": tie_tick, "interval_ns": interval}


def compare(reports):
    REQUIRE([row["timing"]["seed"] for row in reports[2:]] == [93247, 172817], "Unexpected replication seeds")
    original_rule = BASE["compare"](*reports[:2])
    replication_rule = BASE["compare"](*reports[2:])
    run_specs = [run_info(report, i < 2) for i, report in enumerate(reports)]
    captures = [BASE["inspect"](report) for report in reports]
    for report in reports[2:]:
        old = reports[0]
        REQUIRE(all(report["sources"][path] == digest for path, digest in old["sources"].items()),
                "The replication changed a shared input file")
        for key in ("pins", "flags", "assembly"):
            REQUIRE(report["build"][key] == old["build"][key], f"The replication changed the build {key}")
    combined = []
    for degree, condition in captures[0]:
        runs = [capture[degree, condition] for capture in captures]
        REQUIRE(all(row["cells"] == runs[0]["cells"] and row["stride_bytes"] == runs[0]["stride_bytes"]
                    for row in runs), "Combined runs used different workloads")
        digests = [trial["input_sha256"] for run in runs for trial in run["sets"]]
        REQUIRE(len(digests) == len(set(digests)) == 48, "Combined runs must have 48 distinct timed inputs")
        comparisons = {}
        for left, right in BASE["PAIRS"]:
            counts = Counter()
            by_run = []
            pair = f"{left}_over_{right}"
            for run, info in zip(runs, run_specs, strict=True):
                signs = Counter()
                for case in run["sets"]:
                    values = case["candidates"]
                    diff = values[left]["ns"] - values[right]["ns"]
                    direction = "tie" if abs(diff) <= 2 * info["ns_for_tie_tick"] else left if diff < 0 else right
                    signs[direction] += 1
                by_run.append({"seed": info["seed"], "counts": dict(signs)})
                counts.update(signs)
            winner = left if counts[left] == 48 else right if counts[right] == 48 else "inconclusive"
            comparisons[pair] = {"lower_time": winner, "counts": dict(counts), "by_run": by_run}
        combined.append({"degree": degree, "condition": condition, "comparisons": comparisons})
    return {"run_resolutions": run_specs, "original_strict_rule": original_rule,
            "replication_strict_rule": replication_rule, "combined_two_tick_rule": combined}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("captures", type=Path, nargs=4, metavar="CAPTURE")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    data = [json.loads(path.read_text(encoding="utf-8")) for path in args.captures]
    rendered = json.dumps(compare(data), indent=2) + "\n"
    if args.output is None:
        print(rendered, end="")
    else:
        args.output.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
    main()
