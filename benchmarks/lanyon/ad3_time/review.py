#!/usr/bin/env python3
"""Replay the frozen AD3 preflight and pair complete-solve measurements."""

import argparse
from datetime import datetime
import json
from pathlib import Path
from statistics import median

import numpy as np

from run import (ANALYSIS, CASES, ERROR_TOL, PAIRS, PROVIDERS, SEEDS, build_commands, complete, digest, evidence,
                 freeze, independent_gate, load_module, preflight_conditions, protocol, read_accuracy, require,
                 require_fixture_runtime, sample, sha, write_archive)


def verify_clock(clock):
    def recompute(summary):
        ticks = []
        for key, count in summary["histogram"].items():
            value = int(key)
            require(str(value) == key and value >= 0 and type(count) is int and 0 < count <= 4096,
                    "Invalid calibration histogram")
            require(len(ticks) + count <= 4096, "Too many clock calibration readings")
            ticks.extend([value] * count)
        require(len(ticks) == 4096, "Wrong clock calibration sample count")
        actual = protocol.timing_stats(ticks)
        actual["histogram"] = {str(key): count for key, count in actual["histogram"].items()}
        require(summary == actual, "Clock histogram and statistics disagree")
        return actual["smallest_positive"]

    require(clock["clock"] == "mach_absolute_time" and clock["overhead_subtracted"] is False
            and clock["empty_solve_status"] == 0, "Wrong clock, overhead policy or empty-solve status")
    numer, denom = clock["numerator"], clock["denominator"]
    require(all(type(value) is int and 0 < value <= 0xffffffff for value in (numer, denom)), "Invalid Mach timebase")
    res = numer / denom
    adjacent = recompute(clock["adjacent_read_ticks"])
    recompute(clock["empty_solve_wrapper_ticks"])
    require(adjacent is not None and clock["ns_per_tick"] == res and 0 < res < 100
            and clock["smallest_positive_interval_ns"] == adjacent * res and 0 < adjacent * res < 100
            and clock["pass"] is True, "Invalid Mach clock resolution")


def read_report(path, seed, mode, manifest, manifest_sha):
    raw = path.read_bytes()
    report = json.loads(raw)
    require(report["mode"] == mode and report["seed"] == seed and report["evidence"] == evidence(manifest, manifest_sha),
            "Archive mode, seed or frozen evidence differs")
    host = report["host"]
    require(host["chip"] == "Apple M4 Max" and host["machine"] == "arm64" and host["calling_threads"] == 1,
            "Archive host or calling thread count differs")
    require(all(host[key] == manifest[key] for key in ("python_version", "numpy_version")), "Archived fixture runtime differs")
    build = report["build"]
    require(all(build[key] == manifest[key] for key in ("compiler", "flags", "public_diagnostic_flags", "pins"))
            and "clang version" in build["compiler"].splitlines()[0].lower(), "The build differed from the frozen configuration")
    commands, link_order = build_commands(seed, manifest["pins"])
    require(build["commands"] == commands and build["link_order"] == link_order, "Build commands or link order differ")
    verify_clock(report["clock"])
    return report, sha(raw)


def digest_valid(value):
    return isinstance(value, str) and len(value) == 64 and all(char in "0123456789abcdef" for char in value)


def verify_preflight(case, expected, fixture, accuracy):
    n, tensor, steps = expected
    config, initial, exact = sample(fixture, n, tensor, steps)
    norm = float(np.max(np.abs(initial)))
    require(case["tensor"] == tensor and case["config"] == config and case["input_sha256"] == digest(initial)
            and case["reference_sha256"] == digest(exact) and case["warmup_input_sha256"] == digest(0.75 * initial)
            and case["input_max_abs"] == norm and case["error_tolerance"] == ERROR_TOL * max(1., norm),
            "Frozen case, initial field, reference or threshold differs")
    require(all(set(case[key]) == set(PROVIDERS) for key in ("validation", "warmup"))
            and set(case["max_abs_pair_gap"]) == set(PAIRS), "Providers or comparisons changed")
    gates = preflight_conditions(case)
    require(gates["pass"] and case["preflight"] == gates, "Correctness or count gates failed")
    matched = independent_gate(case, accuracy)
    require(matched["pass"] and case["accuracy_gate"] == matched, "Output did not match the independent accuracy build")
    require(all(digest_valid(row["output_sha256"]) for key in ("validation", "warmup") for row in case[key].values()),
            "A preflight output digest is missing")


def verify_calls(case, clock, rng, check_only):
    if check_only:
        require(case["blocks"] == [], "Validation archive has timed blocks")
        return
    planned_orders = [list(order) for order in protocol.balanced_orders(tuple(PROVIDERS), rng)]
    require([block["order"] for block in case["blocks"]] == planned_orders, "Measured order or block count changed")
    for number, block in enumerate(case["blocks"], 1):
        require(number == block["number"] and list(block["calls"]) == planned_orders[number - 1], "Missing timed call")
        for provider, observed in block["calls"].items():
            expected = case["validation"][provider]
            require(complete(case["config"], provider, observed["status"], observed["work"])
                    and all(observed[key] == expected[key] for key in ("status", "work", "output_sha256", "input_after_sha256"))
                    and observed["valid"] is True, "Measured solve changed input, output, method or work")
            ticks = observed["ticks"]
            require(type(ticks) is int and ticks > 0 and observed["elapsed_ns"] == ticks * clock["ns_per_tick"],
                    "Measured Mach ticks or elapsed time are invalid")


def comparisons(first, second):
    pair_inputs = [{"seed": seed, "blocks": case["blocks"]} for seed, case in zip(SEEDS, (first, second))]
    result = {}
    for label, (control, contender) in PAIRS.items():
        data = protocol.compare_pairs(pair_inputs, control, contender, True)
        ratio = median(row["control_ticks"] / row["contender_ticks"] for row in data["pairs"])
        result[label] = {"control": control, "contender": contender, "median_paired_control_over_contender": ratio, **data}
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run1", type=Path)
    parser.add_argument("run2", type=Path)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    require(not args.output.exists(), f"Archive already exists: {args.output}")
    manifest, manifest_sha = freeze()
    require_fixture_runtime(manifest)
    accuracy = read_accuracy(manifest)
    mode = "validation" if args.check_only else "timing"
    (a, a_sha), (b, b_sha) = [read_report(path, seed, mode, manifest, manifest_sha)
                            for path, seed in zip((args.run1, args.run2), SEEDS)]
    require(a["process_id"] != b["process_id"] and a["host"] == b["host"], "Expected distinct processes on the same host")
    require(all(a["clock"][name] == b["clock"][name] for name in ("numerator", "denominator")), "Mach timebase changed")
    dates = [datetime.fromisoformat(run[key]) for run in (a, b) for key in ("started_utc", "finished_utc")]
    require(all(date.utcoffset() is not None for date in dates) and dates[0] < dates[1] <= dates[2] < dates[3],
            "Timing runs were not serial and disjoint")
    fixture = load_module("ck_ad3_fixture", ANALYSIS / "fixture.py").timing_fixture
    for archive, order in ((a, CASES), (b, CASES[::-1])):
        require(len(archive["cases"]) == len(order), "Wrong number of cases")
        rng = np.random.default_rng(archive["seed"])
        for case, expected in zip(archive["cases"], order):
            verify_preflight(case, expected, fixture, accuracy)
            verify_calls(case, archive["clock"], rng, args.check_only)
    rows = []
    for first, second, (n, tensor, steps) in zip(a["cases"], reversed(b["cases"]), CASES):
        require({key: value for key, value in first.items() if key != "blocks"}
                == {key: value for key, value in second.items() if key != "blocks"},
                "Link reversal changed a frozen case result")
        row = {"n": n, "tensor": tensor, "steps": steps, "preflight_verified": True}
        if not args.check_only:
            row["comparisons"] = comparisons(first, second)
            row["times_ns"] = [{provider: protocol.timing_stats([block["calls"][provider]["elapsed_ns"]
                                                                for block in case["blocks"]])
                               for provider in PROVIDERS} for case in (first, second)]
        rows.append(row)
    output = {"mode": mode, "seeds": SEEDS, "input_archives_sha256": [a_sha, b_sha], "host": a["host"],
              "source_evidence": a["evidence"], "review_sha256": sha(Path(__file__).read_bytes()),
              "all_preflight_checks_verified": True, "cases": rows}
    if not args.check_only:
        output["all_timed_calls_verified"] = True
        output["first_tested_fft_win"] = [{"n": n, "tensor": tensor,
                                            "steps": min((row["steps"] for row in rows if row["n"] == n
                                                          and row["tensor"] == tensor and row["comparisons"]["fft_vs_direct"]
                                                          ["decision"] == "contender faster"), default=None)}
                                           for n, tensor in dict.fromkeys((n, tensor) for n, tensor, _ in CASES)]
    write_archive(args.output, output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
