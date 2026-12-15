#!/usr/bin/env python3
"""Verify both timing archives and report paired complete-solve decisions."""

import argparse
from datetime import datetime
import json
from pathlib import Path

import numpy as np

from protocol import BLOCKS, SEEDS, balanced_orders, compare_pairs, require, timing_stats
from run import (BASE_LINK_ORDER, FINAL_TIME, GRID, PAIR_LABELS, PROBLEMS, PROVIDERS, ROOT, Config,
                 archive_check, build_sources, complete_work, evidence_digests, expected_counts,
                 frozen_manifest, gate_pair, sha)


def verify_clock(clock):
    def from_histogram(summary):
        histogram = summary["histogram"]
        result = []
        for key, count in histogram.items():
            ticks = int(key)
            require(ticks >= 0 and str(ticks) == key and type(count) is int and 0 < count <= 4096,
                    "Invalid calibration histogram")
            result.extend([ticks] * count)
        require(len(result) == 4096, "Inconsistent clock calibration sample count")
        computed = timing_stats(result)
        computed["histogram"] = {str(key): count for key, count in computed["histogram"].items()}
        require(computed == summary, "Calibration summaries do not match the samples")
        return computed["smallest_positive"]

    require(clock["clock"] == "mach_absolute_time" and clock["overhead_subtracted"] is False
            and clock["empty_solve_status"] == 0, "Wrong clock, overhead policy or empty solver status")
    numer, denom = clock["numerator"], clock["denominator"]
    require(all(type(value) is int and 0 < value <= 0xffffffff for value in (numer, denom)),
            "Invalid Mach timebase")
    ns_per_tick = numer / denom
    min_positive = from_histogram(clock["adjacent_read_ticks"])
    from_histogram(clock["empty_solve_wrapper_ticks"])
    require(min_positive is not None, "No positive adjacent clock reads")
    interval = min_positive * ns_per_tick
    require(clock["ns_per_tick"] == ns_per_tick and 0 < ns_per_tick < 100
            and clock["smallest_positive_interval_ns"] == interval and 0 < interval < 100
            and clock["pass"] is True, "Mach resolution does not meet the protocol")


def verify_build(build, seed, manifest):
    require(build["compiler"] == manifest["compiler"] and "clang version" in build["compiler"].lower()
            and build["flags"] == manifest["flags"] and build["public_diagnostic_flags"] == manifest["public_diagnostic_flags"],
            "Compiler or exact flags differ from the freeze")
    require(build["sources"] == build_sources(), "Archived source digests differ")
    require(build["common_callback_pointer_gate"] is True, "Common callback pointer gate failed")
    require(build["pins"] == manifest["pins"], "Pinned source and component eligibility differ from the freeze")

    reverse = seed == SEEDS[1]
    order = BASE_LINK_ORDER[::-1] if reverse else BASE_LINK_ORDER
    counted = [item for item in order if item != "clock.o"] + ["counter.o"]
    require(build["reverse_link_order"] is reverse and build["link_order"] == order
            and build["validation_only_link_order"] == counted, "Unexpected object order or instrumentation")
    commands = build["commands"]
    require(len(commands) == 9 and all(row[0] == commands[0][0] for row in commands), "Invalid archived build")
    timing = "benchmarks/lanyon/burgers2_time"
    probe = "benchmarks/lanyon/burgers2_probe"
    compile_sources = [("solver", "solver/burgers2.c", []), ("volume", "solver/burgers2_volume.c", []),
                       ("dispatch", f"{timing}/driver.c", []), ("clock", f"{timing}/timer.c", [])]
    for degree, pin in manifest["pins"].items():
        extra = [*manifest["public_diagnostic_flags"], f"-DCK_BURGERS2_PUBLIC_ORDER={degree}",
                 f'-DCK_BURGERS2_PIN="$BUILD/{pin["path"]}"']
        compile_sources.append((f"public_p{degree}", f"{probe}/public_adapter.c", extra))
    compile_sources.append(("counter", f"{timing}/counter.c", []))
    compile_commands = [row[1:] for row in commands if "-c" in row]
    require(compile_commands == [[*manifest["flags"], "-I", "solver", "-I", probe,
                                  *extra, "-c", source, "-o", f"$BUILD/{target}.o"]
                                 for target, source, extra in compile_sources], "Object compile flags or sources changed")
    links = [row[1:] for row in commands if "-dynamiclib" in row]
    require(links == [["-dynamiclib", "-fno-lto", *["$BUILD/" + obj for obj in objects], "-lm",
                       "-o", "$BUILD/" + name] for objects, name in
                      ((order, "burgers2_timing.dylib"), (counted, "burgers2_counted.dylib"))],
            "Measured or validation-only linked inputs differ from the plan")


def read_run(path, manifest, manifest_sha, mode):
    data = path.read_bytes()
    report = json.loads(data)
    require(report["mode"] == mode, f"Invalid run mode in {path}")
    require(report["host"]["chip"] == "Apple M4 Max" and report["host"]["calling_threads"] == 1
            and report["host"]["machine"] == "arm64", f"Wrong host or thread policy in {path}")
    require(report["evidence"] == evidence_digests(manifest, manifest_sha) and report["seed"] in SEEDS,
            "Run does not match the frozen evidence or seeds")
    verify_clock(report["clock"])
    verify_build(report["build"], report["seed"], manifest)
    return report, sha(data)


def labels(run):
    return [(case["degree"], case["name"]) for case in run["cases"]]


def digest_valid(digest):
    return isinstance(digest, str) and len(digest) == 64 and all(char in "0123456789abcdef" for char in digest)


def verify_case(case, clock, rng, study, pins, check_only):
    require((case["nx"], case["ny"], case["time"]) == (GRID, GRID, FINAL_TIME), "Wrong timed grid or final time")
    cfg = Config(GRID, GRID, case["degree"], FINAL_TIME)
    expected_providers = list(PROVIDERS) if pins[str(cfg.degree)]["adapted_faces_eligible"] else ["generated", "gauss"]
    providers = case["providers"]
    trials, counted, warm = case["validation"], case["counted_validation"], case["warmup"]
    require(providers == expected_providers and all(set(row) == set(providers) for row in (trials, counted, warm["providers"])),
            "Candidate list differs from provider data or public gates")
    initial = case["initial_sha256"]
    unchanged = initial == case["input_after_validation_sha256"]
    require(digest_valid(initial) and unchanged and case["input_unchanged"] is True, "Validation modified its input")
    require(set(case["pairs"]) == set(PAIR_LABELS), "Comparison set changed")
    volume_gap = case["pairs"]["generated_vs_gauss"]["max_abs_field_gap"]
    accuracy = archive_check(study, cfg.degree, case["name"])(initial, trials, volume_gap)
    require(case["accuracy"] == accuracy and accuracy["pass"], "Accuracy and archived fields do not match")
    require(digest_valid(warm["sha256"]) and warm["sha256"] != initial and warm["sha256"] == warm["input_after_sha256"]
            and warm["input_unchanged"] is True, "Warm-up input missing, changed or equals timed input")
    for label in providers:
        for row in (trials[label], warm["providers"][label], counted[label]["work"]):
            require(complete_work(cfg, row["status"], row) and digest_valid(row["sha256"]) and row["complete"] is True,
                    f"Incomplete validation or warm-up solve for {label}")
        require(counted[label]["counts"] == expected_counts(cfg, trials[label]) and counted[label]["work"] == trials[label]
                and counted[label]["pass"] is True, f"Counted callbacks or replay changed for {label}")
    for pair, (a, b) in PAIR_LABELS.items():
        recorded = case["pairs"][pair]
        if b in providers:
            expected = gate_pair(cfg, a, b, trials, counted, recorded["max_abs_field_gap"], accuracy["pass"], unchanged)
            require(recorded == expected and expected["eligible"], "Recorded pair or matched work failed its preflight")
        else:
            require(recorded == {"eligible": False, "available": False, "reason": "adapted public face component gate failed"},
                    "An unavailable public component was marked eligible")
    require(case["available_comparisons_pass"] is True, "An available preflight comparison failed")
    if check_only:
        require(case["blocks"] == [], "A validation-only archive contains timed blocks")
        return
    orders = [list(order) for order in balanced_orders(providers, rng)]
    require([block["order"] for block in case["blocks"]] == orders, "Timed order differs from the frozen seed")
    for number, block in enumerate(case["blocks"], 1):
        require(number == block["number"] and list(block["calls"]) == orders[number - 1], "Invalid timing block")
        for label, call in block["calls"].items():
            require(type(call["ticks"]) is int and call["ticks"] > 0
                    and call["elapsed_ns"] == call["ticks"] * clock["ns_per_tick"], "Invalid Mach interval")
            expected = trials[label]
            require(call["valid"] is True and call["input_after_sha256"] == initial
                    and complete_work(cfg, call["status"], call)
                    and all(call[key] == expected[key] for key in expected if key != "complete"),
                    f"Timed solve used different fields, work or bounds for {label}")


def decision(a, b, name, seed_a, seed_b):
    control, contender = PAIR_LABELS[name]
    if contender not in a["providers"]:
        return {"eligible": False, "decision": "unavailable", "reason": a["pairs"][name]["reason"]}
    pairing = {"control": control, "contender": contender,
               "pre_run_gates": [a["pairs"][name]["gates"], b["pairs"][name]["gates"]]}
    measured = compare_pairs(({"seed": seed_a, "blocks": a["blocks"]}, {"seed": seed_b, "blocks": b["blocks"]}),
                             control, contender, True)
    return {**pairing, **measured}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run1", type=Path)
    parser.add_argument("run2", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--check-only", action="store_true", help="review two validation-only archives")
    args = parser.parse_args()
    require(not args.output.exists(), f"Archive already exists: {args.output}")
    manifest, manifest_sha = frozen_manifest()
    study = json.loads((ROOT / manifest["accuracy"]).read_bytes())
    mode = "validation" if args.check_only else "timing"
    (a, sha_a), (b, sha_b) = (read_run(path, manifest, manifest_sha, mode) for path in (args.run1, args.run2))
    require((a["seed"], b["seed"]) == SEEDS and a["process_id"] != b["process_id"], "Expected distinct protocol processes")
    timestamps = [datetime.fromisoformat(run[mark]) for run in (a, b) for mark in ("started_utc", "finished_utc")]
    require(all(time.utcoffset() is not None for time in timestamps) and timestamps == sorted(timestamps)
            and timestamps[0] < timestamps[1] and timestamps[2] < timestamps[3],
            "Timing process intervals overlap or run in the wrong order")
    require(a["host"] == b["host"], "The timing host changed")
    require(all(a["clock"][key] == b["clock"][key] for key in ("numerator", "denominator")),
            "Mach timebase changed between runs")
    require(labels(a) == list(PROBLEMS) and labels(b) == list(PROBLEMS[::-1]), "Problem order did not reverse")
    for run in (a, b):
        rng = np.random.default_rng(run["seed"])
        for case in run["cases"]:
            verify_case(case, run["clock"], rng, study, manifest["pins"], args.check_only)
    cases = []
    for first, second in zip(a["cases"], reversed(b["cases"])):
        for key in ("initial_sha256", "validation", "providers", "counted_validation", "warmup", "pairs"):
            require(first[key] == second[key], f"Complete-solve preflight changed with link order: {key}")
        if args.check_only:
            cases.append({"degree": first["degree"], "name": first["name"], "preflight_verified": True})
            continue
        comparisons = {name: decision(first, second, name, a["seed"], b["seed"]) for name in PAIR_LABELS}
        times = [{name: timing_stats([block["calls"][name]["elapsed_ns"] for block in case["blocks"]])
                  for name in case["providers"]} for case in (first, second)]
        cases.append({"degree": first["degree"], "name": first["name"], "times_ns": times,
                      "timed_calls_verified": True, "comparisons": comparisons})
    report = {"mode": mode, "input_archives_sha256": [sha_a, sha_b], "host": a["host"], "source_evidence": a["evidence"],
              "review_sha256": sha(Path(__file__).read_bytes()),
              "seeds": SEEDS, "cases": cases, "all_preflight_checks_verified": True}
    if not args.check_only:
        report["all_timed_calls_verified"] = True
    with args.output.open("x") as output:
        output.write(json.dumps(report, indent=2, allow_nan=False) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
