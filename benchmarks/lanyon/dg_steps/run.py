"""Verify Burgers DG step selection and benchmark complete matched solves."""

import argparse
from collections import Counter
import ctypes as ct
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys
import tempfile

import numpy as np

from build import DG, HERE, ROOT, STATS, baseline_records, build, require, sha
from numerics import CASES, PROVIDERS, RULES, addr, config_for, key, numerics, solution_stats


SEEDS = (47729, 83239)
CANDIDATES = tuple((rule, provider) for rule in range(len(RULES)) for provider in range(len(PROVIDERS)))
PROBLEMS = ((2, "sine_pre_shock", 128, False), (2, "sine_shocked", 128, False),
            (2, "pulse_shock_before_fan", 128, True), (2, "pulse_shock_after_fan", 128, True))


def label(rule, provider):
    return f"{RULES[rule]}_{PROVIDERS[provider]}"


def timing_stats(values):
    positive = [value for value in values if value > 0]
    return {"min": min(values), "median": statistics.median(values), "max": max(values),
            "samples": len(values), "zero_fraction": (len(values) - len(positive)) / len(values),
            "positive_fraction": len(positive) / len(values),
            "smallest_positive": min(positive) if positive else None,
            "positive_median": statistics.median(positive) if positive else None,
            "histogram": dict(sorted(Counter(values).items()))}


def calibrate(library, gate):
    numer, denom = ct.c_uint32(), ct.c_uint32()
    require(library.ck_dg_steps_timebase(ct.byref(numer), ct.byref(denom)) == 0, "Mach timebase query failed")
    status, stats = ct.c_int(), STATS()
    no_op = ct.cast(library.ck_dg_steps_noop, ct.c_void_p)
    config = config_for(PROBLEMS[0])
    adjacent, empty = [], []
    for j in range(4112):
        pair = library.ck_dg_steps_adjacent_ticks()
        elapsed = library.ck_dg_steps_ticks(no_op, 0, 0, config, None, None, ct.byref(stats), ct.byref(status))
        if j >= 16:
            adjacent.append(pair)
            empty.append(elapsed)
    pair = timing_stats(adjacent)
    interval = None if pair["smallest_positive"] is None else pair["smallest_positive"] * numer.value / denom.value
    valid = interval is not None and 0 < interval < 100 and status.value == 0
    gate(valid, "Mach positive calibration interval below 100 ns")
    return {"clock": "mach_absolute_time", "numerator": numer.value, "denominator": denom.value,
            "ns_per_tick": numer.value / denom.value, "smallest_positive_interval_ns": interval,
            "adjacent_read_ticks": pair, "empty_solve_wrapper_ticks": timing_stats(empty),
            "overhead_subtracted": False, "valid": valid}


def balanced_orderings():
    basic = (0, 1, 5, 2, 4, 3)
    sequences = [tuple((value + shift) % 6 for value in basic) for shift in range(6)]
    for position in range(6):
        require(sorted(sequence[position] for sequence in sequences) == list(range(6)),
                "Williams sequence position imbalance")
    pairs = Counter(pair for seq in sequences for pair in zip(seq, seq[1:]))
    require(len(pairs) == 30 and set(pairs.values()) == {1}, "Williams sequence adjacency imbalance")
    return sequences


def timed_pairs(row):
    pairs = {}
    for rule, rule_name in enumerate(RULES):
        record = row["rules"][rule_name]
        for name, status in record["cross_provider"].items():
            a, b = name.split("_over_")
            first, second = f"{rule_name}_{a}", f"{rule_name}_{b}"
            pairs[f"{first}_over_{second}"] = {"first": first, "second": second,
                                               "comparison": "same_rule_providers", **status}
    for p, name in enumerate(PROVIDERS):
        a = row["rules"]["smaller"]["providers"][name]
        b = row["rules"]["control"]["providers"][name]
        eligible = a["accuracy_eligible"] and b["accuracy_eligible"]
        details = {"comparison": "same_provider_rules", "eligible": eligible,
                   "first": label(1, p), "second": label(0, p),
                   "smaller_target_accuracy_pass": a["smaller_target_accuracy_pass"],
                   "complete": a["complete"] and b["complete"]}
        pairs[f"smaller_{name}_over_control_{name}"] = details
    return pairs


def measure(library, rows, expected, seed, gate):
    started = datetime.now(timezone.utc).isoformat()
    clock = calibrate(library, gate)
    record = {"seed": seed, "start_utc": started, "clock": clock, "problems": []}
    if not clock["valid"]:
        record.update(status="timer_resolution_failed", end_utc=datetime.now(timezone.utc).isoformat())
        return record
    rng = np.random.default_rng(seed)
    original = {key(row): row for row in rows}
    solve = ct.cast(library.ck_dg_steps_solve, ct.c_void_p)
    order = PROBLEMS if seed == SEEDS[0] else PROBLEMS[::-1]
    for problem in order:
        degree, name, cells, limited = problem
        cfg = config_for(problem)
        initial = DG["modal_projection"](CASES[name], cells, degree)
        output, warmup = np.empty_like(initial), np.ascontiguousarray(0.75 * initial)
        initial_digest, warmup_digest = sha(memoryview(initial)), sha(memoryview(warmup))
        require(initial_digest != warmup_digest, "Warm-up and measurement input must differ")
        work = original[problem]["rules"]
        pair_specs = timed_pairs(original[problem])
        warmed = {}
        for rule, provider in CANDIDATES:
            output.fill(np.nan)
            stats = STATS()
            status = library.ck_dg_steps_solve(rule, provider, cfg, addr(warmup), addr(output), ct.byref(stats))
            candidate = label(rule, provider)
            complete = status == 0 and stats.time == cfg.final_time and np.isfinite(output).all()
            gate(complete, f"{name} {candidate} distinct warm-up")
            warmed[candidate] = {"status": status, "complete": bool(complete), "output_sha256": sha(memoryview(output))}
        orders = balanced_orderings() * 2
        rng.shuffle(orders)
        blocks = []
        for idx, sequence in enumerate(orders, 1):
            observations = {}
            for slot in sequence:
                rule, provider = CANDIDATES[slot]
                candidate = label(rule, provider)
                stats, status = STATS(), ct.c_int()
                output.fill(np.nan)
                library.ck_dg_steps_touch(addr(initial), addr(output), initial.nbytes)
                ticks = library.ck_dg_steps_ticks(solve, rule, provider, cfg, addr(initial), addr(output),
                                                 ct.byref(stats), ct.byref(status))
                report = work[RULES[rule]]["providers"][PROVIDERS[provider]]
                observed = solution_stats(stats)
                valid = (ticks > 0 and status.value == report["status_code"] and
                         all(v == report[k] for k, v in observed.items()) and
                         output.tobytes() == expected[problem, rule, provider].tobytes())
                gate(valid, f"{name} block {idx} {candidate} full timed output and work")
                observations[candidate] = {"ticks": ticks, "elapsed_ns": ticks * clock["ns_per_tick"],
                                           "status": status.value, "validation_pass": bool(valid),
                                           "output_sha256": sha(memoryview(output)), **observed}
            gate(sha(memoryview(initial)) == initial_digest, f"{name} block {idx} input unchanged")
            ratios = {}
            for pair, spec in pair_specs.items():
                first, second = observations[spec["first"]], observations[spec["second"]]
                if spec["eligible"] and first["validation_pass"] and second["validation_pass"]:
                    ratios[pair] = first["ticks"] / second["ticks"]
            blocks.append({"order": [label(*CANDIDATES[slot]) for slot in sequence],
                           "candidates": observations, "eligible_paired_ratios": ratios})
        summaries = {candidate: timing_stats([block["candidates"][candidate]["elapsed_ns"] for block in blocks])
                     for candidate in (label(*which) for which in CANDIDATES)}
        record["problems"].append({"case": name, "degree": degree, "cells": cells, "limited": limited,
                                   "input_sha256": initial_digest, "warmup_sha256": warmup_digest, "warmup": warmed,
                                   "pairs": pair_specs, "elapsed_ns": summaries, "blocks": blocks})
        print(f"{name}: all 12 complete-solve blocks recorded", flush=True)
    record.update(status="complete", end_utc=datetime.now(timezone.utc).isoformat())
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--timing-seed", type=int, choices=SEEDS)
    args = parser.parse_args()
    require(sys.platform == "darwin" and platform.machine() == "arm64", "This experiment requires Apple arm64")
    compiler = os.environ.get("CC", "clang")
    original, synth, archived = baseline_records()
    gates = {}

    def gate(condition, name):
        require(name not in gates, f"Duplicate gate {name}")
        gates[name] = bool(condition)

    with tempfile.TemporaryDirectory(prefix="ck-dg-steps-") as folder:
        library, counted, build_info = build(Path(folder), args.source_dir, compiler, args.timing_seed == SEEDS[1])
        rows, expected, totals, references = numerics(library, counted, original, synth, gate)
        numerical_failures = [name for name, passed in gates.items() if not passed]
        print(f"Numerical checks before timing: {len(gates) - len(numerical_failures)}/{len(gates)}", flush=True)
        timing = measure(library, rows, expected, args.timing_seed, gate) if args.timing_seed is not None else None
    filenames = sorted([*HERE.glob("*.c"), *HERE.glob("*.h"), *HERE.glob("*.py"),
                        HERE / "PLAN.md", ROOT / "docs/DG-STEPS-PRD.md"])
    record = {"platform": platform.platform(), "numpy": np.__version__, "original_archives": archived,
              "compiler": subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
              "build": build_info, "sources": {str(p.relative_to(ROOT)): sha(p.read_bytes()) for p in filenames},
              "cases": rows, "sine_suite": totals, "stencils": references,
              "numerical_gate_failures": numerical_failures, "timing": timing, "gates": gates}
    args.output.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    failures = [name for name, passed in gates.items() if not passed]
    for name in failures:
        print(f"FAIL {name}", file=sys.stderr)
    print(f"{len(gates) - len(failures)}/{len(gates)} total checks passed")
    return bool(failures)


if __name__ == "__main__":
    raise SystemExit(main())
