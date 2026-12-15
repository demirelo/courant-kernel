"""Measure the exact vector search and its optimized implementation in matched batches."""

import argparse
from collections import Counter
from functools import partial
import gc
import hashlib
import json
import os
from pathlib import Path
import platform
import random
import re
from statistics import median
import subprocess
import sys
import threading
import time


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
VECTOR = HERE.parent / "vector_lf"
SEEDS = (2026121501, 2026121502)
MODES = ("normal", "stress")
ORDERS = {"AB": ("oracle", "optimized"), "BA": ("optimized", "oracle")}
FACES = 288
TRIALS = 12
BOOTSTRAPS = 20_000
NORMAL_RATIO = 1.20
STRESS_RATIO = 1.35
SHA256 = re.compile(r"[0-9a-f]{64}")
SOURCES = (
    "docs/VECTOR-FAST-PRD.md",
    "benchmarks/lanyon/upstream.json",
    "benchmarks/lanyon/inventory.py",
    "benchmarks/lanyon/flux_audit/models.py",
    "benchmarks/lanyon/flux_audit/native.py",
    "benchmarks/lanyon/flux_audit/rational.py",
    "benchmarks/lanyon/flux_audit/subset.py",
    "benchmarks/lanyon/lf_audit/native_lf.py",
    *(f"benchmarks/lanyon/vector_lf/{name}.py" for name in (
        "checks", "controls", "faces", "field", "gas", "replay", "synthesis", "vector_run", "vector_step",
    )),
    *(f"benchmarks/lanyon/vector_fast/{name}.py" for name in ("fast", "inputs", "measure")),
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_batches(batches):
    batches = list(batches)
    schedule = [(mode, index) for mode in MODES for index in range(TRIALS + 1)]
    require(len(batches) == len(schedule), "Expected one warm-up and 12 trials in each mode")
    hashes = set()
    orders = {mode: Counter() for mode in MODES}
    for batch, slot in zip(batches, schedule, strict=True):
        require(set(batch) == {"mode", "index", "order", "sha256", "faces"}, "Unexpected batch fields")
        require(type(batch["index"]) is int and (batch["mode"], batch["index"]) == slot,
                "Batch does not follow mode and trial order")
        order, digest, faces = (batch[key] for key in ("order", "sha256", "faces"))
        require(order in ORDERS, f"{slot} has invalid method order")
        require(isinstance(digest, str) and SHA256.fullmatch(digest) and digest not in hashes,
                f"{slot} has a repeated or invalid input hash")
        require(isinstance(faces, tuple) and len(faces) == FACES, f"{slot} needs exactly {FACES} faces")
        counts = Counter()
        identities = set()
        for face in faces:
            require(isinstance(face, tuple) and len(face) == 6, f"{slot} needs six arguments per face")
            model, axis, left, right, flux_left, flux_right = face
            require(axis in model.axes, f"{slot} has a face in an undeclared direction")
            require(all(isinstance(group, dict) and all(type(value) is float for value in group.values())
                        for group in (left, right, flux_left, flux_right)),
                    f"{slot} face data must be binary64 dictionaries")
            direction = model.prefix, axis
            counts[direction] += 1
            identities.add((direction, tuple(sorted(left.items())), tuple(sorted(right.items()))))
        require(len(identities) == FACES and len(counts) == 72 and all(count == 4 for count in counts.values()),
                f"{slot} needs four distinct faces in each of 72 directions")
        hashes.add(digest)
        mode, index = slot
        if index != 0:
            orders[mode][order] += 1
    require(all(count == {"AB": 6, "BA": 6} for count in orders.values()),
            "Measured method order is unbalanced")
    return batches


def _error(kind, exc, **details):
    return {"kind": kind, "type": type(exc).__name__, "message": str(exc), **details}


def _timed(function, faces, clock):
    start = clock()
    outputs = []
    failure = None
    try:
        for face in faces:
            outputs.append(function(*face))
    except (Exception, KeyboardInterrupt) as exc:
        failure = exc
    end = clock()
    return outputs, end - start, failure


def _stats(outputs, stress, errors):
    histogram = {str(step): 0 for step in range(5)}
    fallback_count = predicate_calls = count = 0
    for index, output in enumerate(outputs):
        try:
            require(isinstance(output, tuple) and len(output) == 3, "Optimized result does not contain telemetry")
            stats = output[2]
            require(isinstance(stats, dict) and set(stats) == {"fallback", "steps", "predicates"},
                    "Unexpected telemetry fields")
            fallback, steps, predicates = (stats[key] for key in ("fallback", "steps", "predicates"))
            require(type(fallback) is bool and type(steps) is int and 0 <= steps <= 4
                    and type(predicates) is int and predicates >= 0, "Invalid fallback, step or predicate telemetry")
            fallback_count += fallback
            histogram[str(steps)] += 1
            predicate_calls += predicates
            count += 1
            require(not stress or (fallback and steps == 4), "Stress call did not take four adjustments and fall back")
        except Exception as exc:
            errors.append(_error("telemetry", exc, face=index))
    return {"count": count, "fallback_count": fallback_count, "neighbor_steps": histogram,
            "endpoint_predicate_calls": predicate_calls}


def trial(batch, oracle, optimized, compare, *, clock=time.perf_counter_ns):
    """Run the matched timed paths and check all paired results outside the timers."""
    faces = batch["faces"]
    record = {key: batch[key] for key in ("mode", "index", "order", "sha256")}
    record.update(face_count=len(faces), timings={}, errors=[])
    functions = {"oracle": oracle, "optimized": optimized}
    results = {key: [] for key in functions}
    record["interrupted"] = False
    for method in ORDERS[batch["order"]]:
        outputs, elapsed, failure = _timed(functions[method], faces, clock)
        results[method] = outputs
        record["timings"][method] = {"ns": elapsed, "completed_faces": len(outputs)}
        if elapsed <= 0:
            record["errors"].append(_error("clock", ValueError("Nonpositive duration"), method=method))
        if failure is not None:
            record["errors"].append(_error("method", failure, method=method, face=len(outputs)))
        if isinstance(failure, KeyboardInterrupt):
            record["interrupted"] = True
            break
    record["compared_faces"] = 0
    for index, (reference, candidate) in enumerate(zip(results["oracle"], results["optimized"])):
        record["compared_faces"] += 1
        try:
            require(compare(reference, candidate[:2]) is not False, "Outputs or certificates differ")
        except Exception as exc:
            record["errors"].append(_error("comparison", exc, face=index))
    record["optimized_stats"] = _stats(results["optimized"], batch["mode"] == "stress", record["errors"])
    record["passed"] = not record["errors"] and record["compared_faces"] == len(faces)
    return record


def _percentile(ordered, probability):
    position = (len(ordered) - 1) * probability
    lower = int(position)
    fraction = position - lower
    return ordered[lower] + fraction * (ordered[min(lower + 1, len(ordered) - 1)] - ordered[lower])


def bootstrap(groups, seed):
    """Resample within each order group, preserving its share of the matched pairs."""
    rng = random.Random(seed + 100)
    by_order = [groups[order] for order in ORDERS]
    distribution = sorted(median([ratio for group in by_order for ratio in rng.choices(group, k=len(group))])
                          for _ in range(BOOTSTRAPS))
    return [_percentile(distribution, probability) for probability in (0.025, 0.975)]


def summarize(rows, mode, seed):
    records = [row for row in rows if row["mode"] == mode]
    pairs = [row for row in records if row["index"] != 0]
    counts = Counter(row["order"] for row in pairs)
    timing_complete = (len(records) == TRIALS + 1 and [row["index"] for row in pairs] == list(range(1, TRIALS + 1))
                       and counts == {"AB": 6, "BA": 6}
                       and all(set(row["timings"]) == {"oracle", "optimized"}
                               and all(timing["ns"] > 0 and timing["completed_faces"] == FACES
                                       for timing in row["timings"].values()) for row in pairs))
    result = {"trials": len(pairs), "order_counts": dict(counts), "timing_complete": timing_complete,
              "all_results_match": len(records) == TRIALS + 1 and all(row["passed"] for row in records),
              "ratio": "oracle/optimized" if mode == "normal" else "optimized/oracle",
              "threshold": NORMAL_RATIO if mode == "normal" else STRESS_RATIO,
              "bootstrap_replicates": BOOTSTRAPS, "bootstrap_seed": seed + 100,
              "paired_median": None, "order_medians": None, "interval_95": None,
              "median_ns": None, "performance_pass": False, "passed": False}
    if not timing_complete:
        return result

    lhs, rhs = ("oracle", "optimized") if mode == "normal" else ("optimized", "oracle")
    by_order = {order: [] for order in ORDERS}
    for row in pairs:
        times = row["timings"]
        by_order[row["order"]].append(times[lhs]["ns"] / times[rhs]["ns"])
    paired = median(by_order["AB"] + by_order["BA"])
    order_medians = {order: median(ratios) for order, ratios in by_order.items()}
    interval = bootstrap(by_order, seed)
    if mode == "normal":
        performance_pass = min(paired, interval[0], *order_medians.values()) > NORMAL_RATIO
    else:
        performance_pass = paired >= 1.0 and max(paired, *order_medians.values()) <= STRESS_RATIO
    return {**result, "paired_median": paired, "order_medians": order_medians, "interval_95": interval,
            "median_ns": {key: median(row["timings"][key]["ns"] for row in pairs) for key in (lhs, rhs)},
            "performance_pass": performance_pass, "passed": result["all_results_match"] and performance_pass}


def campaign(seed, batches, oracle, optimized, compare, rows, *, clock=time.perf_counter_ns, verify_data=None):
    checked = check_batches(batches)
    forced = partial(optimized, force=True)
    for batch in checked:
        candidate = forced if batch["mode"] == "stress" else optimized
        record = trial(batch, oracle, candidate, compare, clock=clock)
        rows.append(record)
        if verify_data:
            verify_data(batch)
        if record["interrupted"]:
            raise KeyboardInterrupt("Measurement interrupted")
    return {mode: summarize(rows, mode, seed) for mode in MODES}


def source_hashes():
    hashes = {}
    for relative in SOURCES:
        with (ROOT / relative).open("rb") as stream:
            hashes[relative] = hashlib.file_digest(stream, "sha256").hexdigest()
    return hashes


def host():
    cpu = platform.processor()
    if sys.platform == "darwin":
        brand = subprocess.run(["sysctl", "-n", "machdep.cpu.brand_string"], text=True,
                               capture_output=True, check=False)
        if brand.returncode == 0:
            cpu = brand.stdout.strip()
    elif sys.platform.startswith("linux") and Path("/proc/cpuinfo").is_file():
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            key, sep, value = line.partition(":")
            if sep and key.strip() in ("model name", "Hardware"):
                cpu = value.strip()
                break
    clock = time.get_clock_info("perf_counter")
    return {"platform": platform.platform(), "machine": platform.machine(), "cpu": cpu,
            "logical_cpus": os.cpu_count(), "python": platform.python_version(),
            "python_implementation": platform.python_implementation(), "threads": threading.active_count(),
            "gc_enabled": gc.isenabled(), "gc_thresholds": list(gc.get_threshold()),
            "clock": {"name": "perf_counter_ns", "implementation": clock.implementation,
                      "monotonic": clock.monotonic, "adjustable": clock.adjustable,
                      "resolution_seconds": clock.resolution}}


def check_modules():
    loaded = set()
    for module in tuple(sys.modules.values()):
        source = getattr(module, "__file__", None)
        if source and Path(source).resolve().is_relative_to(ROOT):
            loaded.add(str(Path(source).resolve().relative_to(ROOT)))
    expected = {path for path in SOURCES if path.endswith(".py")}
    require(loaded == expected, f"Unexpected local code {sorted(loaded ^ expected)}")
    for name in ("inputs", "fast", "synthesis"):
        folder = VECTOR if name == "synthesis" else HERE
        require(Path(sys.modules[name].__file__).resolve() == folder / (name + ".py"), "wrong module " + name)
    return sorted(loaded)


def schedule(batches):
    return [dict(mode=b["mode"], index=b["index"], order=b["order"], sha256=b["sha256"]) for b in batches]


def verify_commitment(seed, batches):
    commitment = json.loads((HERE / "freeze.json").read_bytes())
    require(commitment["sources"] == source_hashes(), "frozen code changed")
    require(commitment["batches"][str(seed)] == schedule(batches), "frozen schedule changed")
    return hashlib.sha256((HERE / "freeze.json").read_bytes()).hexdigest()


def check_data(batch):
    import replay
    data = replay.encode([(model.prefix, *args) for model, *args in batch["faces"]])
    require(hashlib.sha256(data).hexdigest() == batch["sha256"], "batch data changed")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, choices=SEEDS, required=True)
    parser.add_argument("--out", type=Path, required=True, help="new JSON archive path")
    args = parser.parse_args(argv)
    report = {"format": 1, "seed": args.seed, "host": None, "sources_sha256": {}, "trials": [],
              "summaries": {}, "errors": [], "passed": False}
    with args.out.open("x", encoding="utf-8") as archive:
        try:
            report["host"] = host()
            require(report["host"]["threads"] == 1, "Campaign needs one Python thread")
            require(sys.getprofile() is None and sys.gettrace() is None, "Campaign requires unprofiled execution")
            report["sources_sha256"] = source_hashes()
            import inputs
            import fast
            import synthesis

            report["modules"] = check_modules()
            batches = check_batches(inputs.batches(args.seed))
            report["commitment"] = verify_commitment(args.seed, batches)
            report["load_before"] = os.getloadavg()
            report["summaries"] = campaign(args.seed, batches, synthesis.synthesize,
                                           fast.synthesize, inputs.assert_equal, report["trials"], verify_data=check_data)
            report["load_after"] = os.getloadavg()
            require(report["modules"] == check_modules(), "loaded code changed")
            require(report["commitment"] == verify_commitment(args.seed, batches), "commitment changed")
            require(report["sources_sha256"] == source_hashes(), "Campaign source files changed during measurement")
        except (Exception, KeyboardInterrupt) as exc:
            report["errors"].append(_error("campaign", exc))
        report["passed"] = (not report["errors"] and set(report["summaries"]) == set(MODES)
                            and all(summary["passed"] for summary in report["summaries"].values()))
        json.dump(report, archive, indent=2, allow_nan=False)
        archive.write("\n")
    print(f"{'PASS' if report['passed'] else 'FAIL'} {args.out}")
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
