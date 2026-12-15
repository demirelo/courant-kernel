"""Recompute timing decisions and exact search telemetry from saved trial schedules."""
from pathlib import Path

import inputs
import measure
import fast
from measure import require
from replay import equal, parse

HERE = Path(__file__).resolve().parent


def verify_report(report, seed, seen):
    require(report["seed"] == seed and report["format"] == 1, "wrong campaign")
    require(not report["errors"] and report["passed"] is True, "campaign failed")
    host = report["host"]
    require(host["threads"] == 1 and host["clock"]["monotonic"] and host["cpu"], "unknown timing setup")
    equal(report["sources_sha256"], measure.source_hashes(), "campaign fingerprints")
    trials = report["trials"]
    batches = measure.check_batches(inputs.batches(seed))
    require(measure.verify_commitment(seed, batches) == report["commitment"], "wrong commitment")
    equal(report["modules"], sorted(name for name in measure.SOURCES if name.endswith(".py")), "loaded modules")
    for row, batch in zip(trials, batches, strict=True):
        equal({k: row[k] for k in ("index", "mode", "sha256", "order")},
              {k: v for k, v in batch.items() if k != "faces"}, "input batch")
        require(row["sha256"] not in seen, "repeated campaign batch")
        seen.add(row["sha256"])
        require(row["passed"] is True and not row["interrupted"] and not row["errors"]
                and row["compared_faces"] == row["face_count"] == measure.FACES, "incomplete comparison")
        require(set(row["timings"]) == {"oracle", "optimized"}, "missing method")
        for values in row["timings"].values():
            require(type(values["ns"]) is int and values["ns"] > 0
                    and values["completed_faces"] == measure.FACES, "missing duration")
        stress = row["mode"] == "stress"
        if stress:
            stats = row["optimized_stats"]
            require(stats["fallback_count"] == stats["count"] == measure.FACES
                    and stats["neighbor_steps"]["4"] == measure.FACES, "fallback count changed")
        errors = []
        outputs = [fast.synthesize(*face, force=stress) for face in batch["faces"]]
        equal(row["optimized_stats"], measure._stats(outputs, stress, errors), "search telemetry")
        require(not errors, "invalid search telemetry")
    summaries = {mode: measure.summarize(trials, mode, seed) for mode in measure.MODES}
    equal(report["summaries"], summaries, "order, thresholds and intervals")
    require(all(item["passed"] for item in summaries.values()), "performance threshold missed")


def audit():
    seen = set()
    timing_host = None
    for index, seed in enumerate(inputs.SEEDS, 1):
        report = parse((HERE / f"campaign-{index}.json").read_bytes())
        verify_report(report, seed, seen)
        if timing_host is not None:
            equal(report["host"], timing_host, "campaign host")
        timing_host = report["host"]
    print(f"Rechecked {len(seen)} distinct batch schedules, including four warm-ups")


if __name__ == "__main__":
    audit()
