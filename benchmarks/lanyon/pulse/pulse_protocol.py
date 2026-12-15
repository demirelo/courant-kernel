"""Audit the fresh-plan square pulse comparisons using only archived evidence."""

import argparse
import hashlib
import json
import math
import random
import struct
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
STATS = HERE.parent / "burgers_plane/analysis.py"
spec = spec_from_file_location("plane_stats", STATS)
plane = module_from_spec(spec)
spec.loader.exec_module(plane)
sha, require, check_digest = plane.sha, plane.require, plane.check_digest
SYMBOLS = {"generated": "ck_pulse_update", "wave1": "wave1_native_update", "adapted": "wave1_upstream_update"}
BASELINES = {"wave1": "Existing wave1", "adapted": "CK-adapted public components"}
CONDITIONS = [(v, method) for v in (1, -1) for method in BASELINES]
SEEDS = (2026122601, 2026122602)
MIN_NS = 500_000
N, BATCH, STEPS = 64, 512, 143
REV = "71d2724e9d5bee03913a5a0fd151255f0478feed"
BLOB = "597445c4c479a34bc49d1fc0b6ef78fd1f1723b0"
PIN = "40d6a9e706071f94db96916bf9e4a4927fc1b0724bdc5b8e0da52ca240495b43"
dt = 2.0 / STEPS
PLAN = {"steps": STEPS, "dx": 1 / N, "dt": dt, "scale": dt * N, "predictor": 1 - dt * N, "status": 0}


FLAGS = [
    "-std=c11",
    "-O3",
    "-flto",
    "-fPIC",
    "-shared",
    "-ffp-contract=off",
    "-fno-fast-math",
    "-fno-math-errno",
    "-Wall",
    "-Wextra",
    "-Werror",
    "-Wpedantic",
]
SOURCES = ["solver/wave1.c", "benchmarks/lanyon/wave1/lanyon_wave.c", "benchmarks/lanyon/pulse/batch.c"]


def sources():
    files = [
        HERE / s
        for s in (
            "batch.c",
            "pulse_native.py",
            "pulse_measure.py",
            "pulse_machine.py",
            "pulse_protocol.py",
            "reproduce.py",
        )
    ]
    files.append(STATS)
    files.extend(
        ROOT / s
        for s in (
            *SOURCES,
            "benchmarks/lanyon/upstream.json",
            "solver/wave1.h",
            "solver/wave1_internal.h",
            "solver/wave1_spatial.h",
            "CourantKernel/Pulse.lean",
            "CourantKernel/LimitedWave.lean",
            "specs/R34-STATEMENTS-v1.txt",
            "Tests/PulseDeployment.lean",
            "docs/PULSE-COMPILER-PRD.md",
            "docs/BURGERS-PLANE-PRD.md",
            "examples/pulse-short.json",
            "examples/pulse-explicit.json",
            "tools/pulse_graph.py",
            "tools/pulse_c.py",
            "tools/pulse_lean.py",
            "tools/pulse_verification.py",
            "tools/compile_pulse.py",
        )
    )
    return {str(p.relative_to(ROOT)): sha(p) for p in files}


RECORDS = {"accuracy.json", "reproducibility.json", "graph.json", "pulse.c", "pulse.s", "specification.json"}


def compile_command(folder):
    return [
        "clang",
        *FLAGS,
        "-Wl,-install_name,@rpath/pulse.dylib",
        "-Isolver",
        "-isystem",
        str(folder) + "/public",
        *SOURCES,
        str(folder) + "/pulse.c",
        "-lm",
        "-o",
        str(folder) + "/pulse.dylib",
    ]


def pack_plan(info, address):
    return struct.pack("<QddddiQ", *(info[k] for k in PLAN), address)


def read(path):
    return json.loads(path.read_bytes())


def dump(path, obj):
    with path.open("x") as out:
        json.dump(obj, out, indent=2, allow_nan=False)
        out.write("\n")


def digest(buf):
    return hashlib.sha256(buf).hexdigest()


def schedule(run):
    require(type(run) is int and run in (1, 2), "unknown run")
    rng = random.Random(SEEDS[run - 1])
    warm, pairs = [], []
    for i, (v, method) in enumerate(CONDITIONS):
        base = {"velocity": v, "baseline": method}
        orders = ["ck", "other"] * 12
        rng.shuffle(orders)
        warm.append({**base, "variant": 25, "first": "ck" if (run + i) % 2 else "other"})
        for j, order in enumerate(orders):
            pairs.append({**base, "variant": j, "first": order})
    rng.shuffle(warm)
    rng.shuffle(pairs)
    return warm, pairs


def pulse(j):
    return struct.pack("<64d", *(float(16 <= (i - j) % N < 32) for i in range(N)))


def rotate(buf, j):
    k = (j % N) * 8
    return buf[-k:] + buf[:-k]


def shifted_block(buf, j):
    require(len(buf) == N * N * 8 and j in (*range(24), 25), "shift catalog")
    split = j * N * 8
    return (buf[split:] + buf[:split]) * (BATCH // N)


def catalogs(folder, freeze):
    """Store the full fields once per shift, method and velocity. Replay every batch digest."""
    initial = b"".join(map(pulse, range(N)))
    require(
        len({pulse(j) for j in range(N)}) == N and digest(initial) == freeze["input_sha256"], "pulse inputs"
    )
    tables = {}
    for v in (1, -1):
        for method in SYMBOLS:
            key = f"{method}-{v}"
            buf = (folder / (key + ".f64")).read_bytes()
            require(len(buf) == 8 * N * N and digest(buf) == freeze["fields"][key], "changed preflight output")
            field = buf[: 8 * N]
            require(
                all(rotate(field, j) == buf[j * N * 8 : (j + 1) * N * 8] for j in range(N)),
                "non-periodic shift result",
            )
            values = struct.unpack("<64d", field)
            require(
                abs(math.fsum(values) - 16) <= N * 1e-12
                and min(values) >= -1e-12
                and 0.995 < max(values) <= 1 + 1e-12,
                "pulse shape",
            )
            diff = [abs(x - y) for x, y in zip(values, struct.unpack("<64d", pulse(0)), strict=True)]
            require(math.fsum(diff) / N <= 0.055 and max(diff) <= 0.45, "pulse error")
            tables[v, method] = buf
        require(tables[v, "wave1"] == tables[v, "generated"], "wave1 bit difference")
        gap = max(
            abs(x - y)
            for (x,), (y,) in zip(
                struct.iter_unpack("<d", tables[v, "generated"]),
                struct.iter_unpack("<d", tables[v, "adapted"]),
                strict=True,
            )
        )
        require(0 <= gap <= 1e-11 and freeze["gap"][str(v)] == gap, "public field mismatch")
    return initial, tables


def validate_row(row, spec, inputs, tables, addresses):
    require(all(row[k] == v for k, v in spec.items()), "altered pairing or order")
    v, j = spec["velocity"], spec["variant"]
    initial = digest(shifted_block(inputs, j))
    for label, method in (("ck", "generated"), ("other", spec["baseline"])):
        result = row[label]
        require(result["symbol"] == SYMBOLS[method], "wrong update")
        require(
            result["status"] == 0 and type(result["ns"]) is int and result["ns"] >= MIN_NS,
            "invalid batch duration or status",
        )
        require(
            result["count"] == BATCH and result["plan"] == PLAN and result["velocity"] == v, "unexpected plan"
        )
        pc = addresses[method]
        require(
            result["address"] == pc and pack_plan(result["plan"], pc) == pack_plan(PLAN, pc),
            "wrong code or plan bits",
        )
        require(result["plans_sha256"] == digest(pack_plan(PLAN, pc) * BATCH), "incorrect batch plans")
        require(result["input_sha256"] == initial, "input bytes changed")
        require(result["output_sha256"] == digest(shifted_block(tables[v, method], j)), "batch bits differ")


def validate_run(report, run, freeze, freeze_hash, inputs, tables):
    require(
        report["run"] == run and report["seed"] == SEEDS[run - 1] and report["complete"] is True,
        "incomplete or incorrect run",
    )
    require(
        report["freeze_sha256"] == freeze_hash
        and report["library_sha256"] == freeze["build"]["library_sha256"]
        and report["host"] == freeze["host"],
        "changed machine or binary",
    )
    for tag in ("load_before", "load_after"):
        require(
            len(report.get(tag, [])) == 3 and all(math.isfinite(x) and x >= 0 for x in report[tag]),
            "missing system load",
        )
    for section, specs in zip(("warm", "pairs"), schedule(run), strict=True):
        require(len(report[section]) == len(specs), "pair count")
        for row, job in zip(report[section], specs, strict=True):
            validate_row(row, job, inputs, tables, freeze["assembly"]["addresses"])


def estimates(reports, freeze):
    rows = []
    for i, (v, method) in enumerate(CONDITIONS):
        merged = freeze["assembly"]["merged"][method]
        identity = freeze["assembly"]["identity"][method] or merged
        stats = []
        for run, report in enumerate(reports, 1):
            subset = [
                {
                    "ck": r["ck"],
                    "public": r["other"],
                    "first": "ck" if r["first"] == "ck" else "public",
                    "preflight": {"max_gap": 0 if method == "wave1" else freeze["gap"][str(v)]},
                }
                for r in report["pairs"]
                if (r["velocity"], r["baseline"]) == (v, method)
            ]
            seed = 2026122700 + run * 100 + i
            summary = plane.summarize(subset, seed)
            if identity:
                del summary["interval_95"]
            else:
                summary["interval_seed"] = seed
            stats.append(summary)
        decision = "Code identity" if identity else plane.decision(stats).replace("Public", "Baseline")
        rows.append(
            {
                "velocity": v,
                "baseline": BASELINES[method],
                "decision": decision,
                "runs": [{k.replace("public", "baseline"): x for k, x in row.items()} for row in stats],
                "identity": identity,
                "merged": merged,
            }
        )
    return {
        "conditions": rows,
        "batch": BATCH,
        "measured_solves": 2 * 2 * len(CONDITIONS) * 24 * BATCH,
        "ratio": "baseline_ns / ck_ns per batch",
        "margin": plane.MARGIN,
    }


def check_freeze(folder, freeze):
    import pulse_machine as machine

    current = sources()
    if freeze["sources"] != current:
        # Historical measurements used the original labels during validation.
        # Only the reporting step changed after the two processes finished.
        import pulse_archive
        pulse_archive.verify_revision(folder, current, freeze)
    require(freeze["sources"] == current, "missing or changed source")
    require(set(freeze["records"]) == RECORDS, "missing or extra records")
    require(set(freeze["fields"]) == {f"{k}-{v}" for k in SYMBOLS for v in (1, -1)}, "missing or extra shifts")
    require(freeze["build"]["command"] == compile_command("$BUILD"), "unexpected flags")
    for name, h in freeze["records"].items():
        require(sha(folder / name) == h, "evidence drift: " + name)
    require(
        freeze["build"]["public"] == {"revision": REV, "git_blob": BLOB, "sha256": PIN}, "public source drift"
    )
    require(
        freeze["host"]["clock"] == "CLOCK_MONOTONIC_RAW" and freeze["host"]["threads"] == 1,
        "unexpected environment",
    )
    check_digest(freeze["build"]["library_sha256"])
    machine.check(folder, freeze)
    return catalogs(folder, freeze)


def replay(folder):
    freeze = read(folder / "freeze.json")
    inputs, tables = check_freeze(folder, freeze)
    paths = [folder / f"run-{i}.json" for i in (1, 2)]
    reports = list(map(read, paths))
    for i, report in enumerate(reports, 1):
        validate_run(report, i, freeze, sha(folder / "freeze.json"), inputs, tables)
    return {**estimates(reports, freeze), "raw_sha256": list(map(sha, paths))}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    folder = p.parse_args().folder
    dump(folder / "paired.json", replay(folder))
