"""Replay the four generated Maxwell operator comparisons without loading native code."""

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


def module(name, path):
    spec = spec_from_file_location(name, path)
    obj = module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


stats = module("paired", STATS)
require, sha = stats.require, stats.sha
SEEDS = (310084, 880632)
SYMBOLS = {
    "generated": "mx_generated_euler",
    "native": "mx2_native_euler",
    "projected": "mx2_lanyon_projected_euler",
}
CONDITIONS = [(n, key) for n in (100, 64) for key in ("native", "projected")]
REV = "801558f7f5e5f47398f9be0b6365c0193dcb2691"
BLOB = "f53dafe468467a26356055b05ae4a1d18e4f885c"
PIN = "573049d0ac0edfeb0ac248bce071beda87d65b9b81643123fbbd1de593429f97"
FLAGS = [
    "-std=c11",
    "-O3",
    "-flto",
    "-shared",
    "-fPIC",
    "-fno-fast-math",
    "-ffp-contract=off",
    "-Wall",
    "-Wextra",
    "-Wpedantic",
    "-Werror",
]
SOURCES = [
    "solver/mx2.c",
    "benchmarks/lanyon/maxwell/adapter.c",
    "benchmarks/lanyon/mx_generated/generated.c",
    "benchmarks/lanyon/mx_generated/timing.c",
]


def command(directory):
    return [
        "clang",
        *FLAGS,
        "-Wl,-install_name,@rpath/field.dylib",
        "-Isolver",
        "-isystem",
        str(directory) + "/public",
        *SOURCES,
        "-lm",
        "-o",
        str(directory) + "/field.dylib",
    ]


def read(path):
    return json.loads(path.read_bytes())


def dump(path, record):
    with path.open("x") as handle:
        json.dump(record, handle, indent=2, allow_nan=False)
        handle.write("\n")


def digest(buf):
    return hashlib.sha256(buf).hexdigest()


def plan(n):
    count = {100: 69, 64: 44}[n]
    dt = 0.137 / count
    return {"n": n, "steps": count, "dt": dt, "scale": dt * n, "cfl": 2 * dt * n}


def schedule(run):
    require(type(run) is int and run in (1, 2), "unknown run")
    rng = random.Random(SEEDS[run - 1])
    warm, items = [], []
    for i, (n, key) in enumerate(CONDITIONS):
        base = {"n": n, "baseline": key}
        orders = ["ck", "other"] * 12
        rng.shuffle(orders)
        warm.append({**base, "shift": 25, "first": "ck" if (i + run) % 2 else "other"})
        items.extend({**base, "shift": j, "first": first} for j, first in enumerate(orders))
    rng.shuffle(warm)
    rng.shuffle(items)
    return warm, items


def shift(field, n, j):
    require(len(field) == n * n * 48 and j in [*range(24), 25], "unexpected field or shift")
    width = n * 48
    offset = width - j * 48
    return b"".join(field[i + offset : i + width] + field[i : i + offset] for i in range(0, len(field), width))


def catalogs(folder, freeze):
    tables = {}
    for n in (100, 64):
        buf = {}
        for k in ("initial", *SYMBOLS):
            name = f"{k}-{n}.f64"
            data = buf[k] = (folder / name).read_bytes()
            require(len(data) == n * n * 48 and digest(data) == freeze["records"][name], "field digest")
            require(all(math.isfinite(x) for (x,) in struct.iter_unpack("<d", data)), "nonfinite field")
            tables[n, k] = data
        require(buf["generated"] == buf["native"], "handwritten baseline differs")
        gap = max(
            abs(a - b)
            for (a,), (b,) in zip(
                struct.iter_unpack("<d", buf["generated"]),
                struct.iter_unpack("<d", buf["projected"]),
                strict=True,
            )
        )
        require(0 <= gap < 3e-13 and gap == freeze["gaps"][str(n)], "projected baseline differs")
        require(len({digest(shift(buf["initial"], n, j)) for j in [*range(24), 25]}) == 25, "duplicate shift")
    return tables


def validate_pair(row, spec, tables, addresses):
    require(all(row[k] == x for k, x in spec.items()), "incorrect pairing")
    n, j = spec["n"], spec["shift"]
    h = digest(shift(tables[n, "initial"], n, j))
    for name, method in (("ck", "generated"), ("other", spec["baseline"])):
        item = row[name]
        require(
            type(item["ns"]) is int and item["ns"] >= 500000 and item["status"] == 0, "failed or short solve"
        )
        require(
            item["plan"] == plan(n)
            and item["address"] == addresses[method]
            and item["symbol"] == SYMBOLS[method],
            "wrong plan or address",
        )
        require(
            item["input_sha256"] == h and item["output_sha256"] == digest(shift(tables[n, method], n, j)),
            "changed input or output",
        )


def check_run(report, run, freeze, checksum, tables):
    require(
        report["complete"] is True and report["run"] == run and report["seed"] == SEEDS[run - 1],
        "incomplete or wrong process",
    )
    require(
        report["freeze_sha256"] == checksum
        and report["library_sha256"] == freeze["build"]["library_sha256"]
        and report["host"] == freeze["host"],
        "different host or image",
    )
    for k in ("load_before", "load_after"):
        require(
            len(report.get(k, [])) == 3 and all(math.isfinite(x) and x >= 0 for x in report[k]), "missing load"
        )
    for part, specs in zip(("warm", "pairs"), schedule(run), strict=True):
        require(len(report[part]) == len(specs), "dropped pairs")
        for row, spec in zip(report[part], specs, strict=True):
            validate_pair(row, spec, tables, freeze["assembly"]["addresses"])


def decisions(reports, freeze):
    conditions = []
    for i, (n, key) in enumerate(CONDITIONS):
        merged = freeze["assembly"]["merged"][key]
        identity = freeze["assembly"]["identity"][key] or merged
        runs = []
        for t, report in enumerate(reports):
            group = [
                {
                    "ck": r["ck"],
                    "public": r["other"],
                    "first": "ck" if r["first"] == "ck" else "public",
                    "preflight": {"max_gap": 0 if key == "native" else freeze["gaps"][str(n)]},
                }
                for r in report["pairs"]
                if (r["n"], r["baseline"]) == (n, key)
            ]
            seed = 420018 + t * 100 + i
            row = stats.summarize(group, seed)
            if identity:
                del row["interval_95"]
            else:
                row["interval_seed"] = seed
            runs.append(row)
        decision = "Code identity" if identity else stats.decision(runs).replace("Public", "Baseline")
        conditions.append(
            {
                "n": n,
                "baseline": key,
                "decision": decision,
                "identity": identity,
                "merged": merged,
                "runs": [{k.replace("public", "baseline"): v for k, v in r.items()} for r in runs],
            }
        )
    return {
        "conditions": conditions,
        "measured_solves": 384,
        "ratio": "baseline / generated",
        "margin": stats.MARGIN,
    }


def replay(folder):
    from mx_audit import check_freeze

    freeze = read(folder / "freeze.json")
    tables = check_freeze(folder, freeze)
    paths = [folder / f"run-{k}.json" for k in (1, 2)]
    reports = list(map(read, paths))
    for i, r in enumerate(reports, 1):
        check_run(r, i, freeze, sha(folder / "freeze.json"), tables)
    return {**decisions(reports, freeze), "raw_sha256": list(map(sha, paths))}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    folder = p.parse_args().folder
    dump(folder / "paired.json", replay(folder))
