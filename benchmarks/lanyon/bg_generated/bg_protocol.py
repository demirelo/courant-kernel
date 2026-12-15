"""Replay eight generated Burgers operator comparisons without loading native code."""

import argparse
import hashlib
import json
import math
import random
import struct
from dataclasses import dataclass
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
SEEDS = (390140, 941037)
SYMBOLS = {
    "generated": "bg_generated_euler",
    "native": "burgers_native_euler",
    "adapted": "burgers_lanyon_euler",
}
CASES = {
    "sine_pre_shock": 0.08,
    "sine_shocked": 0.30,
    "pulse_shock_before_fan": 0.25,
    "pulse_shock_after_fan": 0.75,
}
CONDITIONS = [(case, key) for case in CASES for key in ("native", "adapted")]
REV = "dd9b081228ea598daa1a097726a84246f94c075d"
BLOB = "65d41a190456f818357605918dd62dd8d69457a4"
PIN = "f045ea7f2355527cf8c3f38f5d922c3b120d9a586959ab8d31e6d3f416789f43"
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
    "solver/burgers.c",
    "benchmarks/lanyon/burgers/adapter.c",
    "benchmarks/lanyon/bg_generated/generated.c",
    "benchmarks/lanyon/bg_generated/timing.c",
]


@dataclass(frozen=True)
class Study:
    symbols: dict
    sources: list
    seeds: tuple
    interval_seed: int
    assembly: str
    mutation: str
    extra: object = None

    @property
    def conditions(self):
        return [(case, k) for case in CASES for k in self.symbols if k != "generated"]

    @property
    def records(self):
        return {"field.s", "preflight.json"} | {
            f"{key}-{n}.f64" for n in CASES for key in ["initial", *self.symbols]
        }


FACE = Study(
    SYMBOLS,
    SOURCES,
    SEEDS,
    441018,
    "2edef570831e44209e94b1941ab885ddb078caa8b17acda1bc1d66e6592f1e8f",
    "042c8c07fe7600d460df0159f4ad00048c8ae96ab2b6589513453b778bf6a22c",
)


def command(directory, study=FACE):
    return [
        "clang",
        *FLAGS,
        "-Wl,-install_name,@rpath/field.dylib",
        "-Isolver",
        "-isystem",
        str(directory) + "/public",
        *study.sources,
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


def plan(case, n=128):
    t = CASES[case]
    steps = math.ceil(t * n / 0.3)
    return {"steps": steps, "dx": 1 / n, "dt": t / steps, "scale": t * n / steps}


def schedule(run, study=FACE):
    require(type(run) is int and run in (1, 2), "unknown run")
    rng = random.Random(study.seeds[run - 1])
    warm, items = [], []
    for i, (case, key) in enumerate(study.conditions):
        base = {"case": case, "baseline": key}
        orders = ["ck", "other"] * 12
        rng.shuffle(orders)
        warm.append({**base, "shift": 128, "first": "ck" if (i + run) % 2 else "other"})
        items.extend({**base, "shift": j, "first": first} for j, first in enumerate(orders))
    rng.shuffle(warm)
    rng.shuffle(items)
    return warm, items


def batch(data, j):
    require(j in [*range(24), 128] and len(data) % 256 == 0, "invalid batch")
    width = len(data) // 256
    if j == 128:
        return data[128 * width :]
    return data[j * width : 128 * width] + data[: j * width]


def catalogs(folder, freeze, study=FACE):
    tables = {}
    for case in CASES:
        for key in ("initial", *study.symbols):
            name = f"{key}-{case}.f64"
            buf = (folder / name).read_bytes()
            width = 128 if key == "initial" else 129
            require(len(buf) == 256 * width * 8 and digest(buf) == freeze["records"][name], "field digest")
            require(all(math.isfinite(x) for (x,) in struct.iter_unpack("<d", buf)), "nonfinite field")
            tables[case, key] = buf
        raw = tables[case, "initial"]
        first = struct.unpack_from("<128d", raw)
        require(len(set(first)) > 1 and all(abs(x) <= 1 for x in first), "bad initial")
        require(
            b"".join(struct.pack("<128d", *(x * (1 - k / 65536) for x in first)) for k in range(256)) == raw,
            "incorrect amplitude",
        )
        require(len({raw[k : k + 1024] for k in range(0, len(raw), 1024)}) == 256, "duplicate input")
        paths = [struct.iter_unpack("<d", tables[case, key]) for key in study.symbols]
        gap = max(max(row)[0] - min(row)[0] for row in zip(*paths, strict=True))
        if study.extra:
            require(tables[case, "generated"] == tables[case, "native"], "wave bits")
        require(gap <= 1e-10 and gap == freeze["gaps"][case], "endpoint disagreement")
    return tables


def validate_pair(row, spec, tables, addresses, study=FACE):
    require(all(row[k] == x for k, x in spec.items()), "incorrect pairing")
    case, j = spec["case"], spec["shift"]
    h = digest(batch(tables[case, "initial"], j))
    for name, method in (("ck", "generated"), ("other", spec["baseline"])):
        item = row[name]
        require(
            type(item["ns"]) is int and item["ns"] >= 500000 and item["status"] == 0, "failed or short solve"
        )
        require(
            item["plan"] == plan(case)
            and item["checked"] == 128
            and item["address"] == addresses[method]
            and item["symbol"] == study.symbols[method],
            "wrong plan or address",
        )
        require(
            item["input_sha256"] == h and item["output_sha256"] == digest(batch(tables[case, method], j)),
            "changed input or output",
        )


def check_run(report, run, freeze, checksum, tables, study=FACE):
    require(
        report["complete"] is True and report["run"] == run and report["seed"] == study.seeds[run - 1],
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
    for part, specs in zip(("warm", "pairs"), schedule(run, study), strict=True):
        require(len(report[part]) == len(specs), "dropped pairs")
        for row, spec in zip(report[part], specs, strict=True):
            validate_pair(row, spec, tables, freeze["assembly"]["addresses"], study)


def decisions(reports, freeze, study=FACE):
    conditions = []
    for i, (case, key) in enumerate(study.conditions):
        merged = freeze["assembly"]["merged"][key]
        identity = freeze["assembly"]["identity"][key] or merged
        runs = []
        for t, report in enumerate(reports):
            group = [
                {
                    "ck": r["ck"],
                    "public": r["other"],
                    "first": "ck" if r["first"] == "ck" else "public",
                    "preflight": {"max_gap": freeze["gaps"][case]},
                }
                for r in report["pairs"]
                if (r["case"], r["baseline"]) == (case, key)
            ]
            seed = study.interval_seed + t * 100 + i
            row = stats.summarize(group, seed)
            if identity:
                del row["interval_95"]
            else:
                row["interval_seed"] = seed
            runs.append(row)
        decision = (
            "Code identity"
            if identity
            else stats.decision(runs).replace("Public", "Baseline").replace("CK faster", "Generated faster")
        )
        conditions.append(
            {
                "case": case,
                "baseline": key,
                "decision": decision,
                "identity": identity,
                "merged": merged,
                "runs": [{k.replace("public", "baseline"): v for k, v in r.items()} for r in runs],
            }
        )
    return {
        "conditions": conditions,
        "measured_solves": len(study.conditions) * 24 * 2 * 2 * 128,
        "solves_per_block": 128,
        "ratio": "baseline / generated",
        "margin": stats.MARGIN,
    }


def replay(folder, study=FACE):
    from bg_audit import check_freeze

    freeze = read(folder / "freeze.json")
    tables = check_freeze(folder, freeze, study)
    paths = [folder / f"run-{k}.json" for k in (1, 2)]
    reports = list(map(read, paths))
    for i, r in enumerate(reports, 1):
        check_run(r, i, freeze, sha(folder / "freeze.json"), tables, study)
    return {**decisions(reports, freeze, study), "raw_sha256": list(map(sha, paths))}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    folder = p.parse_args().folder
    dump(folder / "paired.json", replay(folder))
