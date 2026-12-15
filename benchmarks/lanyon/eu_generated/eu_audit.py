"""Check the pinned Euler image and replay the eight complete-quadrant pairs."""

import argparse
import hashlib
import json
import math
import random
import re
import statistics
import struct
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SEEDS = (811620, 403207)
SYMS = {"generated": "ck_euler_solve", "public": "lanyon_euler_solve"}
RAW = "6b11a59104d4eb0531747ce3c061e5dbd8a8a2e9d8fafb499d69cfb407e813e9"
ASM = "8735931ff8f99c6eaa43ded06dba38a913dfe18130b5e883c4576108cc218ca0"
SOURCE = "57c04f1aedeb877363c1814a1d79aa792cd6423fc3e95b9393b179c0333393a6"


def require(ok, text):
    if not ok:
        raise ValueError(text)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def dump(path, report):
    with path.open("x") as stream:
        json.dump(report, stream, allow_nan=False, indent=2)
        stream.write("\n")


def schedule(run):
    require(run in (1, 2), "wrong run")
    jobs = ["generated", "public"] * 2
    random.Random(SEEDS[run - 1]).shuffle(jobs)
    return jobs


def sources():
    files = [x for x in HERE.iterdir() if x.suffix in (".py", ".c", ".inc", ".json")]
    names = [
        "benchmarks/lanyon/euler/run.py",
        "benchmarks/lanyon/euler/verify.py",
        "benchmarks/lanyon/euler/reference.py",
        "benchmarks/lanyon/upstream.json",
        "docs/EULER-GENERATED-TIMING.md",
        "docs/EULER-SYNTHESIS-PRD.md",
        "solver/euler.c",
        "solver/euler.h",
        "benchmarks/lanyon/euler/PLAN.md",
        "benchmarks/lanyon/euler/probe.c",
        "benchmarks/lanyon/euler/euler_pinned.inc",
        "benchmarks/lanyon/euler/optimized-paired-m4-max.json",
        "tools/eu_emit_c.py",
        "tools/eu_synthesis.py",
        "tools/eu_emit_lean.py",
        "CourantKernel/GeneratedEuler.lean",
        "Tests/EulerDeployment.lean",
        "Tests/R38Signatures.lean",
        "specs/R38-STATEMENTS-v1.txt",
        "lean-toolchain",
    ]
    return {str(x.relative_to(ROOT)): sha(x) for x in sorted(files + [ROOT / n for n in names])}


def normalized(body):
    instructions = []
    for line in body.splitlines():
        pc, op, *args = line.split()
        require(op not in ("bl", "blr", "br"), "unexpected sweep call")
        if op == "b" or op.startswith(("b.", "cb", "tb")):
            args[-1] = str(int(args[-1], 16) - int(pc, 16))
        instructions.append(" ".join((op, *args)))
    return hashlib.sha256("\n".join(instructions).encode()).hexdigest()


def inspect(code, pcs):
    require(not re.search(r"\b(?:fn?m(?:add|sub)|fml[as])\b", code), "fused arithmetic")
    blocks = dict(re.findall(r"^(_[\w.$]+):\n((?:[0-9a-f]{16}\s+[^\n]+\n)+)", code, re.MULTILINE))
    require(len(set(pcs.values())) == 2 and set(pcs) == set(SYMS), "merged entries")
    sections = {}
    for k, symbol in SYMS.items():
        block = blocks["_" + symbol]
        require(int(block.split()[0], 16) == pcs[k], "wrong symbol")
        calls = [line.split()[-1] for line in block.splitlines() if line.split()[1] == "bl"]
        sections[k] = {"calls": calls, "instructions": len(block.splitlines())}
        require(
            calls.count("_malloc") == 3 and calls.count("_free") >= 3 and "_memcpy" in calls,
            "fresh allocation",
        )
        callee = [c for c in calls if c.startswith("_advance")]
        require(len(callee) == 1 and "_dispatch_apply_f" in blocks[callee[0]], "inactive stage loop")
        adv = blocks[callee[0]]
        for axis in ("x", "y"):
            sweeps = set(re.findall(r"\bbl\s+(_sweep_" + axis + r"[\w.]*)", adv))
            require(len(sweeps) == 1, "missing sweep")
            sections[k][axis + "_symbol"] = sweeps.pop()
            body = blocks[sections[k][axis + "_symbol"]]
            require(
                len(body.splitlines()) > 150
                and "fsub" in body
                and "fsqrt" in body
                and "fmul" in body
                and "fmaxnm" in body,
                "inactive component",
            )
            sections[k][axis + "_sha256"] = normalized(body)
    for axis in ("x", "y"):
        require(
            sections["generated"][axis + "_symbol"] != sections["public"][axis + "_symbol"]
            and sections["generated"][axis + "_sha256"] != sections["public"][axis + "_sha256"],
            "identical sweep code",
        )
    timer = blocks["_eu_timed"]
    calls = [line.split()[-1] for line in timer.splitlines() if line.split()[1] in ("bl", "blr")]
    require(
        calls == ["_clock_gettime", "x22", "_clock_gettime"]
        and "mov\tx22, x0" in timer
        and "str\tx0, [x5]" in timer,
        "clock or dispatch",
    )
    require(hashlib.sha256(code.encode()).hexdigest() == ASM, "unreviewed assembly")
    return sections


def check_report(row):
    require(
        row["steps"] == 7591 and row["workers"] == 8 and row["retries"] == row["flattened"] == 0,
        "policy mismatch",
    )
    require(
        0 < row["min_pressure"] < math.inf
        and 0 < row["min_density"] < math.inf
        and 0 < row["max_stage_cfl"] <= 0.45 + 1e-14,
        "physics",
    )
    require(
        len(row["balance_residual"]) == 4 and all(abs(x) <= 1e-9 for x in row["balance_residual"]),
        "conservation",
    )
    require(all(0 <= row[k] <= 5e-7 for k in ("rho_symmetry", "pressure_symmetry")), "diagonal symmetry")
    payload = struct.pack(
        "<4Q7d",
        row["steps"],
        row["retries"],
        row["flattened"],
        row["workers"],
        row["min_density"],
        row["min_pressure"],
        row["max_stage_cfl"],
        *row["boundary_change"],
    )
    require(hashlib.sha256(payload).hexdigest() == row["report_sha256"], "diagnostic bits")
    for name in ("field_sha256", "input_sha256"):
        require(re.fullmatch("[0-9a-f]{64}", row[name]), "missing field digest")


def expected_command():
    return [
        "clang",
        "-std=c11",
        "-O3",
        "-flto",
        "-fPIC",
        "-ffp-contract=off",
        "-fno-fast-math",
        "-Wall",
        "-Wextra",
        "-Werror",
        "-Isolver",
        "-Wno-unused-function",
        "-Wno-unused-variable",
        "-Wno-unused-parameter",
        "-Wno-strict-prototypes",
        "-I",
        "$BUILD",
        "-I",
        "$ROOT/benchmarks/lanyon/euler",
        "-shared",
        "-Wl,-install_name,@rpath/quadrant.dylib",
        "$BUILD/generated.c",
        "$ROOT/benchmarks/lanyon/euler/probe.c",
        "$ROOT/benchmarks/lanyon/eu_generated/timing.c",
        "-lm",
        "-o",
        "$BUILD/quadrant.dylib",
    ]


def evidence():
    full = read(HERE / "full.json")
    tests = read(HERE / "verification.json")
    graph = read(HERE / "synthesis.json")
    for doc in (full["sources"], tests["sources_sha256"], graph["sources_sha256"], graph["generated_sha256"]):
        require(doc and all(sha(ROOT / k) == v for k, v in doc.items()), "source binding")
    require(
        graph["graph_sha256"] == tests["graph_sha256"] and tests["passed"] and tests["minmax"]["passed"],
        "component graph",
    )
    require(
        len(tests["components"]) == 2 and all(x["passed"] for x in tests["components"].values()),
        "component replay",
    )
    require(
        {x["kind"] for x in tests["mutations"] if x["passed"]}
        == {
            "pressure_axis",
            "transverse_flux",
            "speed",
            "dissipation",
            "limiter",
            "guard",
            "cut",
            "sweep_sign",
        },
        "mutation controls",
    )
    require(
        {x["fixture"] for x in tests["sweeps"] if x["passed"]}
        == {"one_cell", "thin_x", "thin_y", "rectangular_dyadic", "quadrant_8", "retry_and_flatten"},
        "sweep replay",
    )
    require(
        full["passed"]
        and full["dispatch_rejected"]
        and len(full["runs"]) == 21
        and full["build"]["probe"]["all_match_threshold"],
        "full controls",
    )
    require(
        full["pressure_mutation"]["status"] == 3 and full["pressure_mutation"]["unchanged_output"] is True,
        "inactive pressure",
    )
    for row in full["runs"]:
        require(
            row["paths"]["generated"] == row["paths"]["native"] and max(row["gaps"].values()) <= 5e-8,
            "full endpoints",
        )
        for k in ("steps", "workers", "retries", "flattened"):
            require(row["paths"]["generated"][k] == row["paths"]["public"][k], "step policy")
    guard = full["geometry"]["partition_checks"]["retry_and_flatten"]
    require(guard["retries"] == 1 and guard["flattened"] == 18, "inactive retries")
    return full


def freeze(folder):
    f = read(folder / "freeze.json")
    require(
        f["results"]["generated"]["field_sha256"]
        == "c137848153fe806bd24e5aa145aab511932f90bed245d42bf6820edc625949a1"
        and f["results"]["generated"]["input_sha256"]
        == "6fe8a7db622d45bbaa9923f8ec26ce5e68eea5c0ddf84f96e308d4065c188fcd",
        "incorrect canonical 800 grid",
    )
    validated = evidence()
    require(
        f["build"]["spliced_sha256"] == validated["build"]["spliced_sha256"]
        and f["public_probe"]["all_match_threshold"] is True,
        "probe or generated solver mismatch",
    )
    require(f["build"]["args"] == expected_command(), "compiler drift")
    require(f["sources"] == sources(), "changed source")
    require(
        f["build"]["source_sha256"] == SOURCE and f["reference"] == RAW and f["negative"] is True,
        "reference or dispatch control",
    )
    require(inspect((folder / "driver.s").read_text(), f["pcs"]) == f["assembly"], "assembly mismatch")
    require(f["host"]["clock"] == "CLOCK_MONOTONIC_RAW", "clock")
    require(
        f["results"]["generated"]["input_sha256"] == f["results"]["public"]["input_sha256"],
        "different inputs",
    )
    for k in SYMS:
        check_report(f["results"][k])
        require(read(folder / (k + "-check.json")) == f["results"][k], "changed reference")
    require(all(0 <= f["gaps"][k] <= 5e-8 for k in ("conserved", "pressure")), "endpoint gate")
    return f


def check_run(r, run, f, checksum):
    require(
        r["complete"] is True
        and r["run"] == run
        and r["seed"] == SEEDS[run - 1]
        and r["freeze_sha256"] == checksum,
        "incomplete process",
    )
    require(r["library_sha256"] == f["build"]["library_sha256"] and r["host"] == f["host"], "host or library")
    for load in (r["load_before"], r["load_after"]):
        require(len(load) == 3 and all(math.isfinite(x) and x >= 0 for x in load), "load")
    require(r["warm"] == f["warm"], "different warm-up")
    for row, first in zip(r["pairs"], schedule(run), strict=True):
        require(row["order"] == [first, *[other for other in SYMS if other != first]], "order")
        for k in SYMS:
            x = row[k]
            require(type(x["ns"]) is int and x["ns"] > 0 and x["status"] == 0, "failed solve")
            require(
                x["pc"] == f["pcs"][k] and x["diagnostics"] == f["results"][k], "changed result or dispatch"
            )


def analyze(runs):
    groups = {k: [] for k in SYMS}
    ratios = []
    for r in runs:
        for pair in r["pairs"]:
            v = pair["public"]["ns"] / pair["generated"]["ns"]
            groups[pair["order"][0]].append(v)
            ratios.append(v)
    require(len(ratios) == 8 and all(len(g) == 4 for g in groups.values()), "missing pairs")
    lo, hi = min(ratios), max(ratios)
    verdict = "Inconclusive"
    if lo > 1.02:
        verdict = "Generated faster in all pairs"
    elif hi < 1 / 1.02:
        verdict = "Adapted public C faster in all pairs"
    elif lo >= 1 / 1.02 and hi <= 1.02:
        verdict = "Match in all pairs"
    return {
        "range": [lo, hi],
        "individual_ns": [{k: pair[k]["ns"] for k in SYMS} for r in runs for pair in r["pairs"]],
        "decision": verdict,
        "paired_ratios": ratios,
        "median": statistics.median(ratios),
        "order_medians": {k: statistics.median(v) for k, v in groups.items()},
    }


def replay(folder):
    f = freeze(folder)
    paths = [folder / f"run-{i}.json" for i in (1, 2)]
    runs = [read(x) for x in paths]
    for i, r in enumerate(runs, 1):
        check_run(r, i, f, sha(folder / "freeze.json"))
    return {
        **analyze(runs),
        "loads": [[r["load_before"], r["load_after"]] for r in runs],
        "raw_sha256": [sha(x) for x in paths],
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("folder", type=Path)
    folder = ap.parse_args().folder
    dump(folder / "paired.json", replay(folder))
