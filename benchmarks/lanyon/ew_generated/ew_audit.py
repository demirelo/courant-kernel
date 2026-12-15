"""Audit the full solver evidence and the original eight explicit-wave timing pairs."""

import math
import random
import re

import ew_full as ew
from ew_full import HERE, ROOT, R38, METHODS
from eu_audit import read, sha, require, analyze, check_report, expected_command, RAW, SOURCE, normalized

SEEDS = (233113, 909241)
ARCHIVE = HERE / "m4-max"


def order(i):
    require(i in (1, 2), "process")
    seq = ["generated", "public"] * 2
    random.Random(SEEDS[i - 1]).shuffle(seq)
    return seq


def sources():
    files = [p for p in HERE.iterdir() if p.suffix in (".py", ".json", ".inc", ".in", ".c")]
    files.extend(
        [
            ROOT / name
            for name in (
                "docs/EULER-WAVE-TIMING.md",
                "docs/EULER-GENERATED-TIMING.md",
                "tools/ew_emit_lean.py",
                "CourantKernel/GeneratedEulerWaves.lean",
                "Tests/EulerWavesDeployment.lean",
                "Tests/R39Signatures.lean",
                "specs/R39-STATEMENTS-v1.txt",
                "lake-manifest.json",
                "lean-toolchain",
            )
        ]
    )
    files.extend([R38 / "eu_timing.py", R38 / "m4-max/freeze.json", R38 / "verification.json"])
    return {**ew.sources(), **{str(p.relative_to(ROOT)): sha(p) for p in sorted(files)}}


def close(delta):
    require(
        set(delta) == {"pressure", "conserved"} and all(0 <= x <= 5e-8 for x in delta.values()),
        "endpoint gate",
    )


def evidence(data):
    require(
        data["sources"] == ew.sources() and data["passed"] is True and data["reference"] == RAW,
        "refinement sources",
    )
    require(
        data["probe"]["all_match_threshold"] is True and data["build"]["source_sha256"] == SOURCE,
        "public probe",
    )
    cmd = expected_command()
    cmd[cmd.index("$ROOT/benchmarks/lanyon/euler/probe.c")] = "$BUILD/public.c"
    require(data["build"]["args"] == cmd, "compiler options")
    small = data["small"]
    require(small["rejected_dispatch"] and len(small["runs"]) == 21, "incomplete small sweep")
    for row in small["runs"]:
        close(row["gaps"])
        ew.policy(row["generated"], row["public"])
    for key in METHODS:
        geo = small[key]["geometry"]
        require(0 <= geo["uniform_linf"] <= 2e-10 and 0 <= geo["rotation_linf"] <= 2e-10, "geometry")
        counts = geo["partition_checks"]["retry_and_flatten"]
        require(counts["retries"] > 0 and counts["flattened"] > 0, "inactive guards")
        cases = small[key]["riemann"]
        require(set(cases) == set(ew.full.checks.CASES), "Riemann cases")
        for case in cases.values():
            for axis in ("x", "y"):
                line = case["axes"][axis]
                require([r["n" + axis] for r in line] == [100, 200, 400], "thin grid")
                for name in ("density_l1", "pressure_l1"):
                    x, y, z = (r[name] for r in line)
                    require(0 <= x <= 0.06 and 0 <= y < 0.9 * x and 0 <= z < 0.9 * y, "1D accuracy")
    rows = data["grids"]
    require([r["side"] for r in rows] == list(ew.GRID), "grid sequence")
    for i, row in enumerate(rows):
        close(row["gaps"])
        ew.policy(row["paths"]["generated"], row["paths"]["public"])
        for key in METHODS:
            diag = row["paths"][key]
            require(
                0 < diag["min_density"]
                and 0 < diag["min_pressure"]
                and 0 < diag["max_stage_cfl"] <= 0.45 + 1e-14,
                "admissibility",
            )
            require(
                len(diag["balance_residual"]) == 4 and max(map(abs, diag["balance_residual"])) <= 1e-9,
                "balance",
            )
            require(all(0 <= diag[s] <= 5e-7 for s in ("rho_symmetry", "pressure_symmetry")), "symmetry")
            if i:
                for field in ("density", "pressure"):
                    value = row["differences"][key][field]
                    require(
                        0 <= value < (rows[i - 1]["differences"][key][field] if i > 1 else math.inf),
                        "refinement",
                    )
    for key in METHODS:
        close(rows[-1]["against_R38"][key])
        diag = rows[-1]["paths"][key]
        check_report(diag)
        require(
            diag["input_sha256"] == "6fe8a7db622d45bbaa9923f8ec26ce5e68eea5c0ddf84f96e308d4065c188fcd",
            "quadrant data",
        )
    return rows[-1]["paths"]


def inspect(code, pcs):
    require(not re.search(r"\b(?:fn?m(?:add|sub)|fml[as])\b", code), "fused arithmetic")
    blocks = dict(re.findall(r"^(_[\w.$]+):\n((?:[0-9a-f]{16}\s+[^\n]+\n)+)", code, re.MULTILINE))
    require(set(pcs) == set(METHODS) and len(set(pcs.values())) == 2, "merged entries")
    result = {}
    for key, symbol in METHODS.items():
        path = blocks["_" + symbol]
        require(int(path.split()[0], 16) == pcs[key], "entry point")
        calls = [line.split()[-1] for line in path.splitlines() if line.split()[1] == "bl"]
        require(
            calls.count("_malloc") == 3 and calls.count("_free") >= 3 and "_memcpy" in calls, "allocation"
        )
        stages = [s for s in calls if s.startswith("_advance")]
        require(len(stages) == 1 and "_dispatch_apply_f" in blocks[stages[0]], "step loop")
        result[key] = {"stage": stages[0]}
        for axis in "xy":
            refs = set(re.findall(r"\bbl\s+(_sweep_" + axis + r"[\w.]*)", blocks[stages[0]]))
            require(len(refs) == 1, "sweep missing")
            sym = refs.pop()
            body = blocks[sym]
            require(all(x in body for x in ("fsub", "fmul", "fsqrt", "fadd", "fmaxnm")), "sweep inactive")
            result[key][axis] = {"symbol": sym, "sha256": normalized(body)}
        # For dispatch_apply_f the fourth argument is the callback. Resolve
        # the reviewed arm64 ADRP/ADD pair rather than trusting serial calls.
        instructions = blocks[stages[0]].splitlines()
        dispatch = []
        for j, line in enumerate(instructions):
            if "_dispatch_apply_f" not in line:
                continue
            page = instructions[j - 2].split()
            offset = instructions[j - 1].split()
            require(
                page[1:3] == ["adrp", "x3,"] and offset[1:4] == ["add", "x3,", "x3,"], "parallel callback"
            )
            target = (int(page[0], 16) & ~4095) + 4096 * int(page[3], 0) + int(offset[4][1:], 0)
            dispatch.append(target)
        updates = [
            name
            for name in blocks
            if name.startswith("_update") and int(blocks[name].split()[0], 16) in dispatch
        ]
        require(len(updates) == 1, "update callback")
        targets = {axis: int(blocks[result[key][axis]["symbol"]].split()[0], 16) for axis in "xy"}
        targets["u"] = int(blocks[updates[0]].split()[0], 16)
        require(dispatch == [targets[ch] for ch in "xyuxyxyu"], "parallel sweep mismatch")
        result[key]["callbacks"] = dispatch
    for axis in "xy":
        require(result["generated"][axis]["symbol"] != result["public"][axis]["symbol"], "aliased axis")
        require(
            result["generated"][axis]["sha256"] != result["public"][axis]["sha256"],
            "identical sweep instructions",
        )
    timer = blocks["_eu_timed"]
    calls = [line.split()[-1] for line in timer.splitlines() if line.split()[1] in ("bl", "blr")]
    require(
        calls == ["_clock_gettime", "x22", "_clock_gettime"]
        and "mov\tx22, x0" in timer
        and "str\tx0, [x5]" in timer,
        "timer",
    )
    return result


def verify_replay(data):
    tests = read(HERE / "verification.json")
    graph = read(HERE / "synthesis.json")
    require(
        tests["passed"] is True
        and tests["minmax"]["passed"]
        and tests["pin"]["sha256"] == SOURCE
        and tests["graph_sha256"] == graph["graph_sha256"],
        "graph or component replay",
    )
    require(all(sha(ROOT / k) == v for k, v in tests["sources_sha256"].items()), "Float source drift")
    require(
        {k: v["issued_source_sha256"] for k, v in tests["build"]["compiles"].items()}
        == data["build"]["units"],
        "replayed a different source",
    )
    require(
        {k: v["issued_source_sha256"] for k, v in graph["splice"]["sources"].items()}
        == data["build"]["units"]
        and len(set(data["build"]["units"].values())) == 2,
        "synthesis and driver differ",
    )
    for name in ("sources_sha256", "generated_sha256"):
        require(
            graph[name] and all(sha(ROOT / k) == v for k, v in graph[name].items()),
            "source or emitted bytes changed",
        )
    require(tests["component_tolerance"] == 5e-13 and tests["public_rate_tolerance"] == 5e-8, "tolerance")
    require(
        {r["name"] for r in tests["components"] if r["passed"]}
        == {"dyadic_and_endpoints", "original_component_probes"},
        "missing component packets",
    )
    for packet in tests["components"]:
        require(
            [row["axis"] for row in packet["axes"]] == [0, 1]
            and all(row["passed"] and row["public"]["max_abs_gap"] <= 5e-13 for row in packet["axes"]),
            "missing component direction",
        )
    require(
        {
            "one_cell",
            "thin_x",
            "thin_y",
            "rectangular_dyadic",
            "quadrant_8",
            "retry_and_flatten",
            "uniform_moving",
        }
        <= {r["fixture"] for r in tests["sweeps"] if r["passed"]},
        "incomplete sweeps",
    )
    controls = {("sweep", axis + "_" + part) for axis in "xy" for part in ("minus", "plus", "internal")}
    controls.update(("public_call", axis + "_" + part) for axis in "xy" for part in ("minus", "plus", "axis"))
    controls.update(("generated", error) for error in ("axis", "sign"))
    require(
        controls <= {(r["family"], r["kind"]) for r in tests["mutations"] if r["passed"]},
        "missing executed mutations",
    )


def freeze(folder):
    f = read(folder / "freeze.json")
    require(f["sources"] == sources() and f["negative"] is True, "sources or dispatch")
    data = read(HERE / "checks.json")
    verify_replay(data)
    require(f["results"] == evidence(data) and data["build"] == f["build"], "preflight mismatch")
    require(f["host"]["clock"] == "CLOCK_MONOTONIC_RAW", "wrong clock")
    require(f["assembly"] == inspect((folder / "driver.s").read_text(), f["pcs"]), "changed assembly")
    require(sha(folder / "driver.s") == read(HERE / "review.json")["assembly_sha256"], "unreviewed assembly")
    require(set(f["warm"]) == set(METHODS), "warm-up missing")
    return f


def check_run(r, i, f, digest):
    require(r["complete"] is True and r["run"] == i and r["seed"] == SEEDS[i - 1], "incomplete process")
    require(
        r["host"] == f["host"]
        and r["freeze_sha256"] == digest
        and r["library_sha256"] == f["build"]["library_sha256"],
        "wrong image",
    )
    require(r["warm"] == f["warm"], "different warm-up")
    for load in (r["load_before"], r["load_after"]):
        require(len(load) == 3 and all(math.isfinite(x) and x >= 0 for x in load), "load")
    for row, first in zip(r["pairs"], order(i), strict=True):
        require(row["order"] == [first, *[x for x in METHODS if x != first]], "schedule mismatch")
        for key in METHODS:
            m = row[key]
            require(m["pc"] == f["pcs"][key] and m["diagnostics"] == f["results"][key], "dispatch or bytes")
            require(m["status"] == 0 and type(m["ns"]) is int and m["ns"] > 0, "failed solve")


def replay(folder):
    f = freeze(folder)
    logs = [folder / f"run-{i}.json" for i in (1, 2)]
    rows = [read(p) for p in logs]
    for i, r in enumerate(rows, 1):
        check_run(r, i, f, sha(folder / "freeze.json"))
    out = analyze(rows)
    out["decision"] = {
        "Generated faster in all pairs": "Consistent win",
        "Adapted public C faster in all pairs": "Consistent loss",
        "Match in all pairs": "Match",
        "Inconclusive": "Inconclusive",
    }[out["decision"]]
    out.update(
        raw_sha256=[sha(p) for p in logs],
        freeze_sha256=sha(folder / "freeze.json"),
        loads=[[r["load_before"], r["load_after"]] for r in rows],
        processes=[
            {
                "seed": r["seed"],
                "process": r["run"],
                "order": [p["order"] for p in r["pairs"]],
                "verified_solves": 2 * len(r["pairs"]),
            }
            for r in rows
        ],
    )
    return out
