"""Check the exact macOS arm64 image and all evidence before timing and on replay."""

import ctypes as ct
import re
import subprocess

from mx_protocol import (
    BLOB,
    HERE,
    PIN,
    REV,
    ROOT,
    SOURCES,
    STATS,
    SYMBOLS,
    catalogs,
    command,
    digest,
    plan,
    read,
    require,
    sha,
    shift,
    stats,
)

REVIEWED = "b54f55a935fd89855deff99a054f5dda37e6c39203a35385c0ea688d6e65d927"
RECORDS = {"field.s", "preflight.json"} | {f"{key}-{n}.f64" for n in (100, 64) for key in ["initial", *SYMBOLS]}


def loaded(path, lib):
    out = subprocess.check_output(["nm", "-gU", str(path)], text=True)
    pcs = {
        name: int(pc, 16)
        for pc, kind, name in (s.split() for s in out.splitlines() if len(s.split()) == 3)
        if kind == "T"
    }
    addresses = {key: pcs["_" + fn] for key, fn in SYMBOLS.items()}
    require(
        len({ct.cast(getattr(lib, fn), ct.c_void_p).value - addresses[key] for key, fn in SYMBOLS.items()})
        == 1,
        "code slide",
    )
    raw = subprocess.check_output(["otool", "-tvV", str(path)], text=True)
    text = "".join(s.rstrip() + "\n" for s in raw.split("(__TEXT,__text) section\n")[-1].splitlines())
    return text, addresses


def analyze(block, stencil=False):
    lines = [line.split() for line in block.splitlines()]
    pcs = {int(x[0], 16) for x in lines}
    operations = []
    back = 0
    calls = []
    for row in lines:
        pc, op = row[:2]
        require(not op.startswith(("br", "blra")), "indirect branch")
        if op in ("bl", "blr"):
            calls.append(row[-1])
        if op == "b" or op.startswith(("b.", "cb", "tb")):
            require(row[-1].startswith("0x") and int(row[-1], 16) in pcs, "external branch")
            offset = int(row[-1], 16) - int(pc, 16)
            back += offset < 0
            row[-1] = str(offset)
        operations.append(" ".join(row[1:]))
    if not stencil:
        return calls
    vector = sum(x.startswith("f") and x.split()[0].endswith(".2d") for x in operations)
    require(
        not calls and len(lines) > 200 and back >= 3 and vector and "ret" in operations,
        "missing loops or unexpected call",
    )
    return {
        "instructions": len(lines),
        "backedges": back,
        "vector_sites": vector,
        "normalized_sha256": digest("\n".join(operations).encode()),
    }


def inspect(code, addresses):
    pairs = re.findall(r"^(_[\w.$]+):\n((?:[0-9a-f]{16}\s+[^\n]+\n)+)", code, re.MULTILINE)
    blocks = dict(pairs)
    require(len(pairs) == len(blocks) > 0, "invalid assembly")
    require(not re.search(r"\b(?:fn?m(?:add|sub)|fml[as])\b", code), "fused arithmetic")
    fresh = blocks["_mx_fresh"]
    require(
        all(
            s in fresh
            for s in (
                "mov\tx23, x0",
                "mov\tx1, x23",
                "ldr\tx8, [x21, #0x30]",
                "str\tx8, [x22, #0x28]",
                "cmp\tx8, x23",
            )
        ),
        "operator dispatch",
    )
    require(
        analyze(fresh) == ["_mx2_create_with_euler", "_ck_mx2_solve_observed", "_free", "_free"], "fresh calls"
    )
    clock = blocks["_mx_time"]
    require(
        analyze(clock) == ["_clock_gettime", "_mx_fresh", "_clock_gettime"]
        and "mov\tx23, x0" in clock
        and "mov\tx0, x23" in clock,
        "clock boundary",
    )
    create = blocks["_mx2_create_with_euler"]
    require(
        analyze(create) == ["_malloc", "_malloc", "_free"]
        and "mov\tx23, x1" in create
        and "stp\tx23, x8, [x19, #0x30]" in create,
        "plan allocation",
    )
    solve = blocks["_ck_mx2_solve_observed"]
    calls = analyze(solve)
    require(
        calls == ["_memcpy", "x23", "x8", "x8", "x23", "x8", "x8", "x23", "x8", "x8", "_memcpy"]
        and solve.count("ldr\tx8, [x19, #0x30]") == 6,
        "stage calls",
    )
    by_pc = {int(b.split()[0], 16): b for b in blocks.values()}
    require(set(addresses) == set(SYMBOLS), "symbol set")
    detail = {}
    for k, s in SYMBOLS.items():
        addr = addresses[k]
        require(
            addr in by_pc
            and (
                blocks.get("_" + s) == by_pc[addr]
                or ("_" + s not in blocks and list(addresses.values()).count(addr) > 1)
            ),
            "symbol address",
        )
        detail[k] = analyze(by_pc[addr], True)
    identity = {
        k: detail[k]["normalized_sha256"] == detail["generated"]["normalized_sha256"]
        for k in ("native", "projected")
    }
    merged = {k: addresses[k] == addresses["generated"] for k in identity}
    require(digest(code.encode()) == REVIEWED, "new assembly requires review")
    return {"addresses": addresses, "kernels": detail, "identity": identity, "merged": merged}


def sources():
    files = [
        HERE / k
        for k in (
            "mx_live.py",
            "test_mx_protocol.py",
            "test_verify.py",
            "test_dyadic.py",
            "mx_protocol.py",
            "mx_audit.py",
            "measure.py",
            "timing.c",
            "generated.c",
            "dyadic.py",
            "probe.c",
            "verify.py",
            "capture.c",
            "synthesis.json",
            "dyadic.json",
            "verification.json",
        )
    ]
    files.extend(
        ROOT / k
        for k in (
            *SOURCES,
            "docs/MAXWELL-SYNTHESIS-PRD.md",
            "docs/MAXWELL-GENERATED-TIMING.md",
            "docs/BURGERS-PLANE-PRD.md",
            "benchmarks/lanyon/upstream.json",
            "benchmarks/lanyon/maxwell/run.py",
            "solver/mx_generated.h",
            "solver/mx2.h",
            "solver/mx2_internal.h",
            "solver/mx2_spatial.h",
            "tools/mx_synthesis.py",
            "tools/mx_emit_c.py",
            "tools/mx_emit_lean.py",
            "CourantKernel/MaxwellLine.lean",
            "CourantKernel/MaxwellPlane.lean",
            "CourantKernel/GeneratedMaxwell.lean",
            "Tests/MaxwellDeployment.lean",
            "Tests/R35Signatures.lean",
            "specs/R35-STATEMENTS-v1.txt",
        )
    )
    return {str(path.relative_to(ROOT)): sha(path) for path in [*files, STATS]}


def check_evidence(report, tables):
    graph = read(HERE / "synthesis.json")
    require(graph["graph_sha256"] == report["graph_sha256"], "different graph")
    for axis in [*graph["axes"], graph["heldout_z"]]:
        eligible = [row for row in axis["candidates"] if row["operation_order"] is True]
        require(
            len(axis["candidates"]) == 720
            and len(eligible) == axis["eligible_count"] == 180
            and axis["rejected_count"] == 540
            and axis["projected_wave_check_cases"] == 13,
            "synthesis coverage",
        )
        require(
            axis["chosen_total"] == 109
            and axis["chosen_unshared_total"] == 394
            and axis["chosen_sharing"] == "ordered_cse"
            and all(sum(row["cost"]) == 109 and sum(row["unshared_cost"]) == 394 for row in eligible),
            "ordered operation cost",
        )
    require(graph["heldout_z"]["check_cases"] == 13, "held out cases")
    require(
        set(graph["generated_sha256"]) == {"solver/mx_generated.h", "CourantKernel/GeneratedMaxwell.lean"},
        "generated files",
    )
    for hashes in (graph["generated_sha256"], graph["sources_sha256"], report["sources_sha256"]):
        require(
            hashes and all(sha(ROOT / name) == value for name, value in hashes.items()), "stale verification"
        )
    require(
        report["passed"] is True
        and "error" not in report
        and report["case_count"] == len(report["cases"]) == 13,
        "failed replay",
    )
    controls = report["mutations"]
    require(
        len(controls) == 9
        and {m["kind"] for m in controls}
        == {
            "swapped_axis",
            "sign",
            "pair",
            "speed",
            "volume",
            "projection",
            "neighbor",
            "dispatch",
            "mixed_basis",
        }
        and all(m["passed"] is True for m in controls),
        "mutation failures",
    )
    names = {"diagonal", "mixed", "seeded_dense", "periodic_corner_impulse", "signed_zero"} | {
        f"axis_{a}_{m}_{s}" for a in ("x", "y") for m in ("te", "tm") for s in ("positive", "negative")
    }
    require({r["case"] for r in report["cases"]} == names, "case coverage")
    count = lean_count = 0
    for row in report["cases"]:
        ck = row["c_comparison"]
        lean = row["lean_comparison"]
        schedule = row["generated"]["schedule"]
        n, steps = schedule["n"], schedule["steps"]
        require(
            row["passed"] is True and row["dispatch_matches"] is True and steps > 0 and n >= 3, "case failed"
        )
        for k in ("original", "generated"):
            a = row[k]
            require(
                a["schedule"] == schedule
                and a["status"] == 0
                and a["euler_calls"] == 2 * steps
                and a["observed_and_unobserved_native_outputs_match"] is True,
                "dispatch or plan",
            )
        require(
            ck["word_mismatches"]
            == ck["nonfinite_words"]
            == lean["nonzero_bit_mismatches"]
            == lean["zero_sign_differences"]
            == 0,
            "different fields",
        )
        require(len(ck["frames"]) == 3 * steps + 1 and len(lean["frames"]) == steps + 1, "missing stages")
        for i, r in enumerate(ck["frames"]):
            expected = "initial" if i == 0 else ("euler_first", "euler_second", "ssprk2")[(i - 1) % 3]
            h = r["generated_sha256"]
            stats.check_digest(h)
            require(
                r["original_sha256"] == h
                and r["word_mismatches"] == 0
                and r["step"] == (i + 2) // 3
                and r["phase"] == expected,
                "C stage",
            )
            if i % 3 == 0:
                saved = lean["frames"][i // 3]
                require(
                    saved["step"] == i // 3 and saved["native_field_sha256"] == saved["lean_field_sha256"] == h,
                    "Lean stage",
                )
        count += len(ck["frames"])
        lean_count += len(lean["frames"])
        if row["case"] in ("diagonal", "mixed"):
            require(
                n == {"diagonal": 100, "mixed": 64}[row["case"]] and steps == plan(n)["steps"], "benchmark plan"
            )
            require(
                digest(tables[n, "initial"]) == row["initial_sha256"] == ck["frames"][0]["generated_sha256"]
                and digest(tables[n, "generated"]) == ck["frames"][-1]["generated_sha256"],
                "timed image differs from replay",
            )
    require(count == 925 and lean_count == 317, "frame counts")
    exact = read(HERE / "dyadic.json")
    require(
        [d["axis"] for d in exact["axes"]] == ["x", "y"]
        and all(d["entries"] == 38808 and d["negative_zeros"] > 0 for d in exact["axes"]),
        "exact arithmetic coverage",
    )


def check_freeze(folder, f):
    require(f["sources"] == sources(), "source drift")
    require(
        set(f["records"]) == RECORDS and all(sha(folder / k) == v for k, v in f["records"].items()),
        "record drift",
    )
    b = f["build"]
    require(
        b["command"] == command("$BUILD")
        and (b["revision"], b["git_blob"], b["source_sha256"]) == (REV, BLOB, PIN),
        "build drift",
    )
    stats.check_digest(b["library_sha256"])
    require(f["host"]["threads"] == 1 and f["host"]["clock"] == "CLOCK_MONOTONIC_RAW", "host drift")
    require(
        f["control"]["assembly_rejected"] is True and f["control"]["calls_rejected"] is True,
        "inactive operator",
    )
    require(
        f["control"]["source_sha256"] == "5d9681921878e22b999dc197d50abd2c14414a902477d51fa5e4f0e47be1cb92"
        and f["control"]["assembly_sha256"]
        == "7bfc8b75dc605899a5c7067b3d2b23ad6c8f9ed23327da5726e6f451d0bce912",
        "dispatch mutation drift",
    )
    asm = f["assembly"]
    require(inspect((folder / "field.s").read_text(), asm["addresses"]) == asm, "inspection drift")
    tables = catalogs(folder, f)
    check_evidence(read(HERE / "verification.json"), tables)
    cases = {(n, key) for n in (64, 100) for key in SYMBOLS}
    for row in read(folder / "preflight.json"):
        n, key = row["n"], row["method"]
        require((n, key) in cases and row["calls"] == 2 * plan(n)["steps"], "preflight coverage")
        cases.remove((n, key))
        m = row["accuracy"]
        require(m["max_component_mean_drift"] < 3e-14, "mean drift")
        if n == 100:
            require(m["phase_ratio"] < 0.2 and m["relative_energy_loss"] >= -2e-13, "diagonal accuracy")
        else:
            require(max(m["component_l1"]) < 0.04 and m["minimum_peak"] > 0.1, "mixed accuracy")
        for shifted, j in zip(row["shifts"], [*range(24), 25], strict=True):
            require(
                shifted["shift"] == j
                and shifted["input_sha256"] == digest(shift(tables[n, "initial"], n, j))
                and shifted["output_sha256"] == digest(shift(tables[n, key], n, j)),
                "preflight shift",
            )
    require(not cases, "missing case")
    return tables
