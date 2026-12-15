"""Check the exact macOS arm64 image and all evidence before timing and on replay."""

import ctypes as ct
import math
import re
import subprocess

from bg_protocol import (
    BLOB,
    CASES,
    FACE,
    HERE,
    PIN,
    REV,
    ROOT,
    STATS,
    catalogs,
    command,
    digest,
    plan,
    read,
    require,
    sha,
    stats,
)


def loaded(path, lib, study=FACE):
    out = subprocess.check_output(["nm", "-gU", str(path)], text=True)
    pcs = {
        name: int(pc, 16)
        for pc, kind, name in (s.split() for s in out.splitlines() if len(s.split()) == 3)
        if kind == "T"
    }
    addresses = {key: pcs["_" + fn] for key, fn in study.symbols.items()}
    require(
        len(
            {ct.cast(getattr(lib, fn), ct.c_void_p).value - addresses[key] for key, fn in study.symbols.items()}
        )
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
        not calls
        and len(lines) > 75
        and back >= 3
        and sum(x.startswith(("fadd", "fsub", "fmul")) for x in operations) >= 10
        and "ret" in operations,
        "missing loops or unexpected call",
    )
    return {
        "instructions": len(lines),
        "backedges": back,
        "vector_sites": vector,
        "normalized_sha256": digest("\n".join(operations).encode()),
    }


def inspect(code, addresses, study=FACE):
    pairs = re.findall(r"^(_[\w.$]+):\n((?:[0-9a-f]{16}\s+[^\n]+\n)+)", code, re.MULTILINE)
    blocks = dict(pairs)
    require(len(pairs) == len(blocks) > 0, "invalid assembly")
    require(not re.search(r"\b(?:fn?m(?:add|sub)|fml[as])\b", code), "fused arithmetic")
    fresh = blocks["_bg_fresh"]
    require(
        all(
            x in fresh
            for x in (
                "mov\tx23, x0",
                "mov\tx2, x23",
                "ldr\tx8, [x22, #0x40]",
                "str\tx8, [x19, #0x28]",
                "cmp\tx8, x23",
            )
        ),
        "operator dispatch",
    )
    require(analyze(fresh) == ["_burgers_create", "_advance", "_free"], "fresh calls")
    clock = blocks["_bg_time"]
    require(
        analyze(clock) == ["_clock_gettime", "_bg_fresh", "_clock_gettime"]
        and "mov\tx24, x0" in clock
        and "mov\tx0, x24" in clock
        and "cmp\tx25, #0x80" in clock,
        "clock boundary",
    )
    create = blocks["_burgers_create"]
    require(
        analyze(create) == ["_malloc"]
        and all(
            x in create
            for x in ("stp\tx2, x1, [x29, #-0x20]", "ldur\tx9, [x29, #-0x20]", "stp\txzr, x9, [x8, #0x38]")
        ),
        "plan allocation",
    )
    solve = blocks["_advance"]
    require(
        analyze(solve) == ["x8"] * 4 + ["_memcpy"] and solve.count("ldr\tx8, [x19, #0x40]") == 4, "stage calls"
    )
    by_pc = {int(b.split()[0], 16): b for b in blocks.values()}
    require(set(addresses) == set(study.symbols), "symbol set")
    detail = {}
    for k, s in study.symbols.items():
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
        for k in study.symbols
        if k != "generated"
    }
    merged = {k: addresses[k] == addresses["generated"] for k in identity}
    require(digest(code.encode()) == study.assembly, "new assembly requires review")
    return {"addresses": addresses, "kernels": detail, "identity": identity, "merged": merged}


def sources(study=FACE):
    files = [path for path in HERE.iterdir() if path.suffix in (".c", ".py", ".json")]
    files.extend(
        ROOT / k
        for k in (
            *study.sources,
            "docs/BURGERS-SYNTHESIS-PRD.md",
            "docs/BURGERS-PRD.md",
            "docs/MAXWELL-GENERATED-TIMING.md",
            "docs/BURGERS-PLANE-PRD.md",
            "benchmarks/lanyon/upstream.json",
            "benchmarks/lanyon/burgers/run.py",
            "benchmarks/lanyon/wave1/run.py",
            "benchmarks/lanyon/fv/run.py",
            "solver/burgers.h",
            "solver/burgers_internal.h",
            "solver/burgers_spatial.h",
            "tools/bg_synthesis.py",
            "tools/bg_emit_c.py",
            "tools/bg_emit_lean.py",
            "CourantKernel/BurgersLine.lean",
            "CourantKernel/BurgersEvolution.lean",
            "CourantKernel/GeneratedBurgers.lean",
            "Tests/BurgersDeployment.lean",
            "Tests/R36Signatures.lean",
            "specs/R36-STATEMENTS-v1.txt",
            "lean-toolchain",
        )
    )
    if study.extra:
        files.extend(study.extra.files())
    return {str(p.relative_to(ROOT)): sha(p) for p in sorted({*files, STATS})}


def accuracy(rows, gaps, tables, study=FACE):
    remaining = {(name, key, n) for name in CASES for key in study.symbols for n in (64, 128, 256, 512)}
    errors = {}
    archived = read(HERE.parent / "burgers/m4-max.json")["cases"]
    for r in rows:
        name, key, n = r["case"], r["method"], r["n"]
        require((name, key, n) in remaining, "unexpected trajectory")
        remaining.remove((name, key, n))
        require(
            r["fields"] == (256 if n == 128 else 1)
            and r["steps"] == plan(name, n)["steps"]
            and r["calls"] == 2 * r["steps"],
            "preflight coverage",
        )
        require(0 <= r["gap"] <= 1e-10 and 0 <= r["l1"] <= r["linf"] < math.inf, "endpoint error")
        require(
            all(0 <= r["worst"][metric] <= 1e-11 for metric in ("tv_rise", "box", "mass")), "invariant failure"
        )
        if n == 128:
            require(
                r["gap"] == gaps[name] and digest(tables[name, key][: 129 * 8]) == r["endpoint_sha256"],
                "wrong canonical field",
            )
        if n >= 128:
            require(
                r["l1"] < 0.04
                and (r["shock_cells"] is None if name == "sine_pre_shock" else 0 <= r["shock_cells"] <= 3),
                "analytic accuracy",
            )
        errors[name, key, n] = r["l1"]
    require(not remaining, "missing case")
    for name in CASES:
        for key in study.symbols:
            fine = errors[name, key, 512]
            require(
                fine < 1e-10
                or errors[name, key, 128] >= fine * 4 ** (1.4 if name == "sine_pre_shock" else 0.65),
                "weak refinement",
            )

    # Extra regression check against the pre-existing study, including coarse grids.
    for row in rows:
        ref = archived[row["case"]][str(row["n"])]["ck"]
        require(all(abs(ref[k] - row[k]) <= 1e-10 for k in ("l1", "linf")), "historical accuracy")


def check_evidence(report, tables):
    synthesis = read(HERE / "synthesis.json")
    dyadic = read(HERE / "dyadic.json")
    require(
        dyadic["stencils"] == 6250
        and dyadic["scalars"] == 37500
        and dyadic["source_sha256"] == sha(HERE / "generated.c")
        and dyadic["driver_sha256"] == sha(ROOT / "solver/burgers.c"),
        "dyadic tests",
    )
    for manifest in (synthesis["generated_sha256"], synthesis["sources_sha256"], report["sources_sha256"]):
        require(
            manifest and all(sha(ROOT / k) == v for k, v in manifest.items()),
            "synthesis or replay source drift",
        )
    require(
        synthesis["graph_sha256"] == report["graph_sha256"]
        and synthesis["heldout"]["flux_coefficient"] == "7/13",
        "wrong synthesis",
    )
    search = synthesis["search"]
    costs = {c["name"]: c["total"] for c in search["candidates"]}
    require(
        search["selected"] == "shared_factored"
        and costs
        == {
            "shared_factored": 35,
            "shared_expanded": 38,
            "recompute_factored": 45,
            "native_fluctuations": 47,
            "wrong_constant": None,
            "wrong_dissipation": None,
        },
        "different search",
    )
    require(
        report["passed"] is True
        and report["case_count"] == len(report["cases"]) == 29
        and report["canonical_cases"] == 16
        and report["full_steps_compared"] == 4469
        and report["words_compared"] == 4838743,
        "incomplete Float replay",
    )
    require(
        len(report["mutations"]) == 7
        and len(report["lean_rejections"]) == 3
        and all(r["passed"] is True for g in ("cases", "mutations", "lean_rejections") for r in report[g]),
        "failed controls",
    )
    require(
        {r["kind"] for r in report["mutations"]}
        == {"sign", "dissipation", "limiter", "open_face", "seam", "update", "dispatch"},
        "wrong mutations",
    )
    remaining = {(name, n) for name in CASES for n in (64, 128, 256, 512)}
    count = 0
    for item in report["cases"]:
        obs = item["generated"]
        require(
            obs["dispatch_matches"]
            and obs["plain_matches"]
            and obs["repeated_steps_match"]
            and obs["euler_calls"] == 2 * item["schedule"]["steps"],
            "wrong stage dispatch",
        )
        for part in ("first", "second", "field", "first_rate", "second_rate", "transfer", "cumulative"):
            check = item["comparison"][part]
            count += check["words_compared"]
            require(
                check["native_sha256"] == check["lean_sha256"]
                and check["word_mismatches"] == check["nonfinite_words"] == check["zero_sign_differences"] == 0,
                "trace mismatch",
            )
        if item["canonical"]:
            name, n = item["case"], item["schedule"]["cells"]
            remaining.remove((name, n))
            if n == 128:
                data = tables[name, "generated"]
                require(
                    item["initial_sha256"] == digest(tables[name, "initial"][:1024])
                    and item["final_sha256"] == digest(data[:1024])
                    and obs["native_solve_transfer_bits"] == data[1024:1032][::-1].hex(),
                    "timing and Float replay differ",
                )
    require(not remaining and count == report["words_compared"], "missing replay")


def check_freeze(folder, f, study=FACE):
    require(f["sources"] == sources(study), "source drift")
    require(
        set(f["records"]) == study.records and all(sha(folder / k) == v for k, v in f["records"].items()),
        "record drift",
    )
    b = f["build"]
    require(
        b["command"] == command("$BUILD", study)
        and (b["revision"], b["git_blob"], b["source_sha256"]) == (REV, BLOB, PIN),
        "build drift",
    )
    stats.check_digest(b["library_sha256"])
    require(
        set(f["host"]["thread_limits"].values()) == {"1"} and len(f["host"]["thread_limits"]) == 4,
        "thread limits",
    )
    require(f["host"]["threads"] == 1 and f["host"]["clock"] == "CLOCK_MONOTONIC_RAW", "host drift")
    require(
        f["control"]["assembly_rejected"] is True and f["control"]["calls_rejected"] is True,
        "inactive operator",
    )
    require(
        f["control"]["source_sha256"] == "e11bef4b767841cba7d5c4b428873592e04bfa1e93751fdc8c13ed731a897f53"
        and f["control"]["assembly_sha256"] == study.mutation,
        "dispatch mutation drift",
    )
    asm = f["assembly"]
    require(inspect((folder / "field.s").read_text(), asm["addresses"], study) == asm, "inspection drift")
    tables = catalogs(folder, f, study)
    accuracy(read(folder / "preflight.json"), f["gaps"], tables, study)
    if study.extra:
        study.extra.check_evidence(tables)
        check_evidence(
            read(HERE / "verification.json"),
            {**tables, **{(case, "generated"): tables[case, "shared"] for case in CASES}},
        )
    else:
        check_evidence(read(HERE / "verification.json"), tables)
    return tables
