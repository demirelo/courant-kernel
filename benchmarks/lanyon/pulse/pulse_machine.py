"""Inspect the linked macOS arm64 timing path before either timed process starts."""

import ctypes as ct
import platform
import re
import struct
import subprocess
from fractions import Fraction

from pulse_protocol import (
    ROOT,
    STEPS,
    SYMBOLS,
    N,
    check_digest,
    digest,
    read,
    require,
    sha,
)

REVIEWED = "ece44ab506d621594ef43786231968e85e40fadef6abc280f6cecffe738a687a"


def listing(path):
    require(platform.system() == "Darwin" and platform.machine() == "arm64", "requires an audited arm64 build")
    text = subprocess.check_output(["otool", "-tvV", str(path)], text=True)
    return "".join(line.rstrip() + "\n" for line in text.split("(__TEXT,__text) section\n")[-1].splitlines())


def addresses(path, lib):
    symbols = subprocess.check_output(["nm", "-gU", str(path)], text=True)
    codes = {
        s: int(pc, 16)
        for pc, kind, s in (line.split() for line in symbols.splitlines() if len(line.split()) == 3)
        if kind == "T"
    }
    result = {k: codes["_" + symbol] for k, symbol in SYMBOLS.items()}
    slides = {ct.cast(getattr(lib, symbol), ct.c_void_p).value - result[k] for k, symbol in SYMBOLS.items()}
    require(len(slides) == 1, "loaded update pointers differ from nm")
    return result


def calls(block):
    lines = [line.split(";", 1)[0].split() for line in block.splitlines()]
    pcs = {int(x[0], 16) for x in lines}
    for row in lines:
        op = row[1]
        require(not op.startswith(("br", "blra")), "indirect tail branch")
        if op == "b" or op.startswith(("b.", "cb", "tb")):
            require(row[-1].startswith("0x") and int(row[-1], 16) in pcs, "external branch")
    return [line.split()[-1] for line in block.splitlines() if line.split()[1] in ("blr", "bl")]


def normalized(block):
    """Resolve each branch relative to its instruction. Preserve registers and other operands."""
    lines = [line.split(";", 1)[0].strip().split() for line in block.splitlines()]
    pcs = {int(line[0], 16) for line in lines}
    result = []
    backward = 0
    for s in lines:
        op = s[1]
        require(
            op not in ("bl", "blr", "br", "braa", "brab", "adr", "adrp"), "unexpected call or address in sweep"
        )
        if op == "b" or op.startswith(("b.", "cb", "tb")):
            require(s[-1].startswith("0x") and int(s[-1], 16) in pcs, "branch outside sweep")
            offset = int(s[-1], 16) - int(s[0], 16)
            backward += offset < 0
            s[-1] = str(offset)
        result.append(" ".join(s[1:]))
    require("ret" in result and len(lines) > 60 and backward >= 3, "missing stencil loops")
    return result, backward


def inspect(text, addrs):
    symbols = re.findall(r"^(_[\w.$]+):\n((?:[0-9a-f]{16}\s+[^\n]+\n)+)", text, re.MULTILINE)
    blocks = dict(symbols)
    require(len(symbols) == len(blocks) > 0, "duplicate or missing symbols")
    require(not re.search(r"\b(?:fn?m(?:add|sub)|fml[as])\b", text), "fused arithmetic")
    clock = blocks["_ck_pulse_batch"]
    require(calls(clock) == ["_clock_gettime", "x24", "_clock_gettime"], "clock calls")
    require(
        all(
            x in clock
            for x in ("mov\tx24, x0", "mov\tx23, x1", "mov\tx0, x23", "cmp\tx26, #0x1ff", "add\tx26, x26, #0x1")
        ),
        "batch dispatch",
    )
    driver = blocks["_ck_pulse_once"]
    require(
        calls(driver) == ["_wave1_create", "_free", "x8", "_memcpy"], "fresh allocation, dispatch and output"
    )
    require(
        all(
            x in driver
            for x in (
                "mov\tx23, x0",
                "mov\tx2, x23",
                "ldr\tx8, [x20, #0x48]",
                "str\tx8, [x19, #0x30]",
                "cmp\tx8, x23",
                "blr\tx8",
            )
        ),
        "update dispatch",
    )
    plan = blocks["_wave1_create"]
    require(
        calls(plan) == ["_malloc"] and "mov\tx21, x2" in plan and "stp\tx21, x9, [x8, #0x48]" in plan,
        "plan wiring",
    )
    by_pc = {int(b.split()[0], 16): b for b in blocks.values()}
    details = {}
    canonical = {}
    for key, symbol in SYMBOLS.items():
        pc = addrs[key]
        require(pc in by_pc, "unknown update address")
        if "_" + symbol in blocks:
            require(pc == int(blocks["_" + symbol].split()[0], 16), "incorrect update symbol")
        else:
            require(list(addrs.values()).count(pc) > 1, "missing update")
        lines, edges = normalized(by_pc[pc])
        canonical[key] = lines
        ops = [s.split()[0] for s in lines]
        details[key] = {
            "symbol": symbol,
            "instructions": len(lines),
            "backedges": edges,
            "alignment_mod64": pc % 64,
            "normalized_sha256": digest("\n".join(lines).encode()),
            "vector_fp_sites": sum(op.startswith("f") and op.endswith(".2d") for op in ops),
            "division_sites": sum(op.startswith("fdiv") for op in ops),
        }
    identity = {k: canonical[k] == canonical["generated"] for k in ("wave1", "adapted")}
    merged = {k: addrs[k] == addrs["generated"] for k in identity}
    require(digest(text.encode()) == REVIEWED, "re-audit changed machine code")
    return {"addresses": addrs, "identity": identity, "merged": merged, "kernels": details}


def check(folder, freeze):
    recorded = freeze["assembly"]
    require(inspect((folder / "pulse.s").read_text(), recorded["addresses"]) == recorded, "changed assembly")
    data = read(folder / "accuracy.json")
    require(len(data) == len({r["name"] for r in data}) == 17, "accuracy coverage")
    for row in data:
        require(
            row["generated_sha256"] == row["wave1_sha256"]
            and row["wave1_gap"] == 0
            and 0 <= row["adapted_gap"] <= 1e-11,
            "accuracy threshold",
        )

    controls = freeze["dead_control"]
    require(
        controls["callback_rejected"] is True
        and controls["rejected_by"]
        in ("plan wiring", "update dispatch", "fresh allocation, dispatch and output"),
        "dead dispatch",
    )
    for key in ("assembly_sha256", "mutation_sha256"):
        check_digest(controls[key])
    expected = {(v, k) for v in (1, -1) for k in SYMBOLS}
    for row in freeze["dispatch"]:
        v, k = row["velocity"], row["method"]
        require((v, k) in expected and row["calls"] == STEPS, "missing live call")
        expected.remove((v, k))
        require(
            row["final_sha256"] == digest((folder / f"{k}-{v}.f64").read_bytes()[: N * 8]), "dispatch output"
        )
    require(not expected, "dispatch coverage")
    check_reproduction(folder, data, read(folder / "reproducibility.json"))


def hash_json(item):
    import json

    return digest((json.dumps(item, indent=2, sort_keys=True, allow_nan=False) + "\n").encode())


def audit_build(build, suite):
    entry = build["manifest"]
    require(entry["format"] == 1 and entry["mode"] == ("suite" if suite else "build"), "mode")
    files = entry["artifacts"]
    real = entry["proof"]["generated"]
    standard = entry["proof"]["standard"]
    require(
        standard["passed"] is True
        and standard["command"]
        == ["lake", "env", "lean", "-DwarningAsError=true", "CourantKernel/AxiomAudit.lean"],
        "axiom check",
    )
    names = {"advance_eq_limitedWave", "iterate_mass", "iterate_step_tvd", "iterate_tvd"}
    require(
        set(real["axioms"]) == {"CourantKernel.Pulse." + n for n in names}
        and all(set(xs) <= {"propext", "Classical.choice", "Quot.sound"} for xs in real["axioms"].values()),
        "generated axioms",
    )
    replay = entry["lean_float"]
    for check, src in ((real, "Pulse.lean"), (replay, "PulseFloat.lean")):
        require(
            check["source_sha256"] == files[src] and check["lean_flags"] == ["-DwarningAsError=true"],
            "Lean source binding",
        )
    require(
        replay["backend_flags"] == ["-O3", "-fno-fast-math", "-ffp-contract=off"]
        and "-ffp-contract=off" in replay["cc1"]["fp_flags"]
        and replay["backend_source_sha256"] == files["PulseFloat.c"]
        and replay["binary_sha256"] == files["PulseFloat"],
        "Float compilation",
    )
    commands = entry["native_build"]["builds"]
    require(set(commands) == {"pulse", "pulse.dylib"}, "C binaries")
    for name, job in commands.items():
        mode = ["-DCK_PULSE_MAIN"] if name == "pulse" else ["-fPIC", "-shared"]
        require(
            job["translation_units"] == 2
            and job["fp_contract"] == "off"
            and job["command"]
            == [
                "clang",
                "-std=c11",
                "-O3",
                "-fno-fast-math",
                "-ffp-contract=off",
                "-Wall",
                "-Wextra",
                "-Wpedantic",
                "-Werror",
                "-I",
                ".",
                *mode,
                "-o",
                name,
                "Pulse.c",
                "wave1.c",
                "-lm",
            ],
            "C compilation",
        )
    costs = build["costs"]
    require(
        entry["toolchain"]["refresh_command"] == ["lake", "build", "--wfail", "CourantKernel"],
        "dependency refresh",
    )
    phases = {
        "dependency_refresh",
        "generation",
        "native_compilation",
        "native_execution",
        "standard_axiom_check",
        "generated_proof_check",
        "lean_float_total",
        "verification",
    }
    if not suite:
        phases.add("demo_execution")
    require(all(0 < costs.get(k + "_ns", 0) <= build["elapsed_ns"] for k in phases), "missing phase cost")
    require(sum(costs[k + "_ns"] for k in phases) <= build["elapsed_ns"], "inconsistent elapsed cost")


def check_literals(plan):
    source = (ROOT / "Tests/PulseDeployment.lean").read_text()
    for name, key in (("dx", "dx"), ("storedStep", "dt"), ("storedCourant", "scale")):
        literal = re.findall(rf"^private noncomputable def {name} : ℝ := (\d+) / (\d+)$", source, re.M)
        require(
            len(literal) == 1 and Fraction(*map(int, literal[0])) == Fraction(plan[key]),
            "wrong Lean deployment constant",
        )
    require(plan["steps"] == 143, "deployment count")


def check_plan(test, r):
    p = test["plan"]
    if test["name"] in ("deployment_positive", "deployment_negative"):
        check_literals(p)
    v = r["velocity"]
    require(p["status"] == 0 and p["steps"] > 0, "failed plan")
    bits = {
        k: struct.unpack("<Q", struct.pack("<d", x))[0]
        for k, x in {
            "dx": p["dx"],
            "dt": p["dt"],
            "scale": p["scale"],
            "predictor": p["predictor"],
            "c": abs(v) * p["scale"],
            "positive_speed": max(0.0, v),
            "negative_speed": min(v, 0.0),
        }.items()
    }
    require(r["plan_bits"] == {"steps": p["steps"], **bits}, "plan bits")
    for name, x in (("dt_over_dx", Fraction(p["dt"]) / Fraction(p["dx"])), ("scale", Fraction(p["scale"]))):
        c = abs(Fraction(v)) * x
        require(0 <= c <= 1 and r["exact_stored_cfl_" + name] == [c.numerator, c.denominator], "exact CFL")


def check_reproduction(folder, data, record):
    require(isinstance(record, dict) and set(record) == {"suite", "builds"}, "missing evidence")
    suite = record["suite"]
    builds = record["builds"]
    expected = {(form, t) for form in ("short", "explicit") for t in (1, 2, 3)}
    for build in builds:
        key = build["form"], build["trial"]
        require(
            key in expected and build["input_sha256"] == sha(ROOT / f"examples/pulse-{key[0]}.json"),
            "input or clean-build identity",
        )
        expected.remove(key)
    require(not expected, "missing reproduction")
    from pulse_archive import FREEZE
    manifest = builds[0]["manifest"]
    for name in ("pulse_graph", "pulse_c", "pulse_lean", "pulse_verification", "compile_pulse"):
        path = "tools/" + name + ".py"
        source = ROOT / path
        if name == "pulse_c" and (folder / "freeze.json").is_file() and sha(folder / "freeze.json") == FREEZE:
            source = folder / "pulse_c.py.txt"
        require(manifest["sources"][path] == sha(source), "unrelated generator")
    baseline = manifest["reproducible_artifacts"]
    for build in [*builds, suite]:
        audit_build(build, build is suite)
        entry = build["manifest"]
        stable = entry["reproducible_artifacts"]
        require(
            entry["reproduction_key"] == hash_json(stable)
            and all(entry["artifacts"][k] == v for k, v in stable.items()),
            "stable artifact hash",
        )
        require(
            entry["sources"] == manifest["sources"] and entry["toolchain"] == manifest["toolchain"],
            "build conditions differ",
        )
        require(
            build["elapsed_ns"] > 0 and hash_json(build["costs"]) == entry["artifacts"]["costs.json"],
            "invalid cost evidence",
        )
        require(
            stable["Pulse.c"] == sha(folder / "pulse.c")
            and stable["Pulse.lean"] == sha(ROOT / "CourantKernel/Pulse.lean"),
            "compiled sources differ",
        )
        require(
            stable["graph.json"] == sha(folder / "graph.json")
            and stable["PulseFloat.lean"] == baseline["PulseFloat.lean"],
            "graph or float replay differs",
        )
        if build is not suite:
            require(
                stable["specification.json"] == sha(folder / "specification.json")
                and entry["artifacts"]["input.json"] == build["input_sha256"],
                "specification drift",
            )
            require(stable == baseline, "nonreproducible deployment")
    suite_data = suite["data"]
    require(hash_json(suite_data) == suite["manifest"]["artifacts"]["suite.json"], "unlinked suite record")
    require(suite_data["passed"] is True and suite_data["case_count"] == 17, "suite failed")
    for name, bound in (("field", 1e-11), ("mean", 1e-12), ("range", 1e-12), ("tv", 3e-13)):
        require(suite_data[name + "_tolerance"] == bound, "unexpected tolerance")
    muts = suite_data["mutations"]
    changes = {"sign", "offset", "slope", "predictor", "within_cell", "seam"}
    require(
        set(muts) == changes | {"proof", "stored_bit", "manifest"}
        and all(m["rejected"] is True for m in muts.values()),
        "mutation coverage",
    )
    for key in changes:
        m = muts[key]
        require(
            m["mutant_source_sha256"] != baseline["Pulse.c"]
            and m["trace_mismatch_cases"]
            and max(m["reference_gaps"].values()) > 1e-11,
            "ineffective mutation",
        )
    by_case = {row["name"]: row for row in suite_data["cases"]}
    require(len(suite_data["cases"]) == len(by_case) == len(data), "suite coverage")
    for test in data:
        r = by_case[test["name"]]
        check_plan(test, r)
        for name in ("wave1", "lean", "generated"):
            require(
                suite["manifest"]["artifacts"][f"cases/{r['name']}/trace-{name}.f64le"] == r["trace_sha256"],
                "suite trace",
            )
        require(
            test["config"] == [r["cells"], 1.0, r["velocity"], r["final_time"], r["target_cfl"]],
            "configuration mismatch",
        )
        require(
            r["trace_sha256"] == test["generated_sha256"]
            and r["initial_sha256"] == test["initial_sha256"]
            and r["final_sha256"] == test["final_sha256"],
            "live binary differs from suite",
        )
        require(r["wave1_bits_equal"] is True and r["lean_float_bits_equal"] is True, "bit replay")
        require(r["frames"] == r["plan_bits"]["steps"] + 1 == test["plan"]["steps"] + 1, "frame count")
        for key, bound in (
            ("max_field_gap", 1e-11),
            ("max_mean_drift", 1e-12),
            ("max_range_excess", 1e-12),
            ("max_tv_growth", 3e-13),
        ):
            require(0 <= r[key] <= bound, "failed suite criterion " + key)
    positive = by_case["deployment_positive"]
    flip = muts["stored_bit"]
    require(
        flip["original_sha256"] == positive["trace_sha256"] != flip["mutant_sha256"]
        and (flip["step"], flip["cell"], flip["xor_mask"]) == (1, 0, 1),
        "wrong trace control",
    )
    require(
        set(flip["references"]) == {"lean", "wave1"}
        and all(
            ref["rejected"] is True and ref["sha256"] == positive["trace_sha256"]
            for ref in flip["references"].values()
        ),
        "independent trace rejection",
    )
    require(
        all(
            baseline[f"trace-{name}.f64le"] == positive["trace_sha256"]
            for name in ("demo", "generated", "wave1", "lean")
        ),
        "deployment trace",
    )
    for v, name in ((1, "positive"), (-1, "negative")):
        require(
            digest((folder / f"generated-{v}.f64").read_bytes()[: N * 8])
            == by_case["deployment_" + name]["final_sha256"],
            "shift baseline differs",
        )
        errors = [by_case[f"sine_{name}_{n}"]["mean_absolute_error"] for n in (32, 64, 128, 256)]
        require(
            errors[0] > errors[1] > errors[2] > errors[3] > 0 and errors[2] / errors[3] >= 2**1.5,
            "sine convergence",
        )
