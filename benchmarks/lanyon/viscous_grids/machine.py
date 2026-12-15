"""Check work, intermediate fields, and the two builds of each compiled sweep."""

import ctypes as ct
import hashlib
import json
import platform
import re
import subprocess

from protocol import BACKGROUNDS, GRIDS, HERE, check_digest, parameters, require, sha

PREFIX = "ck_viscous_grids_"
ENTRY_POINTS = {"generated": PREFIX + "solve", "raw": PREFIX + "public_raw_solve"}


def scratch_checks(lib):
    """Inspect all faces and each partial sum on asymmetric data, including every seam."""
    import native
    import numpy as np

    require(not hasattr(lib, PREFIX + "count_reset"), "counters in the measured image")
    rows = []
    for d, n in GRIDS:
        for b in BACKGROUNDS.values():
            rng = np.random.default_rng(7625 + d * 1000 + n)
            field = b + rng.integers(-12, 13, (n,) * d).astype(np.float64) / 64
            identity = native.field_sha256(field)
            scale = 1 / 64
            for method in ENTRY_POINTS:
                outputs = [np.full_like(field, np.nan) for _ in range(6)]
                divergence = np.zeros_like(field)
                for axis, symbol in enumerate(native.SWEEPS[d][method]):
                    ax = d - 1 - axis
                    up = np.roll(field, -1, axis=ax)
                    a, c = field - np.roll(field, 1, axis=ax), up - field
                    offset = np.where(a * c > 0, np.sign(a) * np.minimum(abs(a), abs(c)) / 2, 0.0)
                    lo, hi = field - offset, field + offset
                    l, r = hi, np.roll(lo, -1, axis=ax)
                    speed = np.maximum(abs(l), abs(r))
                    require(np.min(speed) > 0, "zero wave speed in raw probe")
                    z = (l + r) / 2
                    minus, plus = (z - speed) * (r - l) / 2, (z + speed) * (r - l) / 2
                    diffusion = (up - field) * (n / 64)
                    flux = (l * l + r * r) / 4 - speed * (r - l) / 2 - diffusion
                    divergence += flux - np.roll(flux, 1, axis=ax)
                    expected = field - scale * divergence if axis == d - 1 else divergence
                    for arr in outputs[1:]:
                        arr.fill(np.nan)
                    sweep = getattr(lib, symbol)
                    sweep.argtypes = [ct.c_size_t] + [ct.c_double] * 4 + [ct.POINTER(ct.c_double)] * 7
                    sweep.restype = None
                    sweep(n, scale, 1 / n, n, 1 / 64, *map(native.pointer, [field, *outputs]))
                    require(native.field_sha256(field) == identity, "scratch test input mutated")
                    gaps = [
                        float(np.max(abs(x - y)))
                        for x, y in zip(outputs, [expected, lo, hi, minus, plus, diffusion], strict=True)
                    ]
                    require(
                        all(0 <= v <= 1e-14 for v in gaps), "sweep differs from independent face calculation"
                    )
                    rows.append(
                        {
                            "d": d,
                            "n": n,
                            "b": b,
                            "axis": "xyz"[axis],
                            "provider": method,
                            "checked": 6 * n**d,
                            "max_gaps": gaps,
                            "input_sha256": identity,
                            "output_sha256": native.field_sha256(outputs[0]),
                        }
                    )
    return rows


def listing(path):
    require(platform.machine() == "arm64" and platform.system() == "Darwin", "requires reviewed Apple build")
    text = subprocess.check_output(["otool", "-tvV", str(path)], text=True)
    body = text.split("(__TEXT,__text) section\n")[-1]
    return "".join(line.rstrip() + "\n" for line in body.splitlines())


def symbols(text):
    chunks = re.findall(r"^(_[\w.$]+):\n((?:[0-9a-f]{16}\s+[^\n]+\n)+)", text, re.MULTILINE)
    blocks = dict(chunks)
    require(len(chunks) == len(blocks) > 0, "duplicate or missing symbols")
    require(not re.search(r"\b(?:fn?m(?:add|sub)|fml[as])\b", text), "fused arithmetic")
    return blocks


def inspect_sweep(block, control):
    lines = [r.split(";")[0].split() for r in block.splitlines()]
    pcs = {int(line[0], 16) for line in lines}
    ops = [line[1] for line in lines]
    require("ret" in ops and len(ops) > 50, "incomplete sweep")
    edges = []
    for line in lines:
        op = line[1]
        require(
            not op.startswith(
                ("bl", "br", "fcm", "fccmp", "cmge", "cmgt", "cmeq", "cmle", "cmlt", "facge", "facgt")
            ),
            "inner call or guard",
        )
        if op == "b" or op.startswith(("b.", "tb", "cb")):
            require(line[-1].startswith("0x") and int(line[-1], 16) in pcs, "branch outside sweep")
            if int(line[-1], 16) < int(line[0], 16):
                edges.append(line[-1])
    require(block == control, "sweep differs with transverse inputs removed")

    def nonstack(prefix):
        return sum(
            line[1].startswith(prefix) and "[sp" not in r and "[x29" not in r
            for line, r in zip(lines, block.splitlines(), strict=True)
        )

    return {
        "nonstack_load_sites": nonstack("ld"),
        "nonstack_store_sites": nonstack("st"),
        "instructions": len(lines),
        "backward_branches": edges,
        "two_lane_fp_ops": sum(op.startswith("f") and op.endswith(".2d") for op in ops),
        "scalar_divisions": ops.count("fdiv"),
        "two_lane_divisions": ops.count("fdiv.2d"),
        "loads": sum(op.startswith("ld") for op in ops),
        "stores": sum(op.startswith("st") for op in ops),
        "start_mod_64": int(lines[0][0], 16) % 64,
        "sweep_sha256": hashlib.sha256(block.encode()).hexdigest(),
    }


# Normalize neither addresses nor operands. Two untimed probes use different
# registers. No instruction in the clock, wrappers, validators, driver,
# stages or sweeps may differ, including out-of-line calls.
REVIEWED = "f318bca1836a4e034089e94133fdc5ebd6c8aedf2bb79bc5ce53b3aee2ebc8d8"
CONTROL = "5df3b59170bfbf88ac1b26c4351924f2f45cf7c5b1d516746bd1b47a9a52efa5"


def inspect_entry(blocks, method, symbol):
    wrapper = blocks["_" + symbol]
    require(
        [r.split()[2] for r in wrapper.splitlines() if r.split()[1] in ("bl", "blr")] == ["_" + PREFIX + "run"],
        "changed driver",
    )
    require("cmp\tx8, #0x3" in wrapper and "csel\tx7, x10, x9, eq" in wrapper, "wrong dimensional dispatch")
    before = wrapper.split("csel\tx7,")[0]
    for d, reg in [(2, "x9,"), (3, "x10,")]:
        page, offset = [
            r.split() for r in before.splitlines() if r.split()[1:3] in (["adrp", reg], ["add", reg])
        ][-2:]
        target = (int(page[0], 16) & ~4095) + 4096 * int(page[3]) + int(offset[4][1:], 0)
        stem = f"_{PREFIX}{d}d_{method}_"
        stage = blocks[stem + "stage"]
        require(int(stage.split()[0], 16) == target, "wrong stage address")
        calls = [r.split()[2] for r in stage.splitlines() if r.split()[1] in ("b", "bl", "blr", "br")]
        require(calls == [stem + a + "_sweep" for a in "xyz"[:d]], "sweep order")


def inspect_text(text, normal):
    blocks, controls = symbols(text), symbols(normal)
    timer = blocks["_" + PREFIX + "measure"]
    calls = [line.split()[-1] for line in timer.splitlines() if line.split()[1] in ("blr", "bl")]
    require(calls == ["_clock_gettime", "x24", "_clock_gettime"], "timer must bracket one call")
    run = blocks["_" + PREFIX + "run"]
    require(
        run.count("symbol stub for: _malloc") == run.count("symbol stub for: _free") == 1, "allocation count"
    )
    require(run.count("\tblr\tx8\n") == 3 and "cbz\tx25, 0x30fc" in run, "plain Euler calls")
    for method, symbol in ENTRY_POINTS.items():
        inspect_entry(blocks, method, symbol)
    report = {}
    for d in (2, 3):
        for method, symbol in ENTRY_POINTS.items():
            stem = f"_{PREFIX}{d}d_{method}_"
            for axis in "xyz"[:d]:
                name = stem + axis + "_sweep"
                row = inspect_sweep(blocks[name], controls[name])
                require(
                    (row["scalar_divisions"] + row["two_lane_divisions"] > 0) == (method == "raw"),
                    "division count",
                )
                if method == "raw":
                    ck = report[name.replace("_raw_", "_generated_")]
                    require(
                        len(ck["backward_branches"]) == len(row["backward_branches"])
                        and all(row[k] == ck[k] for k in ("nonstack_load_sites", "nonstack_store_sites")),
                        "asymmetric traversal",
                    )
                report[name] = {"symbol": symbol, **row}
    excluded = {"_" + PREFIX + f"{d}d_probe" for d in (2, 3)}
    require(
        set(blocks) == set(controls) and all(blocks[k] == controls[k] for k in blocks.keys() - excluded),
        "transverse diagnostic changed compiled code",
    )
    require(hashlib.sha256(normal.encode()).hexdigest() == CONTROL, "re-audit diagnostic image")
    require(hashlib.sha256(text.encode()).hexdigest() == REVIEWED, "re-audit changed code generation")
    return text, report


def check_build(other, build, define):
    for key in ("compiler", "target", "platform", "public_pins", "sources_sha256"):
        require(other[key] == build[key], "diagnostic build changed " + key)
    require(other["normal_only"] == (define == "-DCK_VG_NORMAL_ONLY"), "unexpected diagnostic mode")
    require(other["flags"] == build["flags"] + [define], "diagnostic flags")
    i = 1 + len(build["flags"])
    require(other["command"] == build["command"][:i] + [define] + build["command"][i:], "diagnostic command")
    check_digest(other["library_sha256"])


def check_counts(counts, build):
    cols = ["stages", "reconstructions", "wave_faces", "diffusion_faces", "updates"]
    require(counts["pass"] is True and counts["columns"] == cols, "bad counter run")
    check_build(counts["build"], build, "-DCK_VG_COUNT")
    expected = {(d, n, b, m) for d, n in GRIDS for b in BACKGROUNDS.values() for m in ENTRY_POINTS}
    inputs = {}
    for row in counts["rows"]:
        d, n, b = row["d"], row["n"], row["background"]
        key = d, n, b, row["provider"]
        require(key in expected and row["pass"] is True and row["solve_status"] == 0, "unexpected counter case")
        expected.remove(key)
        cfg = parameters(d, n, b)
        rhs = 2 * cfg["steps"]
        require(
            all(row[k] == v for k, v in cfg.items())
            and row["accepted_steps"] == cfg["steps"]
            and row["rhs_evaluations"] == rhs,
            "counter schedule",
        )
        active = (rhs, *([rhs * n**d] * 4))
        totals = {a: dict(zip(cols, active if i < d else [0] * 5, strict=True)) for i, a in enumerate("xyz")}
        require(row["expected"] == row["observed"] == totals, "wrong count on one or more axes")
        check_digest(row["initial_sha256"])
        check_digest(row["output_sha256"])
        require(
            inputs.setdefault(key[:3], row["initial_sha256"]) == row["initial_sha256"], "unequal count inputs"
        )
    require(not expected, "missing count case")


def check_machine(folder, manifest):
    build = manifest["build"]
    flags = [
        "-std=c11",
        "-O3",
        "-flto",
        "-fPIC",
        "-shared",
        "-fno-fast-math",
        "-ffp-contract=off",
        "-fno-math-errno",
        "-Wl,-install_name,@rpath/viscous-grids.dylib",
    ]
    require(build["flags"] == flags and build["normal_only"] is False, "unexpected compiler options")
    require(
        build["command"][: len(flags) + 1] == ["clang", *flags]
        and not any(x.startswith("-DCK_VG_") for x in build["command"]),
        "unexpected build mode",
    )
    check_build(manifest["normal_build"], build, "-DCK_VG_NORMAL_ONLY")
    counts = json.loads((folder / "counts.json").read_bytes())
    require(counts["count_program_sha256"] == sha(HERE / "count.py"), "counter source differs")
    check_counts(counts, build)
    text = (folder / "stages.s").read_text()
    normal = (folder / "normal.s").read_text()
    require(sha(folder / "normal.s") == manifest["normal_sha256"], "diagnostic listing")
    require(inspect_text(text, normal) == (text, manifest["assembly"]), "changed assembly report")
    expected = {
        (d, n, b, m, a) for d, n in GRIDS for b in BACKGROUNDS.values() for m in ENTRY_POINTS for a in "xyz"[:d]
    }
    inputs = {}
    for r in manifest["scratch"]:
        key = (r["d"], r["n"], r["b"], r["provider"], r["axis"])
        require(key in expected and r["checked"] == 6 * r["n"] ** r["d"], "scratch case")
        expected.remove(key)
        require(
            len(r["max_gaps"]) == 6 and all(0 <= v <= 1e-14 for v in r["max_gaps"]), "scratch fields differ"
        )
        check_digest(r["input_sha256"])
        check_digest(r["output_sha256"])
        require(inputs.setdefault(key[:3], r["input_sha256"]) == r["input_sha256"], "scratch inputs")
    require(not expected, "missing scratch case")
