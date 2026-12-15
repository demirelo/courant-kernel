"""Check the arm64 host build against the reviewed disassembly and independent face fields."""

import ctypes as ct
import hashlib
import json
import platform
import re
import subprocess

from protocol import BACKGROUNDS, PINS, check_digest, parameters, require

PREFIX = "ck_viscous_line_"
ENTRY_POINTS = {"generated": PREFIX + "solve", **{key: PREFIX + key + "_solve" for key in PINS}}


def scratch_checks(lib):
    """Call the actual stage symbols on positive and negative stencils including the seam."""
    import native
    import numpy as np

    require(not hasattr(lib, PREFIX + "count_reset"), "counters in the measured image")
    rows = []
    for n in (128, 256):
        for b in BACKGROUNDS.values():
            rng = np.random.default_rng(7625 + n)
            field = b + rng.integers(-12, 13, n).astype(np.float64) / 64
            identity = native.field_sha256(field)
            a, d = field - np.roll(field, 1), np.roll(field, -1) - field
            offset = np.where(a * d > 0, np.sign(a) * np.minimum(abs(a), abs(d)) / 2, 0.0)
            lo, hi = field - offset, field + offset
            l, r = hi, np.roll(lo, -1)
            speed = np.maximum(abs(l), abs(r))
            require(np.min(speed) > 0, "zero wave speed in raw probe")
            z = (l + r) / 2
            minus, plus = (z - speed) * (r - l) / 2, (z + speed) * (r - l) / 2
            diffusion = (np.roll(field, -1) - field) * (n / 64)
            flux = (l * l + r * r) / 4 - speed * (r - l) / 2 - diffusion
            scale = 1 / 64
            expected = field - scale * (flux - np.roll(flux, 1))
            for method in ENTRY_POINTS:
                stage = getattr(lib, PREFIX + method + "_stage")
                stage.argtypes = [ct.c_size_t] + [ct.c_double] * 4 + [ct.POINTER(ct.c_double)] * 7
                stage.restype = None
                outputs = [np.full(n, np.nan) for _ in range(6)]
                stage(n, scale, 1 / n, n, 1 / 64, *map(native.pointer, [field, *outputs]))
                require(native.field_sha256(field) == identity, "scratch test input mutated")
                gaps = [
                    float(np.max(abs(x - y)))
                    for x, y in zip(outputs, [expected, lo, hi, minus, plus, diffusion], strict=True)
                ]
                require(all(0 <= v <= 1e-14 for v in gaps), "stage differs from independent face calculation")
                rows.append(
                    {
                        "n": n,
                        "b": b,
                        "provider": method,
                        "checked": 6 * n,
                        "max_gaps": gaps,
                        "input_sha256": identity,
                        "output_sha256": native.field_sha256(outputs[0]),
                    }
                )
    return rows


def disassemble(path):
    require(
        platform.machine() == "arm64" and platform.system() == "Darwin", "requires the reviewed Apple build"
    )
    return inspect_text(subprocess.check_output(["otool", "-tvV", str(path)], text=True))


# Untimed Apple Clang build. Keep the complete instruction listing except for
# the absolute temporary path and section heading. Other hosts must re-audit.
REVIEWED = "08cb4ef22c97090649ca2ae26477f5f8d1bee91dc692640f2586fc2a1062370a"


def inspect_text(text):
    body = text.split("(__TEXT,__text) section\n")[-1]
    listing = "".join(line.rstrip() + "\n" for line in body.splitlines())
    chunks = re.findall(r"^(_[\w.$]+):\n((?:[0-9a-f]{16}\s+[^\n]+\n)+)", listing, re.MULTILINE)
    blocks = dict(chunks)
    require(len(chunks) == len(blocks) > 0, "duplicate or missing symbols")
    require(not re.search(r"\b(?:fn?m(?:add|sub)|fml[as])\b", listing), "fused arithmetic")
    timer = blocks["_" + PREFIX + "measure"]
    calls = [line.split()[-1] for line in timer.splitlines() if line.split()[1] in ("blr", "bl")]
    require(calls == ["_clock_gettime", "x24", "_clock_gettime"], "timer must bracket one call")
    run = blocks["_" + PREFIX + "run"]
    # The second Euler call has two mutually exclusive sites. The null
    # observer branches from 0xbd8 to 0xc48 in this specific image.
    require("cbz\tx25, 0xc48" in run, "review plain Euler path")
    require(run.count("\tblr\tx28\n") == 3 and "mov\tx28, x7" in run, "wrong Euler dispatch")
    require(
        run.count("symbol stub for: _malloc") == run.count("symbol stub for: _free") == 1, "allocation count"
    )
    report = {}
    for method, symbol in ENTRY_POINTS.items():
        stage = "_" + PREFIX + method + "_stage"
        wrapper = blocks["_" + symbol]
        require(
            [r.split()[2] for r in wrapper.splitlines() if r.split()[1] == "bl"] == ["_" + PREFIX + "run"],
            "changed driver",
        )
        page, offset = [
            line.split()
            for line in wrapper.splitlines()
            if line.split()[1:3] in (["adrp", "x7,"], ["add", "x7,"])
        ]
        target = (int(page[0], 16) & ~4095) + 4096 * int(page[3]) + int(offset[4][1:], 0)
        require(target == int(blocks[stage].split()[0], 16), "wrong stage address")
        lines = [r.split(";")[0].split() for r in blocks[stage].splitlines()]
        pcs = {int(line[0], 16) for line in lines}
        ops = [line[1] for line in lines]
        require("ret" in ops and len(ops) > 50, "incomplete stage")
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
                require(line[-1].startswith("0x") and int(line[-1], 16) in pcs, "branch outside stage")
                if int(line[-1], 16) < int(line[0], 16):
                    edges.append(line[-1])
        lanes = sum(op.startswith("f") and op.endswith(".2d") for op in ops)
        expected = (50, 0, 0) if method == "generated" else (62, 4, 2)
        require(
            len(edges) == 6 and (lanes, ops.count("fdiv"), ops.count("fdiv.2d")) == expected,
            "unexpected loop, vectorization or division count",
        )
        report[method] = {
            "symbol": symbol,
            "stage": stage[1:],
            "instructions": len(lines),
            "backward_branches": edges,
            "two_lane_fp_ops": lanes,
            "scalar_divisions": ops.count("fdiv"),
            "two_lane_divisions": ops.count("fdiv.2d"),
            "start_mod_64": target % 64,
        }
    require(hashlib.sha256(listing.encode()).hexdigest() == REVIEWED, "re-audit changed code generation")
    return listing, report


def check_counts(counts, build):
    columns = ["stages", "reconstructions", "wave_faces", "diffusion_faces", "updates"]
    other = counts["build"]
    require(counts["pass"] is True and counts["columns"] == columns, "bad counter run")
    for k in ("compiler", "target", "platform", "public_pins", "sources_sha256"):
        require(other[k] == build[k], "changed count build")
    require(other["flags"] == build["flags"] + ["-DCK_VL_COUNT"], "changed count flags")
    expected = {(n, b, m) for n in (128, 256) for b in BACKGROUNDS.values() for m in ENTRY_POINTS}
    inputs = {}
    for row in counts["rows"]:
        n, b = row["n"], row["background"]
        key = (n, b, row["provider"])
        require(key in expected and row["pass"] is True and row["solve_status"] == 0, "unexpected counter case")
        expected.remove(key)
        params = parameters(n, b)
        rhs = 2 * params["steps"]
        require(
            all(row[k] == v for k, v in params.items())
            and row["accepted_steps"] == params["steps"]
            and row["rhs_evaluations"] == rhs,
            "changed count schedule",
        )
        totals = dict(zip(columns, (rhs, *([n * rhs] * 4)), strict=True))
        require(row["expected"] == row["observed"] == totals, "wrong number of stage or face visits")
        check_digest(row["initial_sha256"])
        check_digest(row["output_sha256"])
        require(
            inputs.setdefault((n, b), row["initial_sha256"]) == row["initial_sha256"], "unequal count inputs"
        )
    require(not expected, "missing count case")


def check_machine(folder, manifest):
    from protocol import HERE, sha

    build = manifest["build"]
    require(
        build["flags"]
        == [
            "-std=c11",
            "-O3",
            "-flto",
            "-fPIC",
            "-shared",
            "-fno-fast-math",
            "-ffp-contract=off",
            "-fno-math-errno",
            "-Wl,-install_name,@rpath/viscous-line.dylib",
        ],
        "unexpected flags",
    )
    counts = json.loads((folder / "counts.json").read_bytes())
    require(counts["count_program_sha256"] == sha(HERE / "count.py"), "counter source differs")
    check_counts(counts, build)
    listing = (folder / "stages.s").read_text()
    require(inspect_text(listing) == (listing, manifest["assembly"]), "changed assembly report")
    expected = {(n, b, m) for n in (128, 256) for b in BACKGROUNDS.values() for m in ENTRY_POINTS}
    for row in manifest["scratch"]:
        key = (row["n"], row["b"], row["provider"])
        require(key in expected and row["checked"] == 6 * key[0], "wrong scratch case")
        expected.remove(key)
        require(
            len(row["max_gaps"]) == 6 and all(0 <= v <= 1e-14 for v in row["max_gaps"]), "scratch fields differ"
        )
        check_digest(row["input_sha256"])
        check_digest(row["output_sha256"])
    require(not expected, "missing scratch probe")
