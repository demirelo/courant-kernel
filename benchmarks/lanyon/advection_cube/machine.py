"""Check the actual arm64 image, plus direct calls to each exported spatial sweep."""

import ctypes as ct
import hashlib
import platform
import re
import subprocess


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


PREFIX = "_ck_advection_cube_"
METHODS = ("generated", "public_raw", "public_guarded")


# The first untimed build established the exact audited dispatch and loop bodies.
# Any change to those instructions requires a fresh manual code-generation audit.
AUDITED_LISTING = "5dc019fd538dbc813ada94c616caabec677754723a989aeadeb4ddd5d812e02e"


def check_providers(mapping):
    require(
        mapping
        == {
            "generated": PREFIX[1:] + "solve",
            "raw": PREFIX[1:] + "public_raw_solve",
            "guarded": PREFIX[1:] + "public_guarded_solve",
        },
        "unaudited solver entry",
    )


def dispatch(blocks):
    # Validate the arm64 calling sequence seen in the pre-timing audit.
    # The shared driver takes the stage address in x7. Its two Euler calls
    # are indirect, so looking for a direct bl to the stage is insufficient.
    driver = PREFIX + "run"
    body = blocks[driver]
    require(
        "fdiv" not in body
        and "stp\tx4, x7, [sp, #0x78]" in body
        and "ldr\tx8, [sp, #0x80]" in body
        and body.count("blr\tx8\n") >= 2,
        "review shared stage dispatch",
    )
    names = [driver]
    info = {}
    for m in METHODS:
        label = PREFIX + ("" if m == "generated" else m + "_") + "solve"
        code = blocks[label]
        ops = [r.split() for r in code.splitlines()]
        require(
            [r[1] for r in ops] == ["mov", "adrp", "add", "mov", "b"]
            and ops[-1][2] == driver
            and ops[1][2] == "x7,"
            and ops[2][2:4] == ["x7,", "x7,"],
            "changed solve wrapper",
        )
        target = (int(ops[1][0], 16) & ~4095) + 4096 * int(ops[1][3]) + int(ops[2][4][1:], 0)
        symbol = PREFIX + m + "_stage"
        require(target == int(blocks[symbol].split()[0], 16), "wrong stage address")
        names.append(label)
        info[label[1:]] = symbol
    return [k + ":\n" + blocks[k] for k in names], info


def inspect_text(text, *, include_driver=True):
    text = "".join(line.rstrip() + "\n" for line in text.splitlines())
    chunks = re.findall(r"^(_\w[\w.$]*):\n((?:[0-9a-f]{16}\s+[^\n]+\n)+)", text, re.MULTILINE)
    blocks = dict(chunks)
    require(len(chunks) == len(blocks), "duplicate symbol")
    require(len(blocks) > 0, "no instructions")
    selected = []
    proof = {}
    for method in METHODS:
        base = PREFIX + method + "_"
        stage = base + "stage"
        sweeps = [base + d + "_sweep" for d in "xyz"]
        expected = [stage, *sweeps]
        allowed = {base + "solve", base + "solve_observed"}
        require(
            {k for k in blocks if k.startswith(base)} - allowed == set(expected), "cloned or missing routine"
        )
        for label in expected:
            body = blocks[label]
            selected.append(label + ":\n" + body)
            lines = [line.split(";", 1)[0].split() for line in body.splitlines()]
            ops = [row[1] for row in lines]
            jumps = [row for row in lines if row[1] in ("b", "bl", "blr", "br", "blraa", "blrab")]
            branches = [row for row in lines if row[1].startswith(("b.", "cb", "tb"))]
            if label == stage:
                require([r[2] for r in jumps] == sweeps and not branches, "stage skipped or redirected a sweep")
                require([r[1] for r in jumps] in (["bl", "bl", "bl"], ["bl", "bl", "b"]), "unexpected dispatch")
            else:
                require(len(lines) > 40 and "ret" in ops, "empty sweep")
                # Only the excluded guarded routine may use a bulk fill.
                if method != "public_guarded":
                    require(
                        not re.search(r"\b(?:fmov|[us]?mov)(?:\.[a-z0-9]+)?\s+[wx][0-9]+,\s*[vdsqh]", body)
                        and not any(op.startswith(("fcmp", "fccmp", "fcm", "fcvt")) for op in ops),
                        "review integer test on floating bits",
                    )
                pcs = {int(line[0], 16) for line in lines}
                for r in jumps + branches:
                    if (
                        r[1] == "bl"
                        and method == "public_guarded"
                        and any(
                            line.startswith(r[0]) and line.endswith("symbol stub for: _bzero")
                            for line in body.splitlines()
                        )
                    ):
                        continue
                    require(
                        r[1] not in ("bl", "br", "blr", "blraa", "blrab")
                        and r[-1].startswith("0x")
                        and int(r[-1], 16) in pcs,
                        "inner call or external branch",
                    )
            fp_flags = False
            fp_branches = []
            for row in lines:
                op = row[1]
                if op in ("fcmp", "fcmpe", "fccmp", "fccmpe"):
                    fp_flags = True
                elif op in ("cmp", "cmn", "tst", "ccmp", "adds", "subs", "ands"):
                    fp_flags = False
                elif op.startswith("b.") and fp_flags:
                    fp_branches.append(" ".join(row))
            proof[label[1:]] = {
                "sha256": hashlib.sha256(body.encode()).hexdigest(),
                "instructions": len(lines),
                "bulk_zero_calls": body.count("symbol stub for: _bzero"),
                "calls": [r[2] for r in jumps if not r[2].startswith("0x")],
                "loop_back_edges": sum(
                    r[-1].startswith("0x") and int(r[-1], 16) < int(r[0], 16) for r in branches + jumps
                ),
                "scalar_divisions": ops.count("fdiv"),
                "two_lane_divisions": ops.count("fdiv.2d"),
                "two_lane_fp_ops": sum(op.startswith("f") and op.endswith(".2d") for op in ops),
                "fp_condition_branches": fp_branches,
            }
    if include_driver:
        listing, proof["dispatch"] = dispatch(blocks)
        selected.extend(listing)
        require(
            hashlib.sha256("".join(selected).encode()).hexdigest() == AUDITED_LISTING,
            "instructions differ from the reviewed untimed build",
        )
    return "".join(selected), proof


def disassemble(path):
    require(platform.machine() == "arm64" and platform.system() == "Darwin", "requires Apple Silicon")
    raw = subprocess.check_output(["otool", "-tvV", str(path)], text=True)
    return inspect_text(raw)


def scratch_checks(lib):
    """Poison all four work fields and check every output, including stationary dimensions."""
    import native
    import numpy as np
    from analysis import SPEEDS

    results = []
    for n in (32, 64):
        rng = np.random.default_rng(920013 + n)
        q = rng.integers(-32, 33, size=(n, n, n)).astype(np.float64) / 32
        qhash = native.field_sha256(q)
        seed = np.arange(q.size, dtype=np.float64).reshape(q.shape) % 19 / 64
        for axis, direction in enumerate("xyz"):
            k = 2 - axis
            a, b = q - np.roll(q, 1, k), np.roll(q, -1, k) - q
            slope = np.where(a * b > 0, np.sign(a) * np.minimum(abs(a), abs(b)), 0.0)
            lo, hi = q - 0.5 * slope, q + 0.5 * slope
            jump = np.roll(lo, -1, k) - hi
            for name, velocity in SPEEDS.items():
                v = velocity[axis]
                minus, plus = min(0.0, v) * jump, max(0.0, v) * jump
                change = np.roll(plus, 1, k) + minus + v * (hi - lo)
                scale = 0.125 / n
                expected = change if axis == 0 else seed + change if axis == 1 else q - scale * (seed + change)
                for method in ("generated", "public_guarded" if name == "partial" else "public_raw"):
                    symbol = "ck_advection_cube_" + method + "_" + direction + "_sweep"
                    sweep = getattr(lib, symbol)
                    require(sweep.argtypes == [ct.c_size_t, ct.c_double] + [native.PDouble] * 7, "sweep ABI")
                    sweep.restype = None
                    scratch = [np.full_like(q, np.nan) for _ in range(4)]
                    out = np.full_like(q, np.nan) if axis == 0 else seed.copy()
                    vel = native.Velocity(*velocity)
                    sweep(n, scale, vel, native.pointer(q), native.pointer(out), *map(native.pointer, scratch))
                    require(native.field_sha256(q) == qhash and tuple(vel) == velocity, "changed sweep input")
                    require(
                        all(
                            np.array_equal(actual, target)
                            for actual, target in zip(
                                [*scratch, out], [lo, hi, minus, plus, expected], strict=True
                            )
                        ),
                        "invalid sweep " + symbol,
                    )
                    results.append(
                        {
                            "n": n,
                            "velocity": name,
                            "method": method,
                            "axis": direction,
                            "scratch_values": 4 * n**3,
                            "field_sha256": native.field_sha256(out),
                        }
                    )
    return results
