"""Recheck the frozen compiled sweeps and the independent counter build."""

import json

import machine


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def check_counts(counts, build, speeds):
    other = counts["build"]
    require(counts["pass"] is True and counts["axes"] == list("xyz"), "invalid counter report")
    require(counts["columns"] == ["entries", "reconstructions", "waves", "updates"], "wrong count types")
    for key in ("compiler", "target", "public_pin", "sources_sha256", "platform"):
        require(other[key] == build[key], "changed counter provenance")
    require(other["flags"] == build["flags"] + ["-DCK_AC_COUNT"], "counter build flags differ")
    expected = {
        (n, v, method)
        for n in (32, 64)
        for v in speeds.values()
        for method in ("generated", "guarded", "raw")
        if method != "raw" or all(v)
    }
    for row in counts["rows"]:
        n = row["n"]
        key = n, tuple(row["velocity"]), row["provider"]
        require(key in expected and row["pass"] is True, "unexpected count")
        expected.remove(key)
        require(
            (row["accepted_steps"], row["rhs_evaluations"], row["solve_status"]) == (n, 2 * n, 0), "bad work"
        )
        totals = [2 * n] + [2 * n**4] * 3
        require(row["expected_per_axis"] == totals and row["observed_by_axis"] == [totals] * 3, "missing loop")
    require(not expected, "missing counts")


def check_loops(ck, raw):
    require(ck["loop_back_edges"] == raw["loop_back_edges"] > 0, "different loop structures")


def check_machine(manifest, folder, speeds, sha):
    require(manifest["counts_sha256"] == sha(folder / "counts.json"), "changed counts")
    counts = json.loads((folder / "counts.json").read_bytes())
    require(counts["count_program_sha256"] == sha(machine_path("count.py")), "changed counter")
    check_counts(counts, manifest["build"], speeds)
    require(manifest["assembly_sha256"] == sha(folder / "sweeps.s"), "changed assembly")
    listing = (folder / "sweeps.s").read_text()
    normalized, asm = machine.inspect_text(listing)
    require(normalized == listing and asm == manifest["disassembly"], "changed inspection")
    for axis in "xyz":
        ck, raw, guarded = [asm[f"ck_advection_cube_{m}_{axis}_sweep"] for m in machine.METHODS]
        require(guarded["bulk_zero_calls"] == 2, "reevaluate guarded exclusion")
        check_loops(ck, raw)
        for info in (ck, raw):
            require(
                info["two_lane_fp_ops"] > 0
                and not info["fp_condition_branches"]
                and not info["bulk_zero_calls"],
                "review branches and vectorization",
            )
    expected = {
        (n, v, axis, method)
        for n in (32, 64)
        for v in speeds
        for axis in "xyz"
        for method in ("generated", "public_guarded" if v == "partial" else "public_raw")
    }
    hashes = {}
    for row in manifest["scratch_checks"]:
        key = row["n"], row["velocity"], row["axis"], row["method"]
        require(key in expected and row["scratch_values"] == 4 * key[0] ** 3, "bad scratch coverage")
        expected.remove(key)
        digest = row["field_sha256"]
        require(len(digest) == 64 and hashes.setdefault(key[:3], digest) == digest, "sweep output differs")
    require(not expected, "missing scratch evidence")


def machine_path(name):
    from pathlib import Path

    return Path(__file__).resolve().with_name(name)
