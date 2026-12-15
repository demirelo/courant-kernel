#!/usr/bin/env python3
"""Replay the four local wave studies from their checked-in data."""

import argparse
from collections import Counter
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import statistics
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]
LANYON = "benchmarks/lanyon"
INDEX = f"{LANYON}/wave-index.json"
FOLDERS = {
    "pulse": "pulse",
    "maxwell": "mx_generated",
    "burgers": "bw_generated",
    "euler": "ew_generated",
}
CASES = {
    "pulse": (
        ("pulse-positive", 1, "Periodic pulse, velocity +1, 64 cells"),
        ("pulse-negative", -1, "Periodic pulse, velocity −1, 64 cells"),
    ),
    "maxwell": (
        ("maxwell-diagonal", 100, "Diagonal Maxwell wave, 100 × 100"),
        ("maxwell-mixed", 64, "Mixed Maxwell wave, 64 × 64"),
    ),
    "burgers": (
        ("burgers-sine-pre-shock", "sine_pre_shock", "Burgers sine at t = 0.08, 128 cells"),
        ("burgers-sine-shocked", "sine_shocked", "Burgers sine at t = 0.30, 128 cells"),
        ("burgers-pulse-before-fan", "pulse_shock_before_fan", "Burgers pulse at t = 0.25, 128 cells"),
        ("burgers-pulse-after-fan", "pulse_shock_after_fan", "Burgers pulse at t = 0.75, 128 cells"),
    ),
    "euler": (("euler-quadrant", 800, "Euler quadrant at t = 0.8, 800 × 800"),),
}
# First three studies have additional controls. Recompute their results too.
BASELINES = {"pulse": ("wave1", "adapted"), "maxwell": ("native", "projected"),
             "burgers": ("native", "adapted", "shared")}
SELECTORS = {"pulse": "velocity", "maxwell": "n", "burgers": "case"}
PUBLIC = {"pulse": "adapted", "maxwell": "projected", "burgers": "adapted", "euler": "public"}
ADAPTERS = {
    "pulse": "ck-adapted-public-pulse",
    "maxwell": "ck-characteristic-projected-public-maxwell",
    "burgers": "ck-zero-speed-guarded-public-burgers",
    "euler": "ck-explicit-sweep-public-euler",
}
COMPARATORS = {
    "pulse": "CK adapter for public advection C",
    "maxwell": "CK characteristic projection with public Maxwell C",
    "burgers": "CK zero-speed guard with public Burgers C",
    "euler": "CK shared sweep with both public directional fluctuations",
}
METHODS = {
    "pulse": "Periodic minmod predictor and common CK driver with 143 time steps",
    "maxwell": "Periodic vacuum Maxwell and SSPRK2. CK projects onto characteristics and removes "
               "longitudinal LF dissipation. The unprojected public method differs.",
    "burgers": "Explicit signed LF waves with SSPRK2. The adapter sets both fluctuations "
               "to zero when both states are zero. CK specifies the local grid and case times.",
    "euler": "Explicit x and y waves and within-cell flux change, adaptive SSPRK2, copied outflow "
             "ghosts and eight partitions. The interaction has no exact full-field reference. "
             "Only 800 × 800 was timed, with accuracy checks on 100² through 800².",
}
PROOFS = {
    "pulse": "Lean real update equivalence, mass and Courant-gated total variation on the periodic line",
    "maxwell": "Lean real operator equivalence and component sums. Variation applies to repeated lines.",
    "burgers": "Lean real wave-to-flux identity, copied/open cuts, SSPRK2 evolution and mass balance",
    "euler": "Lean real signed-wave and local rate equivalence on both axes, including boundaries and singleton lines",
}
EVIDENCE = {
    "pulse": ("m4-max/accuracy.json", "m4-max/reproducibility.json", "m4-max/pulse.s"),
    "maxwell": ("verification.json", "dyadic.json", "m4-max/preflight.json", "m4-max/field.s"),
    "burgers": ("verification.json", "m4-max/preflight.json", "m4-max/field.s"),
    "euler": ("checks.json", "verification.json", "review.json", "m4-max/driver.s"),
}
PROOF_FILES = {
    "pulse": "CourantKernel/Pulse.lean",
    "maxwell": "CourantKernel/GeneratedMaxwell.lean",
    "burgers": "CourantKernel/GeneratedBurgersWaves.lean",
    "euler": "CourantKernel/GeneratedEulerWaves.lean",
}
UNAVAILABLE = ("prompt generation", "budget and cost", "hosted solver execution",
               "human or model judging", "unobserved tasks")
TRUST = ("The local file inventory checks bytes against the records in this checkout. "
         "It cannot authenticate a different checkout.")
SCOPE = ("Replay checks archived numerical results, source files, and statistics without running a solver "
         "or building Lean. The measurements and assembly are from one Apple M4 Max. The archive and "
         "mutation tests run with Python and NumPy on supported hosts. The checks do not reproduce "
         "the hosted service or establish results for other PDEs.")


class ReplayError(ValueError):
    pass


def _require(ok, message):
    if not ok:
        raise ReplayError(message)


def _object(pairs):
    obj = {}
    for key, value in pairs:
        _require(key not in obj, f"Duplicate JSON key: {key}")
        obj[key] = value
    return obj


def _invalid_constant(value):
    raise ReplayError(f"Unexpected JSON constant: {value}")


def _decode(data):
    return json.loads(data, object_pairs_hook=_object, parse_constant=_invalid_constant)


def _read(path):
    return _decode(path.read_bytes())


def _encode(data):
    # Preserve order within each array, signed zeros and exact round-trip float values.
    return json.dumps(data, sort_keys=True, allow_nan=False, ensure_ascii=False)


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _series(family):
    return f"{LANYON}/{FOLDERS[family]}"


def _archive(family):
    return f"{_series(family)}/m4-max"


def _conditions(family):
    return [{"id": name, "adapter": ADAPTERS[family], "selector": selector, "baseline": PUBLIC[family]}
            for name, selector, _ in CASES[family]]


def load_index():
    """Read and validate the pinned inventory structure and every pinned file."""
    index = _read(ROOT / INDEX)
    _require(set(index) == {"schema_version", "families"} and type(index["schema_version"]) is int
             and index["schema_version"] == 1 and set(index["families"]) == set(FOLDERS),
             "Unexpected inventory format or family coverage")
    for family, spec in index["families"].items():
        archive = _archive(family)
        _require(set(spec) == {"archive", "conditions", "files"} and spec["archive"] == archive,
                 f"Invalid archive for {family}")
        _require(_encode(spec["conditions"]) == _encode(_conditions(family)),
                 f"Invalid condition, baseline or adapter for {family}")
        files = spec["files"]
        _require(isinstance(files, dict), f"No file digests for {family}")
        expected = {f"{archive}/{name}" for name in ("freeze.json", "paired.json", "run-1.json", "run-2.json")}
        expected.update(f"{_series(family)}/{name}" for name in EVIDENCE[family])
        expected.add(PROOF_FILES[family])
        _require(expected <= files.keys(), f"Missing file in inventory for {family}")
        for name, digest in files.items():
            path = ROOT / name
            relative = PurePosixPath(name)
            _require(not relative.is_absolute() and ".." not in relative.parts
                     and relative.as_posix() == name and path.resolve() == path,
                     f"Invalid inventory path: {name}")
            _require(isinstance(digest, str) and re.fullmatch(r"[0-9a-f]{64}", digest),
                     f"Invalid digest for {name}")
            _require(path.is_file(), f"Missing pinned file: {name}")
            _require(_sha(path) == digest, f"Changed pinned file: {name}")
        freeze = _read(ROOT / archive / "freeze.json")
        expected.update(freeze["sources"])
        expected.update(f"{archive}/{name}" for name in freeze.get("records", ()))
        _require(expected <= files.keys(), f"Archive sources or records missing from inventory for {family}")
    return index


def _child(family):
    """Invoke just the existing data replay in a fresh Python process."""
    folder = ROOT / _archive(family)
    sys.path.insert(0, str(folder.parent))
    if family == "pulse":
        from pulse_protocol import replay
        return replay(folder)
    if family == "maxwell":
        from mx_protocol import replay
        return replay(folder)
    if family == "burgers":
        import wave_study
        return wave_study.p.replay(folder, wave_study.WAVES)
    if family == "euler":
        from ew_audit import replay
        return replay(folder)
    raise ReplayError(f"Unknown replay family: {family}")


def _run_family(family):
    result = subprocess.run([sys.executable, "-B", "-I", str(Path(__file__).resolve()), "--replay-family", family],
                            cwd=ROOT, capture_output=True, text=True)
    _require(result.returncode == 0,
             f"{family} replay failed (exit {result.returncode}): {(result.stderr or result.stdout).strip()}")
    return _decode(result.stdout)


def _checked_times(family, archive, paired):
    """Check raw sample counts and both run orders, including every control row."""
    logs = [_read(ROOT / archive / f"run-{i}.json") for i in (1, 2)]
    per_order = 2 if family == "euler" else 12
    batch = {"pulse": 512, "maxwell": 1, "burgers": 128, "euler": 1}[family]
    providers = ("generated", "public") if family == "euler" else ("ck", "other")
    expected = (Counter({(800, "public", first): per_order for first in providers}) if family == "euler"
                else Counter({(selector, baseline, first): per_order
                              for _, selector, _ in CASES[family]
                              for baseline in BASELINES[family] for first in providers}))
    groups = {k: [] for k in providers}
    ratios = []
    for i, log in enumerate(logs, 1):
        _require(log["complete"] is True and log["run"] == i, f"Unfinished process: {family} {i}")
        seen = Counter()
        for row in log["pairs"]:
            values = {provider: row[provider]["ns"] for provider in providers}
            _require(all(type(ns) is int and ns > 0 for ns in values.values()),
                     f"Invalid measurement: {family} {i}")
            if family == "euler":
                order = row["order"]
                _require(sorted(order) == list(providers), f"Bad Euler pair order: {order}")
                first = order[0]
                ratio = values["public"] / values["generated"]
                groups[first].append(ratio)
                ratios.append(ratio)
                seen[800, "public", first] += 1
            else:
                seen[row[SELECTORS[family]], row["baseline"], row["first"]] += 1
                if family == "pulse":
                    _require(all(row[k]["count"] == batch for k in providers), "Invalid pulse batch size")
        _require(seen == expected, f"Wrong number of pairs or orders: {family} process {i}")

    total = sum(len(log["pairs"]) for log in logs) * 2 * batch
    if family == "euler":
        _require(_encode(paired["paired_ratios"]) == _encode(ratios)
                 and _encode(paired["median"]) == _encode(statistics.median(ratios))
                 and _encode(paired["range"]) == _encode([min(ratios), max(ratios)])
                 and _encode(paired["order_medians"]) == _encode({k: statistics.median(g) for k, g in groups.items()}),
                 "Euler ratios, summary or order medians differ")
        _require(sum(p["verified_solves"] for p in paired["processes"]) == total, "Euler solve count differs")
    else:
        _require(paired["measured_solves"] == total, f"Wrong recorded solve count: {family}")
    return {"processes": 2, "pairs_per_process": 2 * per_order, "per_order_in_each_process": per_order,
            "pairs": 4 * per_order, "solves_per_timed_call": batch,
            "solves": 8 * per_order * batch}, total


def _numerical(family, selector, paired):
    series = ROOT / _series(family)
    folder = ROOT / _archive(family)
    if family == "pulse":
        tests = _read(folder / "accuracy.json")
        suite = _read(folder / "reproducibility.json")["suite"]["data"]
        cases = {r["name"]: r for r in suite["cases"]}
        _require(suite["passed"] is True and len(cases) == len(tests) == suite["case_count"] == 17,
                 "Pulse accuracy suite failed")
        agree = all(cases[r["name"]]["lean_float_bits_equal"] is True
                    and cases[r["name"]]["wave1_bits_equal"] is True
                    and cases[r["name"]]["trace_sha256"] == r["generated_sha256"] == r["wave1_sha256"]
                    and r["wave1_gap"] == 0 for r in tests)
        _require(agree and all(0 <= r["adapted_gap"] <= 1e-11 for r in tests), "Pulse accuracy gate")
        for row in cases.values():
            for metric, limit in [("field_gap","field"), ("mean_drift","mean"), ("range_excess","range"), ("tv_growth","tv")]:
                _require(row["max_"+metric] <= suite[limit+"_tolerance"], "Pulse " + metric)
        return {"archived_cases": len(tests), "generated_handwritten_and_lean_bit_agreement": agree,
                "public_max_gap_all_accuracy_cases": max(r["adapted_gap"] for r in tests),
                "public_gap_limit": 1e-11, "plan_steps": 143}
    if family == "maxwell":
        tests = _read(series / "verification.json")
        preflight = next(r for r in _read(folder / "preflight.json")
                         if (r["n"], r["method"]) == (selector, "projected"))
        axes = _read(series / "dyadic.json")["axes"]
        _require([(r["axis"],r["entries"]) for r in axes] == [("x",38808),("y",38808)]
                 and tests["passed"] is True and tests["case_count"] == len(tests["cases"]) == 13
                 and all(r["passed"] is True for r in tests["cases"])
                 and tests["c_word_mismatches"] == tests["c_nonfinite_words"] == 0
                 and all(0 <= r["max_gap"] < 3e-13 for r in paired["runs"]), "Maxwell accuracy gate")
        return {"archived_cases": tests["case_count"], "native_words": tests["c_words_compared"],
                "lean_float_words": tests["lean_words_compared"], "public_preflight": preflight["accuracy"],
                "public_endpoint_max_gap": max(r["max_gap"] for r in paired["runs"])}
    if family == "burgers":
        tests = _read(series / "verification.json")
        preflight = next(r for r in _read(folder / "preflight.json")
                         if (r["case"], r["n"], r["method"]) == (selector, 128, "adapted"))
        _require(tests["passed"] is True and tests["case_count"] == len(tests["cases"]) == 29
                 and all(r["passed"] is True for r in tests["cases"])
                 and all(tests["exact_totals"][peer][key] == 0 for peer in ("handwritten","lean")
                         for key in ("word_mismatches","zero_sign_differences","nonfinite_words"))
                 and all(0 <= r["max_gap"] <= 1e-10 for r in paired["runs"]), "Burgers accuracy gate")
        return {"archived_cases": tests["case_count"], "archived_steps": tests["full_steps_compared"],
                "lean_float_words": tests["exact_totals"]["lean"]["words_compared"],
                "public_preflight": {k: preflight[k] for k in ("steps", "l1", "linf", "worst")},
                "public_endpoint_max_gap": max(r["max_gap"] for r in paired["runs"])}
    checks = _read(series / "checks.json")
    tests = _read(series / "verification.json")
    grid = checks["grids"][-1]
    _require(_sha(folder / "driver.s") == _read(series / "review.json")["assembly_sha256"]
             and checks["passed"] is True and tests["passed"] is True
             and all(0 <= v <= 5e-8 for v in grid["gaps"].values())
             and all(abs(v) <= 1e-9 for info in grid["paths"].values() for v in info["balance_residual"]),
             "Euler preflight gate")
    return {"grids": [r["side"] for r in checks["grids"]],
            "small_cases": len(checks["small"]["runs"]), "component_replays": len(tests["components"]),
            "public_component_gap_limit": tests["component_tolerance"],
            "endpoint_gap_limit": 5e-8, "endpoint_gaps": grid["gaps"],
            "endpoint_gaps_against_R38": grid["against_R38"],
            "balance_limit": 1e-9, "preflight_800": grid["paths"]}


def _euler_timing(paired):
    times = paired["individual_ns"]
    generated = [row["generated"] for row in times]
    public = [row["public"] for row in times]
    return {"median": paired["median"], "range": paired["range"],
            "order_medians": paired["order_medians"], "paired_ratios": paired["paired_ratios"],
            "individual_ns": times, "loads": paired["loads"], "processes": paired["processes"],
            "first_to_last_ratio_change": paired["paired_ratios"][-1] - paired["paired_ratios"][0],
            "generated_time_range_s": [min(generated) / 1e9, max(generated) / 1e9],
            "public_time_range_s": [min(public) / 1e9, max(public) / 1e9],
            "generated_first_last_s": [generated[0] / 1e9, generated[-1] / 1e9]}


def build_report():
    """Verify all four studies and return their portable archive report."""
    index = load_index()
    rows = []
    verified = {}
    for family in FOLDERS:
        archive = _archive(family)
        paired_path = f"{archive}/paired.json"
        if family == "pulse":
            # Check the recorded numerical verdict before checking the historical digest.
            suite = _read(ROOT / archive / "reproducibility.json")["suite"]["data"]
            _require(suite["passed"] is True, "Pulse accuracy suite failed")
        paired = _run_family(family)
        _require(_encode(paired) == _encode(_read(ROOT / paired_path)),
                 f"{family} replay differs from archived statistics")
        samples, total = _checked_times(family, archive, paired)
        studies = (paired if family == "euler" else paired["conditions"])
        if family != "euler":
            labels = {"wave1": "Existing wave1", "adapted": "CK-adapted public components"} if family == "pulse" else {}
            selector_key = SELECTORS[family]
            wanted = [(v, labels.get(b, b)) for _, v, _ in CASES[family] for b in BASELINES[family]]
            _require([(r[selector_key], r["baseline"]) for r in studies] == wanted,
                     f"Changed archived conditions or baselines: {family}")
        evidence = [paired_path, f"{archive}/freeze.json", f"{archive}/run-1.json", f"{archive}/run-2.json",
                    *(f"{_series(family)}/{name}" for name in EVIDENCE[family]), PROOF_FILES[family]]
        verified[family] = {"archived_condition_count": 1 if family == "euler" else len(studies),
                            "archived_measured_solves": total, "file_count": len(index["families"][family]["files"]),
                            "original_decisions": ([{"decision": paired["decision"]}] if family == "euler" else
                                                   [{k: r[k] for k in (selector_key, "baseline", "decision")}
                                                    for r in studies])}
        for name, selector, condition in CASES[family]:
            if family == "euler":
                selected = paired
                ratios = _euler_timing(paired)
            else:
                baseline = labels.get(PUBLIC[family], PUBLIC[family])
                selected = next(r for r in studies if (r[selector_key], r["baseline"]) == (selector, baseline))
                ratios = {"per_process": selected["runs"], "margin": paired["margin"]}
            method = METHODS[family]
            if family == "burgers":
                boundary = "The sine uses periodic boundaries." if selector.startswith("sine_") else (
                    "The pulse uses copied outflow boundaries.")
                method = f"{method} {boundary}"
            rows.append({"id": name, "family": family, "condition": condition, "selector": selector,
                         "comparator": COMPARATORS[family], "adapter": ADAPTERS[family],
                         "decision": selected["decision"], "samples": samples, "ratios": ratios,
                         "method_assumptions": method, "evidence": evidence,
                         "numerical_checks": _numerical(family, selector, selected),
                         "proof_scope": PROOFS[family]})
    # Check the evidence again before publishing so a concurrent edit cannot silently
    # move the displayed rows away from the inventory that passed validation.
    _require(load_index() == index, "Inventory changed during replay")
    return {"schema_version": 1, "rows": rows, "families": verified, "inventory": INDEX,
            "inventory_sha256": _sha(ROOT / INDEX), "trust_boundary": TRUST,
            "scope": SCOPE, "unavailable": list(UNAVAILABLE)}


def _markdown(report, output):
    def link(name):
        path = Path(os.path.relpath(ROOT / name, output.resolve())).as_posix()
        return f"[{PurePosixPath(name).name}](<{path}>)"

    def ratio(row):
        r = row["ratios"]
        if row["family"] == "euler":
            start,end = r["generated_first_last_s"]
            return (f"CK {start:.3f} to {end:.3f} s from first to last. "
                    f"{r['median']:.4f}× (range {r['range'][0]:.4f}–{r['range'][1]:.4f}×). "
                    f"Generated first {r['order_medians']['generated']:.4f}×. "
                    f"Public first {r['order_medians']['public']:.4f}×.")
        parts = []
        for p in r["per_process"]:
            suffix = ""
            if "interval_95" in p:
                lo, hi = p["interval_95"]
                suffix = f" ({lo:.4f}–{hi:.4f}×)"
            parts.append(f"{p['paired_median']:.4f}×{suffix}")
        return " / ".join(parts)

    def numerical_summary(row):
        data = row["numerical_checks"]
        f = row["family"]
        if f == "pulse":
            return f"{data['archived_cases']} cases. Public max gap {data['public_max_gap_all_accuracy_cases']:.2e}."
        if f == "maxwell":
            return f"{data['archived_cases']} cases. Public endpoint max gap {data['public_endpoint_max_gap']:.2e}."
        if f == "burgers":
            return f"{data['archived_cases']} cases. Public timed-field max gap {data['public_endpoint_max_gap']:.2e}."
        gaps = data["endpoint_gaps"]
        return f"{data['small_cases']} small cases and four grids. Preflight used {data['preflight_800']['generated']['steps']} steps. Conserved gap {gaps['conserved']:.2e}."

    lines = ["# Local wave benchmark replay", "", report["scope"], "", report["trust_boundary"],
             "", "Ratios divide the comparator time by generated CK time. The first eight rows show "
             "the median and 95% interval for each of two processes. The Euler row shows its "
             "overall median, range and order medians.", "",
             "| Condition and comparator | Ratios and decision | Pairs | Method and numerical evidence | Real proof scope |",
             "|---|---|---:|---|---|"]
    for row in report["rows"]:
        links = ", ".join(map(link, row["evidence"]))
        n = row["samples"]["pairs"]
        lines.append(f"| {row['condition']}. {row['comparator']} | {ratio(row)} · {row['decision']} | {n} | "
                     f"{row['method_assumptions']} {numerical_summary(row)} {links} | {row['proof_scope']} |")
    euler = next(r["ratios"] for r in report["rows"] if r["family"] == "euler")
    start, end = euler["generated_first_last_s"]
    lines.extend(["", "## Euler timing drift", "",
                  f"Generated time rose from {start:.3f} s in the first pair to {end:.3f} s in the last pair. "
                  f"The paired ratio changed from {euler['paired_ratios'][0]:.4f}× "
                  f"to {euler['paired_ratios'][-1]:.4f}×. These observations use all pairs.",
                  "", "The load averages cover one, five and fifteen minutes.", ""])
    for i, (before, after) in enumerate(euler["loads"], 1):
        start, end = (" / ".join(f"{x:.2f}" for x in v) for v in (before, after))
        lines.append(f"- Process {i} started at {start} and ended at {end}.")
    lines.extend(["", "## Unavailable", "", ", ".join(report["unavailable"]).capitalize() + ".", "",
                  "## Repeat the checks", "",
                  "- Run the archive replay with `python3 -B tools/check_wave_benchmarks.py --output PATH`.",
                  "- Run the archive and mutation tests with `python3 -B -m unittest discover -s tools -p test_wave_benchmarks.py`.",
                  "- See the repository replay guide for the separate live Lean and native checks. "
                  + link("docs/REPLAY.md"), ""])
    return "\n".join(lines)


def _publish(output, report):
    # Write both files on the destination filesystem before installing the result.
    with tempfile.TemporaryDirectory(prefix=".wave-replay-", dir=output.parent) as temporary:
        scratch = Path(temporary) / "result"
        scratch.mkdir()
        (scratch / "results.json").write_text(json.dumps(report, indent=2, ensure_ascii=False,
                                                         sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
        (scratch / "README.md").write_text(_markdown(report, output), encoding="utf-8")
        if os.path.lexists(output):
            raise FileExistsError(f"Output already exists: {output}")
        scratch.rename(output)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    args = parser.add_mutually_exclusive_group(required=True)
    args.add_argument("--output", type=Path)
    args.add_argument("--replay-family", choices=FOLDERS, help=argparse.SUPPRESS)
    options = parser.parse_args(argv)
    if options.replay_family:
        print(_encode(_child(options.replay_family)))
        return 0
    output = options.output.absolute()
    if os.path.lexists(output):
        print(f"{parser.prog}: output already exists: {output}", file=sys.stderr)
        return 2
    try:
        _publish(output, build_report())
    except (OSError, ValueError, TypeError, KeyError, IndexError, StopIteration) as error:
        print(f"{parser.prog}: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
