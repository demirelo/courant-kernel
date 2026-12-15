#!/usr/bin/env python3
"""Run or review one phase of the frozen fused AD3 benchmark."""

import argparse
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ORIGINAL = HERE.parent / "ad3_time"
sys.path.insert(0, str(ORIGINAL))
import run as original


require = original.require
PHASES = {"training": ((1, 4, 16, 64), (42131, 85703)), "holdout": ((2, 8, 32), (51787, 93427))}
SOURCE = "solver/ck_ad3.c"
GENERATOR = "tools/fuse_ad3.py"
SELECTOR = "tools/select_ad3.py"
RENDERED = "$BUILD/ck_ad3_fused.c"
ACCURACY = "benchmarks/lanyon/ad3_fused/accuracy.json"
ACCURACY_DRIVER = "benchmarks/lanyon/ad3_fused/run.py"
NATIVE_PARITY = "benchmarks/lanyon/ad3_fused/native_parity.c"
ORIGINAL_MANIFEST = str(original.FREEZE.relative_to(ROOT))
PLAN = str((HERE / "PLAN.md").relative_to(ROOT))
ENTRY = str(Path(__file__).resolve().relative_to(ROOT))
FREEZE = HERE / "frozen-manifest.json"
TRAINING_PAIRS = HERE / "training-paired-m4-max.json"
SELECTION = HERE / "selection.json"
FREEZE_PATHS = original.FREEZE_PATHS | {ORIGINAL_MANIFEST, ACCURACY, ACCURACY_DRIVER, NATIVE_PARITY, PLAN, ENTRY,
                                        GENERATOR, SELECTOR, "docs/AD3-FUSED-PRD.md", "benchmarks/lanyon/inventory.py"}

old_freeze = original.freeze
old_read_accuracy = original.read_accuracy
old_build_commands = original.build_commands
old_build = original.build
old_evidence = original.evidence
original_training_cases = original.CASES


def schedule(phase):
    steps, seeds = PHASES[phase]
    groups = dict.fromkeys((n, tensor) for n, tensor, _ in original_training_cases)
    return tuple((n, tensor, k) for n, tensor in groups for k in steps), seeds


def verify_frozen(phase):
    data = FREEZE.read_bytes()
    manifest = json.loads(data)
    require(manifest["format"] == "ck-ad3-fused-timing-freeze-v1" and manifest["accuracy"] == ACCURACY
            and set(manifest["files"]) == FREEZE_PATHS, "Incomplete or unexpected fused source freeze")
    for path, expected in manifest["files"].items():
        require(original.sha((ROOT / path).read_bytes()) == expected, f"Fused timing source changed: {path}")
    old, old_sha = old_freeze()
    require(manifest["files"][ORIGINAL_MANIFEST] == old_sha and all(manifest["files"][name] == digest
                                                                    for name, digest in old["files"].items()),
            "Fused freeze differs from the original frozen inputs")
    shared = ("compiler", "flags", "public_diagnostic_flags", "pins", "python_version", "numpy_version", "public_probe")
    require(all(manifest[name] == old[name] for name in shared), "Fused build changes the original compiler, pins or fixtures")
    plan = {name: {"seeds": list(schedule(name)[1]), "cases": [list(case) for case in schedule(name)[0]]}
            for name in PHASES}
    require(manifest["schedules"] == plan and phase in plan, "Fused schedule differs from the specification")
    rendering = manifest["rendering"]
    require(rendering["generator_sha256"] == manifest["files"][GENERATOR]
            and rendering["input_sha256"] == manifest["files"][SOURCE], "Rendered source provenance differs from freeze")
    return manifest, original.sha(data)


def render(manifest):
    generator = original.load_module("ck_fused_ad3_generator", ROOT / GENERATOR)
    rendered = generator.render().encode("utf-8")
    require(original.sha(rendered) == manifest["rendering"]["generated_sha256"], "Generated C digest differs from freeze")
    return rendered


def accuracy(manifest, phase, previous):
    ledger = json.loads((ROOT / ACCURACY).read_bytes())
    require(ledger["status"] == "pass" and ledger["manifest_sha256"] == manifest["files"]["benchmarks/lanyon/upstream.json"]
            and ledger["original_accuracy_sha256"] == manifest["files"][original.ACCURACY_PATH]
            and ledger["generated_sha256"] == manifest["rendering"]["generated_sha256"]
            and ledger["python_version"] == manifest["python_version"], "Independent fused ledger has different inputs")
    required_sources = {SOURCE, GENERATOR, NATIVE_PARITY, original.AD3_FFT, "solver/ck_ad3.h", "solver/ck_ad3_internal.h",
                        str(original.ANALYSIS.relative_to(ROOT) / "fixture.py"),
                        str(original.ANALYSIS.relative_to(ROOT) / "public_adapter.c"),
                        str(original.ANALYSIS.relative_to(ROOT) / "public_adapter.h")}
    sources = ledger["source_sha256"]
    require(required_sources <= set(sources) and all(manifest["files"].get(path) == digest for path, digest in sources.items()),
            "Independent fused ledger does not bind all compiled inputs")
    verify_native_controls(ledger, manifest)
    steps, _ = schedule(phase)
    rows = ledger[phase]
    indexed = {(row["config"]["n"], row["tensor"], row["config"]["steps"]): row for row in rows}
    require(len(rows) == len(indexed) == len(steps) and set(indexed) == set(steps), "Missing or duplicate parity cases")
    fields = {"config", "initial_sha256", "reference_sha256"}
    work = {name for name, _ in original.Stats._fields_} | {"status", "output_sha256", "public_setup_impulses"}
    providers = {"direct", "fourier", "public_derived"}
    for key, row in indexed.items():
        candidates = [row["original_paths"], row["reverse_paths"]["original"], row["reverse_paths"]["fused"]]
        if phase == "training":
            prior = previous[key]
            require(all(row[field] == prior[field] for field in fields), "Training input or reference differs from v1")
            candidates.append(prior["paths"])
        require(set(row["paths"]) == providers and all(set(candidate) == providers for candidate in candidates),
                "Wrong parity provider set")
        for name, path in row["paths"].items():
            require(all(all(path[field] == candidate[name][field] for field in work) for candidate in candidates),
                    f"Output or work differs between builds for {key}, {name}")
    return indexed


def verify_native_controls(ledger, manifest):
    parity = original.load_module("ck_fused_ad3_parity", ROOT / ACCURACY_DRIVER)
    rows = ledger["native_cases"]
    parity.validate_native_coverage(rows)
    require(len(rows) == 154 and ledger["native_coverage"] == {
        "cases_per_build_and_order": 154, "mixed_masks": list(range(8)), "mask_grids": [4, 5, 8, 9],
        "layouts": ["disjoint", "exact", "partial"],
    }, "Native parity control totals differ")
    failures = {"non_power_two_forced": 5, "fft_allocation_forced": 6, "reject_nonfinite": 7,
                "reject_magnitude": 7, "reject_tensor": 3, "reject_steps": 8}
    for row in rows:
        actual = {name: value for name, value in row.items() if name not in ("original_work", "reverse_work")}
        candidates = [row["original_work"], *row["reverse_work"].values()]
        require(set(row["reverse_work"]) == {"original", "fused"}
                and all(parity.portable_metadata(actual) == parity.portable_metadata(candidate) for candidate in candidates)
                and row["status"] == failures.get(row["case"], 0), "Native control output, work or status differs")
        require(row["cells"] == row["n"]**3 and all(0 <= data["peak_heap_bytes"] <= 128 * row["cells"] + 65536
                                                   for data in (actual, *candidates)), "Native control workspace is invalid")
    order = None
    for backend, sha in (("original", manifest["files"][SOURCE]), ("fused", manifest["rendering"]["generated_sha256"])):
        normal, reversed_build = (ledger["builds"][backend][direction] for direction in ("forward", "reverse"))
        require(normal["effective_solver_sha256"] == reversed_build["effective_solver_sha256"] == sha
                and normal["link_order"][::-1] == reversed_build["link_order"]
                and (order is None or normal["link_order"] == order), "Parity build provenance or link reversal differs")
        order = normal["link_order"]


def fused_build_commands(seed, pins):
    commands, link_order = old_build_commands(seed, pins)
    require(commands[0][-4:] == ["-c", SOURCE, "-o", "$BUILD/repeated.o"],
            "Original build recipe no longer selects the expected source")
    commands[0][-3] = RENDERED
    return commands, link_order


def fused_build(tmp, source_dir, seed, manifest):
    rendered = render(manifest)
    path = tmp / Path(RENDERED).name
    with path.open("xb") as target:
        target.write(rendered)
    lib, record = old_build(tmp, source_dir, seed, manifest)
    actual = original.sha(path.read_bytes())
    require(actual == manifest["rendering"]["generated_sha256"], "Generated C changed during build")
    record["replacement_translation_unit_sha256"] = actual
    return lib, record


def fused_evidence(manifest, manifest_sha, phase, selection=None):
    return {**old_evidence(manifest, manifest_sha), "phase": phase, "selection_sha256": selection,
            "generated_source_sha256": manifest["rendering"]["generated_sha256"]}


def verify_selection(manifest, manifest_sha):
    require(TRAINING_PAIRS.is_file() and SELECTION.is_file(), "Freeze the reviewed training selection before holdout timing")
    training = json.loads(TRAINING_PAIRS.read_bytes())
    require(training["mode"] == "timing" and training["all_timed_calls_verified"] is True
            and training["source_evidence"] == fused_evidence(manifest, manifest_sha, "training"),
            "Training report does not match the fused freeze")
    selector = original.load_module("ck_fused_ad3_selector", ROOT / SELECTOR)
    raw = SELECTION.read_bytes()
    require(raw == selector.encode(selector.predict(TRAINING_PAIRS)), "Selection differs from the frozen training rule")
    return original.sha(raw)


def install(phase, check_only):
    manifest, manifest_sha = verify_frozen(phase)
    previous, _ = old_freeze()
    previous_accuracy = old_read_accuracy(previous)
    uses_selection = phase == "holdout" and not check_only
    selection = verify_selection(manifest, manifest_sha) if uses_selection else None

    def check_freeze():
        current, current_sha = verify_frozen(phase)
        require(current_sha == manifest_sha, "Fused freeze changed during replay")
        if uses_selection:
            require(verify_selection(current, current_sha) == selection, "Holdout selection changed during replay")
        render(current)
        return current, current_sha

    def phase_evidence(current, current_sha):
        return fused_evidence(current, current_sha, phase, selection)

    def read_phase_accuracy(current):
        return accuracy(current, phase, previous_accuracy)

    original.freeze = check_freeze
    original.evidence = phase_evidence
    original.read_accuracy = read_phase_accuracy
    original.build_commands = fused_build_commands
    original.build = fused_build
    original.CASES, original.SEEDS = schedule(phase)
    return manifest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("run", "review"))
    parser.add_argument("--phase", required=True, choices=PHASES)
    args, forwarded = parser.parse_known_args()
    manifest = install(args.phase, "--check-only" in forwarded)
    sys.argv[1:] = forwarded
    if args.action == "run":
        return original.main()

    import review

    reviewed_read_report = review.read_report

    def read_report(*parts):
        report, digest = reviewed_read_report(*parts)
        require(report["build"]["replacement_translation_unit_sha256"] == manifest["rendering"]["generated_sha256"],
                "Timing archive compiled a different generated source")
        return report, digest

    review.read_report = read_report
    return review.main()


if __name__ == "__main__":
    raise SystemExit(main())
