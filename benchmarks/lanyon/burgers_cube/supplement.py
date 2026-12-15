"""Supplement the frozen cube audit without changing the measured build."""

import argparse
import ctypes as ct
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import struct
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

import fixtures
import native
import reference
import verify


def plain_solve(lib, provider, cfg, initial, *, sentinel=np.nan):
    out = np.full_like(initial, sentinel)
    stats = native.Stats()
    before = native.field_sha256(initial)
    solve = getattr(lib, native.PROVIDERS[provider])
    status = solve(ct.byref(cfg), native.pointer(initial), native.pointer(out), ct.byref(stats), native.Observer(), None)
    native.require(before == native.field_sha256(initial), f"Plain {provider} modified the caller's input")
    return status, out, stats


def compare_plain_observed(lib, provider, cfg, initial, evidence, observed):
    status, out, stats = plain_solve(lib, provider, cfg, initial)
    observed_bits = observed.view(np.uint64)
    native.require(status == 0 and bool(np.isfinite(out).all()), f"Plain {provider} failed on an accuracy input")
    native.require(np.array_equal(out.view(np.uint64), observed_bits), f"Plain and observed {provider} differ in output bits")
    native.require(stats.steps == evidence["steps"] and stats.rhs_evaluations == evidence["rhs_evaluations"]
                   and stats.time == evidence["time"], f"Plain and observed {provider} report different work or time")
    native.require(stats.boundary_mass == stats.first_stage_flux == stats.second_stage_flux == 0.0,
                   "A periodic plain solve reported boundary flux")
    checked = native.field_sha256(out)
    native.require(checked == evidence["final_sha256"], "Plain output digest differs from observed evidence")
    return {"provider": provider, "initial_sha256": evidence["initial_sha256"],
            "plain_sha256": checked, "observed_sha256": evidence["final_sha256"], "output_bits_match": True,
            "plain_status": status, "steps": stats.steps, "rhs_evaluations": stats.rhs_evaluations,
            "observed_frames": evidence["observed_frames"],
            "independent_phase_checks": evidence["phase_checks"] if evidence["max_reference_field_gap"] is not None else None}


def audit_accuracy(lib):
    """Add the supplemental checks to the existing accuracy inputs and configurations."""
    execute = verify.execute
    records = []

    def checked_execute(lib, provider, cfg, initial, *, independent=False, **options):
        evidence, observed, frames = execute(lib, provider, cfg, initial, independent=True, **options)
        row = compare_plain_observed(lib, provider, cfg, initial, evidence, observed)
        records.append(row)
        return evidence, observed, frames

    with patch.object(verify, "execute", checked_execute):
        verified = verify.run_suite(lib)
    cases = [(f"rational-{row['n']}", row) for row in verified["rational_cases"]]
    cases.extend((row["case"], row) for row in verified["cases"])
    cursor = 0
    for name, row in cases:
        for provider, evidence in row["providers"].items():
            record = records[cursor]
            native.require(record["provider"] == provider and record["initial_sha256"] == evidence["initial_sha256"],
                           "Supplemental solve order differs from the accuracy ledger")
            record.update(case=name, n=row["n"], dt=row["dt"])
            phases = record["independent_phase_checks"]
            native.require(set(phases) == {1, 2, 3} and all(data["count"] == row["steps"]
                           and data["max_reference_gap"] <= verify.FIELD_TOL for data in phases.values()),
                           f"{provider} path missed an independent phase comparison")
            cursor += 1
    native.require(cursor == len(records) and verified["case_count"] == 28, "Unexpected accuracy coverage")
    guarded = [p for p in records if p["provider"] == "guarded" and not p["case"].startswith("rational-")]
    native.require(len(guarded) == 28, "Guarded independent reference coverage is incomplete")
    counts = {name: sum(p["provider"] == name for p in records) for name in native.PROVIDERS}
    native.require(counts == {"generated": 32, "guarded": 32, "raw": 4},
                   "Incomplete independent provider checks")
    return {"plain_observed_comparisons": records, "plain_observed_count": len(records),
            "accuracy_case_count": verified["case_count"], "rational_case_count": verified["rational_case_count"],
            "guarded_accuracy_cases": len(guarded),
            "independent_cases_by_provider": counts,
            "guarded_accuracy_max_gap_by_phase": {phase: max(row["independent_phase_checks"][phase]["max_reference_gap"]
                                                               for row in guarded) for phase in (1, 2, 3)}}


def zero_pair_input(axis):
    """Set exactly one direction's reconstructed interface traces to two zeros."""
    native.require(type(axis) is int and 0 <= axis < 3, "Expected physical x, y or z axis")
    q = np.full((4, 4, 4), 0.625)
    neighbor = [1, 1, 1]
    neighbor[reference.AXES[axis]] += 1
    q[1, 1, 1] = q[tuple(neighbor)] = 0.0
    counts = []
    for oriented_axis in reference.AXES:
        low, high = reference.traces(q, oriented_axis)
        right = np.roll(low, -1, axis=oriented_axis)
        counts.append(int(np.count_nonzero((high == 0.0) & (right == 0.0))))
    native.require(counts == [int(k == axis) for k in range(3)], "The zero-pair witness failed to isolate one axis")
    return q, counts


def isolated_zero_solves(lib):
    cfg = native.Config(4, 1, 1 / 64, 1.0)
    cases = []
    for axis in range(3):
        initial, counts = zero_pair_input(axis)
        first = reference.euler(initial, 1 / 16)
        expected = 0.5 * initial + 0.5 * reference.euler(first, 1 / 16)
        sentinel = -0.8125
        failed, raw, _ = plain_solve(lib, "raw", cfg, initial, sentinel=sentinel)
        passed, guarded, stats = plain_solve(lib, "guarded", cfg, initial, sentinel=sentinel)
        native.require(failed == 4 and np.all(raw == sentinel), "Isolated zero pair did not reject without writing")
        native.require(passed == 0 and stats.steps == 1 and stats.rhs_evaluations == 2 and np.isfinite(guarded).all(),
                       "Guarded solve failed on one isolated zero pair")
        gap = verify.max_gap(guarded, expected)
        native.require(gap <= verify.FIELD_TOL, "Guarded isolated zero-pair solution differs from its reference")
        cases.append({"axis": axis, "zero_pair_counts_xyz": counts, "initial_sha256": native.field_sha256(initial),
                      "raw_status": failed, "raw_output_unchanged": True, "guarded_status": passed,
                      "guarded_sha256": native.field_sha256(guarded), "guarded_max_reference_gap": gap})
    return cases


def x_flux_change(q, *, omit_slope=False):
    """Exact x flux differences with either minmod or a deliberately flat stencil."""
    backward = q - np.roll(q, 1, axis=2)
    forward = np.roll(q, -1, axis=2) - q
    same = ((backward > 0) & (forward > 0)) | ((backward < 0) & (forward < 0))
    slope = (Fraction(0) if omit_slope
             else np.where(same, np.where(abs(backward) <= abs(forward), backward, forward), Fraction(0)))
    left, right = q + slope / 2, np.roll(q - slope / 2, -1, axis=2)
    faces = (left**2 + right**2) / 4 - np.maximum(abs(left), abs(right)) * (right - left) / 2
    return faces - np.roll(faces, 1, axis=2)


def checked_exact_stage(state, scale):
    """Compare all three slope stencils before changing the x direction."""
    change = sum(np.swapaxes(x_flux_change(np.swapaxes(state, k, 2)), k, 2) for k in range(3))
    expected = reference.rational_euler(state, scale)[0]
    native.require(np.array_equal(state - scale * change, expected), "Exact slope stencil differs from reference")
    return expected


def wrong_slope(q, scale):
    """Remove x minmod slopes before both Euler stages, using exact fluxes."""
    def flat_x_euler(state):
        correct = checked_exact_stage(state, scale)
        return correct + scale * (x_flux_change(state) - x_flux_change(state, omit_slope=True))

    return (q + flat_x_euler(flat_x_euler(q))) / 2


def wrong_x_neighbor(q, scale):
    # The frozen neighbor mutation acts at the z seam. Relabel x and z to
    # exercise the x seam; exact arithmetic makes directional addition commute.
    wrong = reference.rational_step(q.transpose(2, 1, 0), scale, "neighbor")[0][-1]
    return wrong.transpose(2, 1, 0)


def rational_mutation_controls(lib):
    q = fixtures.rational_initial(5)
    scale = Fraction(1, 16)
    cfg = native.Config(5, 1, float(scale / 5), 1.0)
    oracle = reference.rational_step(q, scale)[0][-1].astype(np.float64)
    native.require(np.array_equal(reference.rational_step(q.transpose(2, 1, 0), scale)[0][-1].transpose(2, 1, 0),
                                 reference.rational_step(q, scale)[0][-1]), "Exact axis permutation is inconsistent")
    status, result, stats = plain_solve(lib, "generated", cfg, q.astype(np.float64))
    native.require(status == 0 and stats.steps == 1 and verify.max_gap(result, oracle) <= verify.RATIONAL_TOL,
                   "Native rational witness disagrees with the unmodified exact oracle")
    evidence = {}
    for name, wrong in (("wrong_x_neighbor", wrong_x_neighbor), ("wrong_x_slope", wrong_slope)):
        alternative = wrong(q, scale).astype(np.float64)
        exact_gap, native_gap = verify.max_gap(alternative, oracle), verify.max_gap(alternative, result)
        native.require(min(exact_gap, native_gap) > 1e-4, f"Rational witness missed {name}")
        evidence[name] = {"native_gap": native_gap, "oracle_gap": exact_gap, "output_sha256": native.field_sha256(alternative)}
    return {"oracle_sha256": native.field_sha256(oracle), "native_max_oracle_gap": verify.max_gap(result, oracle),
            "mutations": evidence}


def float_bits(value):
    return struct.pack(">d", value).hex()


def tiny_nonzero_probes(lib):
    probe = lib.ck_burgers_cube_public_fluctuations
    results = []
    for axis in range(3):
        signs = set()
        for label, tiny in (("least_subnormal", math.ulp(0.0)), ("1e-300", 1e-300)):
            for left, right in ((tiny, -tiny), (-tiny, tiny), (tiny, 0.0), (0.0, tiny),
                                (-tiny, -0.0), (-0.0, -tiny), (tiny, tiny), (-tiny, -tiny)):
                native.require(max(abs(left), abs(right)) > 0.0, "Tiny nonzero test lost its speed")
                output = []
                for guard in (0, 1):
                    minus, plus = ct.c_double(), ct.c_double()
                    probe(axis, guard, left, right, ct.byref(minus), ct.byref(plus))
                    native.require(math.isfinite(minus.value) and math.isfinite(plus.value),
                                   f"Tiny nonzero public pair produced nonfinite fluctuations on axis {axis}")
                    output.append([float_bits(minus.value), float_bits(plus.value)])
                native.require(output[0] == output[1], "Guard changed tiny nonzero fluctuation bits")
                signs.update(output[0])
                results.append({"axis": axis, "scale": label, "input_bits": [float_bits(left), float_bits(right)],
                                "raw_bits": output[0], "guarded_bits": output[1], "bitwise_equal": True})
        native.require({float_bits(0.0), float_bits(-0.0)} <= signs, "Tiny probes did not exercise both zero signs")
    return results


def verify_freeze(library, freeze):
    """Bind the existing binary, pin, source tree and accuracy archive to the timing freeze."""
    import timing

    manifest = json.loads(freeze.read_bytes())
    binary_hash = native.sha256(library)
    native.require(manifest["correctness_passed"] is True, "Timing freeze lacks a passed accuracy archive")
    native.require(library.name == manifest["library"] and binary_hash == manifest["binary_sha256"]
                   == manifest["build"]["library_sha256"], "Supplied library differs from the timing freeze")
    native.require(manifest["sources"] == timing.sources() and manifest["build"]["sources_sha256"] == native.sources(),
                   "Sources differ from the timing freeze")
    validation = freeze.with_name("validation.json")
    native.require(native.sha256(validation) == manifest["validation_sha256"], "Frozen accuracy archive changed")
    pin = freeze.parent / Path(manifest["build"]["public_pin"]["path"]).name
    native.require(native.verified_pin(pin)[1] == manifest["build"]["public_pin"], "Frozen public pin changed")
    return {"mode": "frozen_timing_binary", "freeze_sha256": native.sha256(freeze), "library_sha256": binary_hash,
            "validation_sha256": manifest["validation_sha256"], "build": manifest["build"]}, json.loads(validation.read_bytes())


def verify_archived_hashes(accuracy, frozen):
    expected = [(f"rational-{row['n']}", row) for row in frozen["rational_cases"]]
    expected.extend((row["case"], row) for row in frozen["cases"])
    records = accuracy["plain_observed_comparisons"]
    keys = [(name, row["n"], provider, data["initial_sha256"], data["final_sha256"])
            for name, row in expected for provider, data in row["providers"].items()]
    matching = [(record["case"], record["n"], record["provider"], record["initial_sha256"], record["plain_sha256"])
                for record in records]
    native.require(keys == matching, "The supplemental plain paths differ from the frozen accuracy output digests")
    return len(keys)


def run(library, provenance, frozen=None):
    lib = native.open_library(library)
    accuracy = audit_accuracy(lib)
    archive_comparisons = verify_archived_hashes(accuracy, frozen) if frozen is not None else None
    return {"format": 1, "passed": True, "provenance": provenance, "accuracy": accuracy,
            "matched_frozen_accuracy_hashes": archive_comparisons, "isolated_zero_pairs": isolated_zero_solves(lib),
            "tiny_nonzero_pairs": tiny_nonzero_probes(lib), "rational_mutations": rational_mutation_controls(lib)}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--library", type=Path, help="library from the timing freeze")
    source.add_argument("--source", type=Path, help="build a fresh library from the verified public pin")
    parser.add_argument("--freeze", type=Path, help="defaults to freeze.json next to --library")
    parser.add_argument("--cc", default=os.environ.get("CC", "clang"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    if args.freeze is not None and args.library is None:
        parser.error("--freeze requires --library")
    native.require(not args.output.exists(), f"Archive exists: {args.output}")
    if args.library is not None:
        path = args.library.resolve(strict=True)
        freeze = (args.freeze or path.with_name("freeze.json")).resolve(strict=True)
        provenance, frozen = verify_freeze(path, freeze)
        report = run(path, provenance, frozen)
        native.require(verify_freeze(path, freeze)[0] == provenance, "Timing freeze changed during the supplemental checks")
    else:
        with TemporaryDirectory(prefix="ck-burgers-cube-extra-") as folder:
            path, build = native.build(folder, args.source, args.cc)
            provenance = {"mode": "fresh_native_build", "library_sha256": build["library_sha256"], "build": build}
            report = run(path, provenance)
            native.require(native.sha256(path) == build["library_sha256"] and native.sources() == build["sources_sha256"],
                           "Fresh build changed during the supplemental checks")
    report["supplement_sha256"] = native.sha256(Path(__file__))
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(f"Verified {report['accuracy']['accuracy_case_count']} cube accuracy cases with the plain APIs")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
