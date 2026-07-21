#!/usr/bin/env python3
"""Acceptance checks for the committed numerical reproductions."""

from pathlib import Path
import copy
from dataclasses import replace
import sys
import tempfile
import unittest


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import reproduce  # noqa: E402
import analyze_telemetry  # noqa: E402


class ReproductionTests(unittest.TestCase):
    def test_binary64_serialization_canonicalizes_tolerance_zero(self) -> None:
        tolerance = reproduce.BINARY64_TOLERANCE
        self.assertEqual(reproduce.scalar_text(-tolerance), "0")
        self.assertEqual(reproduce.scalar_text(0.0), "0")
        self.assertEqual(reproduce.scalar_text(tolerance), "0")
        self.assertEqual(reproduce.scalar_text(2.1e-13), "2.1e-13")

    def test_scenario_matrix_and_invariants(self) -> None:
        runs = reproduce.exact_runs() + reproduce.float_runs()
        reproduce.validate_runs(runs)
        self.assertEqual(len(runs), 11)
        self.assertEqual(sum(run.arithmetic == "exact-rational" for run in runs), 7)
        self.assertEqual(sum(run.arithmetic == "binary64" for run in runs), 4)

    def test_committed_outputs_are_current(self) -> None:
        expected = reproduce.render_outputs()
        for relative, content in expected.items():
            with self.subTest(path=str(relative)):
                self.assertEqual((HERE / relative).read_bytes(), content)

    def test_telemetry_summary_is_current(self) -> None:
        self.assertEqual(
            (HERE / "results/telemetry-summary.json").read_bytes(),
            analyze_telemetry.render(),
        )

    def test_primary_header_is_exact(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad.csv"
            path.write_text(",".join(analyze_telemetry.PRIMARY_HEADERS + ["unexpected"]) + "\n")
            with self.assertRaisesRegex(ValueError, "header bytes"):
                analyze_telemetry.load_csv(path, analyze_telemetry.PRIMARY_HEADERS)

    def test_process_header_is_exact(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad.csv"
            path.write_text(",".join(reversed(analyze_telemetry.PROCESS_HEADERS)) + "\n")
            with self.assertRaisesRegex(ValueError, "header bytes"):
                analyze_telemetry.load_csv(path, analyze_telemetry.PROCESS_HEADERS)

    def test_quoted_header_bytes_are_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad.csv"
            path.write_text(
                ",".join(f'"{field}"' for field in analyze_telemetry.PRIMARY_HEADERS) + "\n"
            )
            with self.assertRaisesRegex(ValueError, "header bytes"):
                analyze_telemetry.load_csv(path, analyze_telemetry.PRIMARY_HEADERS)

    def test_missing_final_newline_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad.csv"
            path.write_text(",".join(analyze_telemetry.PROCESS_HEADERS))
            with self.assertRaisesRegex(ValueError, "final newline"):
                analyze_telemetry.load_csv(path, analyze_telemetry.PROCESS_HEADERS)

    def test_short_csv_row_is_rejected_before_chain_validation(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad.csv"
            path.write_text(
                ",".join(analyze_telemetry.PROCESS_HEADERS)
                + "\n"
                + ",".join("x" for _ in analyze_telemetry.PROCESS_HEADERS[:-1])
                + "\n"
            )
            with self.assertRaisesRegex(ValueError, "row width"):
                analyze_telemetry.load_csv(path, analyze_telemetry.PROCESS_HEADERS)

    def test_primary_categorical_mutation_is_rejected(self) -> None:
        rows = analyze_telemetry.load_csv(
            analyze_telemetry.PRIMARY, analyze_telemetry.PRIMARY_HEADERS
        )
        active = analyze_telemetry.active_tips(rows, "logical_review_id")
        target = active[0]["event_id"]
        mutated = copy.deepcopy(rows)
        next(row for row in mutated if row["event_id"] == target)["rung"] = "R9"
        with self.assertRaisesRegex(ValueError, "invalid rung/recording_mode"):
            analyze_telemetry.validate_primary(mutated)

    def test_process_categorical_mutation_is_rejected(self) -> None:
        rows = analyze_telemetry.load_csv(
            analyze_telemetry.PROCESS, analyze_telemetry.PROCESS_HEADERS
        )
        active = analyze_telemetry.active_tips(rows, "logical_process_event_id")
        target = active[0]["event_id"]
        mutated = copy.deepcopy(rows)
        next(row for row in mutated if row["event_id"] == target)["recording_mode"] = "simulated"
        with self.assertRaisesRegex(ValueError, "invalid process recording_mode"):
            analyze_telemetry.validate_process(mutated)

    def test_process_role_domain_accepts_non_personal_controller(self) -> None:
        rows = analyze_telemetry.load_csv(
            analyze_telemetry.PROCESS, analyze_telemetry.PROCESS_HEADERS
        )
        active = analyze_telemetry.active_tips(rows, "logical_process_event_id")
        target = active[0]["event_id"]
        next(row for row in rows if row["event_id"] == target)["role"] = "Controller"
        analyze_telemetry.validate_process(rows)

    def test_primary_correction_stable_identity_drift_is_rejected(self) -> None:
        rows = analyze_telemetry.load_csv(
            analyze_telemetry.PRIMARY, analyze_telemetry.PRIMARY_HEADERS
        )
        target = next(row for row in rows if row["supersedes_event_id"])
        target["artifact"] = "mutated-artifact"
        with self.assertRaisesRegex(ValueError, "stable correction identity drift in artifact"):
            analyze_telemetry.validate_primary(rows)

    def test_process_correction_stable_identity_drift_is_rejected(self) -> None:
        rows = analyze_telemetry.load_csv(
            analyze_telemetry.PROCESS, analyze_telemetry.PROCESS_HEADERS
        )
        target = next(row for row in rows if row["supersedes_event_id"])
        target["artifact"] = "mutated-artifact"
        with self.assertRaisesRegex(ValueError, "stable correction identity drift in artifact"):
            analyze_telemetry.validate_process(rows)

    def test_active_release_review_cannot_use_other_category(self) -> None:
        rows = analyze_telemetry.load_csv(
            analyze_telemetry.PROCESS, analyze_telemetry.PROCESS_HEADERS
        )
        template = next(
            row for row in analyze_telemetry.validate_process(rows)
            if row["process_event_kind"] == "release"
        )
        invalid = copy.deepcopy(template)
        invalid["event_id"] = "PE-TEST-RELEASE-REVIEW-001"
        invalid["logical_process_event_id"] = "LP-TEST-RELEASE-REVIEW-001"
        invalid["process_event_kind"] = "other-non-review"
        invalid["audit_gate"] = "other-process-gate"
        invalid["supersedes_event_id"] = ""
        invalid["notes"] = "Misclassified synthetic release review"
        rows.append(invalid)
        with self.assertRaisesRegex(ValueError, "release audit/review requires release category"):
            analyze_telemetry.validate_process(rows)

    def test_historical_release_category_corrections_are_active(self) -> None:
        rows = analyze_telemetry.load_csv(
            analyze_telemetry.PROCESS, analyze_telemetry.PROCESS_HEADERS
        )
        active = analyze_telemetry.validate_process(rows)
        repaired = [
            row for row in rows
            if row["event_id"] in analyze_telemetry.RELEASE_CATEGORY_CORRECTIONS.values()
        ]
        self.assertEqual(len(repaired), 8)
        self.assertTrue(all(row["process_event_kind"] == "release" for row in repaired))
        self.assertTrue(all(row["event_id"] in {tip["event_id"] for tip in active} for row in repaired))

    def test_release_category_exception_does_not_allow_other_identity_drift(self) -> None:
        rows = analyze_telemetry.load_csv(
            analyze_telemetry.PROCESS, analyze_telemetry.PROCESS_HEADERS
        )
        target = next(
            row for row in rows
            if row["supersedes_event_id"] and "release-category" in row["notes"].lower()
        )
        target["model_id"] = "mutated-model"
        with self.assertRaisesRegex(ValueError, "stable correction identity drift in model_id"):
            analyze_telemetry.validate_process(rows)

    def test_superseded_primary_rows_are_still_validated(self) -> None:
        rows = analyze_telemetry.load_csv(
            analyze_telemetry.PRIMARY, analyze_telemetry.PRIMARY_HEADERS
        )
        superseded = {row["supersedes_event_id"] for row in rows if row["supersedes_event_id"]}
        next(row for row in rows if row["event_id"] in superseded)["recording_mode"] = "invalid"
        with self.assertRaisesRegex(ValueError, "invalid rung/recording_mode"):
            analyze_telemetry.validate_primary(rows)

    def test_superseded_process_rows_are_still_validated(self) -> None:
        rows = analyze_telemetry.load_csv(
            analyze_telemetry.PROCESS, analyze_telemetry.PROCESS_HEADERS
        )
        superseded = {row["supersedes_event_id"] for row in rows if row["supersedes_event_id"]}
        next(row for row in rows if row["event_id"] in superseded)["recording_mode"] = "invalid"
        with self.assertRaisesRegex(ValueError, "invalid process recording_mode"):
            analyze_telemetry.validate_process(rows)

    def test_review_cannot_precede_its_creating_amendment(self) -> None:
        rows = analyze_telemetry.load_csv(
            analyze_telemetry.PRIMARY, analyze_telemetry.PRIMARY_HEADERS
        )
        target = next(
            row for row in rows
            if row["statement_id"] == "R2-NONNEG-STENCIL-WEIGHT"
            and row["statement_version"] == "2"
        )
        target["timestamp_utc"] = "2026-07-20T13:00:00Z"
        with self.assertRaisesRegex(ValueError, "precedes its creating amendment"):
            analyze_telemetry.validate_primary(rows)

    def test_new_review_of_superseded_statement_version_is_rejected(self) -> None:
        rows = analyze_telemetry.load_csv(
            analyze_telemetry.PRIMARY, analyze_telemetry.PRIMARY_HEADERS
        )
        creator = next(row for row in rows if row["amendment"] == "creates-v2")
        stale = copy.deepcopy(creator)
        stale["event_id"] = "FE-TEST-STALE-V1-001"
        stale["logical_review_id"] = "LR-TEST-STALE-V1-001"
        stale["defect_ids"] = "TEST-STALE-V1-001"
        stale["defect_class_by_id"] = "TEST-STALE-V1-001=interface-mismatch"
        stale["defect_origin_by_id"] = "TEST-STALE-V1-001=formal-statement-generation"
        stale["defect_severity_by_id"] = "TEST-STALE-V1-001=high"
        stale["supersedes_event_id"] = ""
        rows.append(stale)
        with self.assertRaisesRegex(ValueError, "new review of superseded statement version"):
            analyze_telemetry.validate_primary(rows)

    def test_blank_proof_search_batch_owner_is_rejected(self) -> None:
        rows = analyze_telemetry.load_csv(
            analyze_telemetry.PRIMARY, analyze_telemetry.PRIMARY_HEADERS
        )
        superseded = {row["supersedes_event_id"] for row in rows if row["supersedes_event_id"]}
        target = next(
            row for row in rows
            if row["proof_search_batch_owner"] == "true"
            and row["event_id"] not in superseded
            and not row["supersedes_event_id"]
        )
        target["proof_search_batch_id"] = ""
        with self.assertRaisesRegex(ValueError, "invalid or blank proof-search batch"):
            analyze_telemetry.validate_primary(rows)

    def test_frozen_rung_domain_includes_future_and_bootstrap_values(self) -> None:
        self.assertEqual(
            analyze_telemetry.RUNGS,
            {"CN-00", "R0", "R1", "R2", "R3", "R4", "R5", "R6", "R7"},
        )

    def test_version_creating_amendment_is_retained_through_correction(self) -> None:
        rows = analyze_telemetry.load_csv(
            analyze_telemetry.PRIMARY, analyze_telemetry.PRIMARY_HEADERS
        )
        creator = next(row for row in rows if row["amendment"] == "creates-v2")
        correction = copy.deepcopy(creator)
        correction["event_id"] = "FE-TEST-AMENDMENT-CORRECTION-001"
        correction["supersedes_event_id"] = creator["event_id"]
        correction["amendment"] = "none"
        rows.append(correction)
        with self.assertRaisesRegex(ValueError, "version-creating amendment is not retained"):
            analyze_telemetry.validate_primary(rows)

    def test_unamended_defect_cannot_precede_later_theorem_review(self) -> None:
        rows = analyze_telemetry.load_csv(
            analyze_telemetry.PRIMARY, analyze_telemetry.PRIMARY_HEADERS
        )
        target = next(
            row for row in rows
            if row["rung"] == "R0" and row["audit_gate"] == "operator-sign-off"
        )
        defect_id = "TEST-UNAMENDED-DEFECT-001"
        target.update({
            "outcome": "defect",
            "defect_class": "interface-mismatch",
            "defect_origin": "formal-statement-generation",
            "defect_class_counts": "interface-mismatch=1",
            "defect_origin_counts": "formal-statement-generation=1",
            "defect_ids": defect_id,
            "defect_class_by_id": f"{defect_id}=interface-mismatch",
            "defect_origin_by_id": f"{defect_id}=formal-statement-generation",
            "defect_severity_by_id": f"{defect_id}=high",
            "severity": "high",
            "detection_timing": "pre-proof",
            "amendment": "none",
            "defect_count": "1",
        })
        with self.assertRaisesRegex(ValueError, "unamended defect precedes"):
            analyze_telemetry.validate_primary(rows)

    def test_minmod_boundary_runs_have_exact_closed_form_references(self) -> None:
        runs = {run.scenario: run for run in reproduce.exact_runs()}
        expected = {
            "minmod-cfl-endpoint": [
                reproduce.Fraction(-1), reproduce.Fraction(2, 3),
                reproduce.Fraction(1), reproduce.Fraction(-2, 3),
            ],
            "minmod-cfl-violation": [
                reproduce.Fraction(-9, 8), reproduce.Fraction(5, 8),
                reproduce.Fraction(9, 8), reproduce.Fraction(-5, 8),
            ],
        }
        for name, reference in expected.items():
            with self.subTest(scenario=name):
                self.assertEqual(runs[name].reference, reference)
                self.assertEqual(runs[name].final, reference)
                self.assertEqual(runs[name].row()["max_norm_error"], "0")
                self.assertEqual(runs[name].reference_kind, "closed-form one-step values")

    def test_minmod_endpoint_range_is_checked_independently(self) -> None:
        runs = reproduce.exact_runs() + reproduce.float_runs()
        index = next(
            i for i, run in enumerate(runs) if run.scenario == "minmod-cfl-endpoint"
        )
        invalid = [
            reproduce.Fraction(3, 2), reproduce.Fraction(-1, 2),
            reproduce.Fraction(-1, 2), reproduce.Fraction(-1, 2),
        ]
        runs[index] = replace(runs[index], final=invalid, reference=invalid)
        with self.assertRaisesRegex(AssertionError, "certified input range"):
            reproduce.validate_runs(runs)

    def test_verified_git_abbreviation_canonicalization_is_accepted(self) -> None:
        rows = analyze_telemetry.load_csv(
            analyze_telemetry.PROCESS, analyze_telemetry.PROCESS_HEADERS
        )
        active = analyze_telemetry.validate_process(rows)
        target = next(
            row for row in active
            if row["logical_process_event_id"] == "LP-CN05-GLM-CREDENTIAL-001"
        )
        self.assertEqual(
            target["repository_revision"],
            "cf18b8adf0f7d14cadf5ddb7bc0401894468b55d",
        )


if __name__ == "__main__":
    unittest.main()
