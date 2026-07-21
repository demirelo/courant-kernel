#!/usr/bin/env python3
"""Acceptance checks for the committed numerical reproductions."""

from pathlib import Path
import copy
import sys
import tempfile
import unittest


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import reproduce  # noqa: E402
import analyze_telemetry  # noqa: E402


class ReproductionTests(unittest.TestCase):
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
            with self.assertRaisesRegex(ValueError, "frozen 44-column schema"):
                analyze_telemetry.load_csv(path, analyze_telemetry.PRIMARY_HEADERS)

    def test_process_header_is_exact(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "bad.csv"
            path.write_text(",".join(reversed(analyze_telemetry.PROCESS_HEADERS)) + "\n")
            with self.assertRaisesRegex(ValueError, "frozen 21-column schema"):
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
        next(row for row in mutated if row["event_id"] == target)["role"] = "PersonName"
        with self.assertRaisesRegex(ValueError, "invalid process recording_mode/role"):
            analyze_telemetry.validate_process(mutated)


if __name__ == "__main__":
    unittest.main()
