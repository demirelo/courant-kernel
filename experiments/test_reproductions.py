#!/usr/bin/env python3
"""Acceptance checks for the committed numerical reproductions."""

from pathlib import Path
import sys
import unittest


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import reproduce  # noqa: E402
import analyze_telemetry  # noqa: E402


class ReproductionTests(unittest.TestCase):
    def test_scenario_matrix_and_invariants(self) -> None:
        runs = reproduce.exact_runs() + reproduce.float_runs()
        reproduce.validate_runs(runs)
        self.assertEqual(len(runs), 9)
        self.assertEqual(sum(run.arithmetic == "exact-rational" for run in runs), 5)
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


if __name__ == "__main__":
    unittest.main()
