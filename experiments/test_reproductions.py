#!/usr/bin/env python3
"""Acceptance checks for the committed numerical reproductions."""

from dataclasses import replace
from pathlib import Path
import sys
import unittest


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import reproduce  # noqa: E402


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

    def test_minmod_boundary_runs_have_exact_closed_form_references(self) -> None:
        runs = {run.scenario: run for run in reproduce.exact_runs()}
        expected = {
            "minmod-cfl-endpoint": [
                reproduce.Fraction(-1),
                reproduce.Fraction(2, 3),
                reproduce.Fraction(1),
                reproduce.Fraction(-2, 3),
            ],
            "minmod-cfl-violation": [
                reproduce.Fraction(-9, 8),
                reproduce.Fraction(5, 8),
                reproduce.Fraction(9, 8),
                reproduce.Fraction(-5, 8),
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
            reproduce.Fraction(3, 2),
            reproduce.Fraction(-1, 2),
            reproduce.Fraction(-1, 2),
            reproduce.Fraction(-1, 2),
        ]
        runs[index] = replace(runs[index], final=invalid, reference=invalid)
        with self.assertRaisesRegex(AssertionError, "certified input range"):
            reproduce.validate_runs(runs)


if __name__ == "__main__":
    unittest.main()
