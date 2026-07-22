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
        self.assertEqual(len(runs), 23)
        self.assertEqual(sum(run.arithmetic == "exact-rational" for run in runs), 15)
        self.assertEqual(sum(run.arithmetic == "binary64" for run in runs), 8)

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

    def test_signed_branches_and_small_grid_identities_are_reproduced(self) -> None:
        runs = {run.scenario: run for run in reproduce.exact_runs()}
        self.assertEqual(runs["negative-upwind-branch"].n, 4)
        self.assertEqual(runs["negative-minmod-branch"].n, 4)
        self.assertEqual(runs["negative-combined-branch"].n, 4)
        self.assertEqual(runs["zero-velocity-identity"].n, 2)
        self.assertEqual(runs["zero-time-identity"].n, 1)
        self.assertEqual(runs["zero-velocity-identity"].final, [reproduce.Fraction(1), reproduce.Fraction(-1)])
        self.assertEqual(runs["zero-time-identity"].steps, 0)

    def test_r2_and_r3_witnesses_have_frozen_values(self) -> None:
        runs = {run.scenario: run for run in reproduce.exact_runs()}
        expected = {
            "r2-upwind-witness": [reproduce.Fraction(2), reproduce.Fraction(-1)],
            "r3-diffusion-witness": [reproduce.Fraction(-1), reproduce.Fraction(2)],
            "r3-combined-witness": [reproduce.Fraction(-2), reproduce.Fraction(3)],
        }
        for name, values in expected.items():
            with self.subTest(scenario=name):
                self.assertEqual(runs[name].final, values)
                self.assertEqual(runs[name].reference, values)

    def test_binary64_negative_branches_are_present(self) -> None:
        runs = {run.scenario: run for run in reproduce.float_runs()}
        self.assertLess(runs["periodic-sine-upwind-negative"].nu, 0)
        self.assertLess(runs["periodic-sine-minmod-negative"].nu, 0)

    def test_upwind_convergence_sine_is_under_the_proven_ceiling(self) -> None:
        runs = {run.scenario: run for run in reproduce.float_runs()}
        run = runs["upwind-convergence-sine"]
        self.assertIsNotNone(run.error_ceiling)
        self.assertIsNotNone(run.reference)
        measured = reproduce.max_error(run.final, run.reference)
        # R6 upwind_global_error_bound (no 1/2 factor), M = 1 for u0 = sin:
        # ||e_n||_inf <= (1 + nu) * a * (n*dt) * M * dx
        nu = run.nu
        a = 1.0
        dx = 2.0 * reproduce.math.pi / run.n
        dt = nu * dx / a
        tn = run.steps * dt
        expected_ceiling = (1.0 + nu) * a * tn * 1.0 * dx
        self.assertAlmostEqual(run.error_ceiling, expected_ceiling, places=12)
        self.assertGreater(measured, 0.0)
        self.assertLess(measured, run.error_ceiling)

    def test_upwind_convergence_sine_negative_is_under_the_proven_ceiling(self) -> None:
        runs = {run.scenario: run for run in reproduce.float_runs()}
        self.assertIn("upwind-convergence-sine-negative", runs)
        run = runs["upwind-convergence-sine-negative"]
        self.assertIsNotNone(run.error_ceiling)
        self.assertIsNotNone(run.reference)
        self.assertLess(run.nu, 0)
        measured = reproduce.max_error(run.final, run.reference)
        # R7 upwind_global_error_bound_general (no 1/2 factor), M = 1 for u0 = sin,
        # a = -1: ||e_n||_inf <= (1 + |nu|) * |a| * (n*dt) * M * dx
        abs_a = 1.0
        dx = 2.0 * reproduce.math.pi / run.n
        abs_nu = abs(run.nu)
        dt = abs_nu * dx / abs_a
        tn = run.steps * dt
        expected_ceiling = (1.0 + abs_nu) * abs_a * tn * 1.0 * dx
        self.assertAlmostEqual(run.error_ceiling, expected_ceiling, places=12)
        self.assertGreater(measured, 0.0)
        self.assertLess(measured, run.error_ceiling)

    def test_float_bridge_respects_gamma2_ceiling(self) -> None:
        # The R8 illustrative check passes (all cases within the proven gamma_2*U ceiling).
        reproduce.validate_float_bridge()
        # And it is a genuine, nonzero-margin check on at least one rounding case.
        from fractions import Fraction

        u = Fraction(1, 2 ** 53)
        gamma2 = (2 * u) / (1 - 2 * u)
        nu, x, y = Fraction(0.25), Fraction(0.3), Fraction(0.7)
        w0, w1 = 1 - nu, nu
        q_hat = float(w0 * x) + float(w1 * y)
        error = abs(Fraction(q_hat) - (w0 * x + w1 * y))
        ceiling = gamma2 * max(abs(x), abs(y))
        self.assertGreater(error, 0)
        self.assertLessEqual(error, ceiling)


if __name__ == "__main__":
    unittest.main()
