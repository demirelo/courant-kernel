"""Independent checks of the periodic accuracy controls."""

from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import matrix_accuracy as accuracy


class Controls(unittest.TestCase):
    def test_centered_against_fourier_symbol(self):
        # For a positive unit speed the interface uses the left trace.
        n = 32
        angle = 2 * np.pi / n
        shift = np.exp(1j * angle)
        q = np.exp(1j * angle * np.arange(n))
        for dimension in (1, 2):
            increment = (
                dimension * 0.25 * (1 / shift - 1) * (1 + (shift - 1 / shift) / 4)
            )
            expected = q * (1 + increment + increment**2 / 2) ** n
            actual = accuracy.unlimited(q.real[:, None], [np.eye(1)] * dimension)
            np.testing.assert_allclose(actual[:, 0], expected.real, atol=2e-14, rtol=0)

    def test_stationary(self):
        for error in (0.0, 2**-32):

            def solve(nx, ny, steps, sx, sy, q, out, *ignored):
                count = (nx * ny * 3,)
                np.ctypeslib.as_array(out, shape=count)[:] = (
                    np.ctypeslib.as_array(q, shape=count) + error
                )
                return 0

            self.assertEqual(
                accuracy.stationary(solve, [0, 0, 1])["passed"], error == 0
            )

    def test_failed_solve_and_mass(self):
        row = accuracy.errors(lambda *args: 3, [np.eye(1)], [1], np.ones(1), 1, 32)
        self.assertEqual(row["status"], 3)
        self.assertIn("failure", row)
        for failure in (row, dict(mass_drift=1.01e-11)):
            table = [
                dict(limited=1 / n**2, centered=1 / n**2, mass_drift=0)
                for n in accuracy.SIZES
            ]
            table[0].update(failure)
            if "failure" in failure:
                table[0] = failure
            with (
                patch.object(accuracy, "build", return_value=(None, "")),
                patch.object(accuracy, "errors", side_effect=table),
            ):
                self.assertFalse(
                    accuracy.study({"matrices": [[[1]]]}, [([1], [1], 1)], None)[
                        "passed"
                    ]
                )

    def test_bad_mode(self):
        with self.assertRaisesRegex(ValueError, "eigenpair"):
            accuracy.errors(None, [np.eye(1)], [1], np.ones(1), -1, 32)

    def test_orders_and_monotonicity(self):
        good = [1, 0.25, 0.0625, 0.015625]
        for method, values, accepted in [
            ("limited", good, True),
            ("limited", [1, 1, 0.0625, 0.015625], False),
            ("limited", [1, 0.25, 0.0625, 0.021], False),
            ("centered", [1, 0.25, 0.0625, 0.017], False),
        ]:
            table = [dict(limited=x, centered=x, mass_drift=0.0) for x in good]
            for row, value in zip(table, values, strict=True):
                row[method] = value
            with (
                patch.object(accuracy, "build", return_value=(None, "")),
                patch.object(accuracy, "errors", side_effect=table),
            ):
                result = accuracy.study({"matrices": [[[1]]]}, [([1], [1], 1)], None)
                self.assertEqual(result["passed"], accepted)


if __name__ == "__main__":
    unittest.main()
