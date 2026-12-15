"""Independent controls for advection fixtures, upwind fluxes and gates."""

from fractions import Fraction
import importlib.util
import math
from pathlib import Path
import unittest

import numpy as np

import fixtures
import native
import reference
import verify


def old_fixtures():
    path = Path(__file__).resolve().parents[1] / "burgers_cube" / "fixtures.py"
    spec = importlib.util.spec_from_file_location("frozen_burgers_fixtures", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class AdvectionCubeChecks(unittest.TestCase):
    def test_same_initial_binary64_bytes_as_burgers(self):
        original = old_fixtures()
        for n in fixtures.TIMING_GRIDS:
            for name in fixtures.FIELDS:
                hashes = set()
                initial = fixtures.timing_initial(name, n, 0)
                for variant in fixtures.VARIANTS:
                    a = fixtures.timing_initial(name, n, variant)
                    b = original.timing_initial(name, n, variant)
                    self.assertTrue(a.flags.c_contiguous)
                    self.assertEqual(a.dtype, np.float64)
                    self.assertEqual(native.field_sha256(a), native.field_sha256(b))
                    self.assertTrue(np.array_equal(fixtures.undo_translation(a, variant), initial))
                    hashes.add(native.field_sha256(a))
                self.assertEqual(len(hashes), 25)

    def test_characteristic_sign_in_both_directions_on_each_axis(self):
        n = 16
        for name, init in fixtures.FIELDS.items():
            initial = init(n)
            for axis, index in enumerate(fixtures.STORAGE_AXES):
                for sign in (-1, 1):
                    with self.subTest(name=name, axis=axis, sign=sign):
                        velocity = tuple(float(sign if k == axis else 0) for k in range(3))
                        expected = np.roll(initial, sign * (n // 8), axis=index)
                        actual = fixtures.analytic_final(name, n, velocity)
                        self.assertLessEqual(verify.max_gap(actual, expected), 1e-15)
                        self.assertGreater(verify.max_gap(actual, np.roll(initial, -sign * (n // 8), axis=index)), 0.1)

    def test_shifted_mixed_cell_with_endpoint_antiderivatives(self):
        n, (k, j, i) = 16, (6, 4, 2)
        velocity = fixtures.VELOCITIES["reverse"]
        dx, dy, dz = (v * fixtures.TIME for v in velocity)

        def integral(index, displacement, frequency, antiderivative):
            return n * (antiderivative(frequency * ((index + 1) / n - displacement))
                        - antiderivative(frequency * (index / n - displacement))) / frequency

        cosine = lambda x: -math.cos(2 * math.pi * x) / (2 * math.pi)
        sine = lambda x: math.sin(2 * math.pi * x) / (2 * math.pi)
        expected = 0.5 + (integral(i, dx, 1, cosine) + integral(j, dy, 1, sine) + integral(k, dz, 2, cosine)) / 8
        self.assertAlmostEqual(fixtures.analytic_final("mixed", n, velocity)[k, j, i], expected, places=15)

    def test_periodic_patch_uses_partial_cell_overlap(self):
        n = 5
        dx, dy, dz = Fraction(5, 8), Fraction(-3, 8), Fraction(1, 16)
        def overlap(i, d):
            lo, hi = Fraction(i, n), Fraction(i + 1, n)
            return sum(max(Fraction(0), min(hi, Fraction(1, 2) + d + k) - max(lo, Fraction(1, 4) + d + k))
                       for k in (-1, 0, 1)) * n

        expected = np.array([float(overlap(x, dx) * overlap(y, dy) * overlap(z, dz))
                             for z in range(n) for y in range(n) for x in range(n)]).reshape(n, n, n)
        actual = fixtures.patch_initial(n, tuple(map(float, (dx, dy, dz))))
        self.assertLess(verify.max_gap(actual, expected), 1e-15)
        self.assertAlmostEqual(float(actual.mean()), 1 / 64, places=15)
        self.assertGreater(float(actual[..., 0].max()), 0.0)
        self.assertGreater(float(actual[..., -1].max()), 0.0)
        self.assertTrue(np.any((actual > 0.0) & (actual < 1.0)))

    def test_rational_stages_and_negative_controls(self):
        scale = Fraction(1, 16)
        for n in (1, 2, 3, 5):
            q = fixtures.rational_initial(n)
            for label in ("forward", "reverse", "partial"):
                velocity = fixtures.VELOCITIES[label]
                exact_velocity = tuple(Fraction(a) for a in velocity)
                exact, slopes, _seams = reference.rational_step(q, scale, exact_velocity)
                trial = reference.trajectory(q.astype(np.float64), 1, float(scale), velocity)[0]
                for stage, rounded in zip(exact, trial, strict=True):
                    self.assertEqual(sum(stage.flat), sum(q.flat))
                    self.assertLessEqual(verify.max_gap(stage.astype(float), rounded), 1e-15)
                if n < 3:
                    self.assertEqual(slopes, ([0, 0, 0], [0, 0, 0]))
                if n == 5 and label != "partial":
                    for mutation in ("speed_sign", "seam", "slope"):
                        wrong = reference.rational_step(q, scale, exact_velocity, mutation)[0][-1]
                        self.assertGreater(verify.max_gap(wrong.astype(float), exact[-1].astype(float)), 1e-4)

    def test_convergence_fails_closed_for_bad_order_and_increasing_error(self):
        rows = []
        for n in fixtures.GRIDS:
            for label, velocity in fixtures.VELOCITIES.items():
                for name in fixtures.FIELDS:
                    rows.append({"n": n, "velocity": label, "name": name,
                                 "mean_absolute_errors": dict.fromkeys(verify.eligible(velocity), 1 / n**2)})
        self.assertEqual(verify.convergence(rows)[1], [])
        row = next(row for row in rows if (row["velocity"], row["name"], row["n"]) == ("reverse", "mixed", 64))
        row["mean_absolute_errors"]["raw"] = 0.75 / 32**2
        row["mean_absolute_errors"]["guarded"] = 1.01 / 32**2
        evidence, errors = verify.convergence(rows)
        self.assertEqual({item["provider"] for item in errors}, {"raw", "guarded"})
        self.assertTrue(evidence["reverse"]["mixed"]["raw"]["decreasing"])
        self.assertFalse(evidence["reverse"]["mixed"]["guarded"]["decreasing"])


if __name__ == "__main__":
    unittest.main()
