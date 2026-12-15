"""Independent fixture, rational oracle and stability regression tests."""

from fractions import Fraction
import math
import unittest

import numpy as np

import fixtures
import native
import reference
import verify


class AnalyticFixtureTests(unittest.TestCase):
    def test_galilean_phase_and_mean(self):
        n = 32
        unshifted, proof = fixtures.analytic(n, 0.0, fixtures.TIME)
        for b in (-0.5, 0.5):
            shifted, evidence = fixtures.analytic(n, b, fixtures.TIME)
            shift = int(b * fixtures.TIME * n)
            np.testing.assert_allclose(shifted - b, np.roll(unshifted, shift), rtol=0, atol=1e-16)
            self.assertAlmostEqual(math.fsum(shifted) / n, b, places=15)
            self.assertEqual(evidence["checked_cells"], n)
        self.assertEqual(proof["precision_bits"], [192, 256])
        self.assertTrue(proof["rounded_equal"])
        self.assertGreater(proof["max_enclosure_radius"], 0)
        self.assertLess(proof["max_enclosure_radius"], 1e-50)
        np.testing.assert_allclose(unshifted, -unshifted[::-1], rtol=0, atol=1e-16)

    def test_distinct_timing_translations_and_reversal(self):
        hashes = set()
        for n in fixtures.TIMING_GRIDS:
            for name in fixtures.TIMING_NAMES:
                initial = fixtures.timing_initial(name, n)
                for variant in fixtures.VARIANTS:
                    data = fixtures.timing_initial(name, n, variant)
                    np.testing.assert_array_equal(fixtures.undo_translation(data, variant).view(np.uint64),
                                                  initial.view(np.uint64))
                    hashes.add(native.field_sha256(data))
        self.assertEqual(len(hashes), 100)
        with self.assertRaises(ValueError):
            fixtures.timing_initial("positive", 128, 24)


class RationalOracleTests(unittest.TestCase):
    def test_exact_convex_endpoint_and_rounding(self):
        exact = native.Config(2, 1, 0.5, 1/16, 1/4)
        self.assertEqual(verify.exact_bound(exact), [1, 1])
        exact.dt = math.nextafter(exact.dt, math.inf)
        with self.assertRaisesRegex(ValueError, "exact stored step bound"):
            verify.exact_bound(exact)
        self.assertEqual(verify.config(256, 0.5).steps, 729)

    def test_manual_two_cell_euler_step(self):
        q = [Fraction(1, 4), Fraction(-1, 4)]
        dt, nu = Fraction(1, 2), Fraction(1, 16)
        stages, slopes, zero_faces = reference.rational_step(q, dt, nu)
        # At this bound Lax–Friedrichs moves one half of the amplitude,
        # while centered diffusion removes the other half.
        self.assertEqual(stages, ([0, 0], [0, 0], [Fraction(1, 8), Fraction(-1, 8)]))
        self.assertEqual(slopes, (0, 0))
        self.assertEqual(zero_faces, (0, 2))
        np.testing.assert_array_equal(reference.trajectory(np.array(q, dtype=np.float64), 1, float(dt), float(nu))[0],
                                      np.array(stages, dtype=np.float64))

    def test_mutation_witnesses(self):
        q = fixtures.signed_rational(5)
        dt = nu = Fraction(1, 64)
        expected, slopes, _ = reference.rational_step(q, dt, nu)
        self.assertGreater(slopes[0], 0)
        self.assertEqual(sum(expected[-1]), sum(q))
        self.assertLessEqual(reference.periodic_tv(expected[-1]), reference.periodic_tv(q))
        for mutation in ("viscosity_sign", "viscosity_factor", "dx_power", "seam", "slope"):
            wrong, _, _ = reference.rational_step(q, dt, nu, mutation)
            self.assertGreater(verify.max_gap(np.array(wrong, dtype=float), np.array(expected, dtype=float)), 1e-4)


if __name__ == "__main__":
    unittest.main()
