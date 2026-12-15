"""Check the independent cube fixtures, rational controls and timing replay."""

from fractions import Fraction
import unittest

import numpy as np

import fixtures
import native
import reference
import verify


class CubeVerification(unittest.TestCase):
    def test_integer_schedules_and_binary64_bound(self):
        for n in fixtures.GRIDS:
            for time, steps in (("0.30", 3 * n), ("0.1", n), ("0.025", n // 4)):
                with self.subTest(n=n, time=time):
                    schedule = verify.config(n, time)
                    self.assertEqual(schedule.steps, steps)
                    self.assertEqual(schedule.dt, float(time) / steps)
                    self.assertLessEqual(verify.stability_ratio(schedule), Fraction(1, 3))
        over = native.Config(16, 1, float(Fraction(1, 9 * 16)), 1.0)
        over.dt = np.nextafter(over.dt, np.inf)
        with self.assertRaisesRegex(ValueError, "Courant sum"):
            verify.stability_ratio(over)

    def test_integrals_and_tensor_quadrature(self):
        n = 16
        analytic = fixtures.harmonic(n, 1, 1, 1)
        self.assertLess(verify.max_gap(reference.characteristic_average(n, 0.0, 8), analytic), 1e-14)
        before = reference.characteristic_average(n, 0.025, 8)
        refined = reference.characteristic_average(n, 0.025, 16)
        self.assertLess(verify.max_gap(before, refined), 1e-11)
        self.assertGreater(verify.max_gap(refined, analytic), 0.1)
        self.assertAlmostEqual(float(refined.mean()), 0.0, places=14)
        with self.assertRaisesRegex(ValueError, "characteristic crossing"):
            reference.characteristic_average(n, 0.06, 8)
        patch = fixtures.patch_initial(5)
        self.assertAlmostEqual(float(patch.mean()), 1 / 64, places=14)
        self.assertAlmostEqual(float(patch[1, 1, 1]), (3 / 4)**3, places=14)
        self.assertAlmostEqual(float(patch[1, 1, 2]), (3 / 4)**2 / 2, places=14)

    def test_timing_variants_match_xyz_translation(self):
        for n in fixtures.TIMING_GRIDS:
            for name in ("mixed", "patch"):
                start = fixtures.timing_initial(name, n)
                hashes = set()
                for variant in fixtures.VARIANTS:
                    field = fixtures.timing_initial(name, n, variant)
                    self.assertTrue(field.flags.c_contiguous)
                    self.assertEqual(field.dtype, np.dtype(np.float64))
                    self.assertTrue(np.array_equal(fixtures.undo_translation(field, variant), start))
                    self.assertEqual(field[7, 4, 11], start[(7 - 5 * variant) % n, (4 - 3 * variant) % n, (11 - variant) % n])
                    hashes.add(native.field_sha256(field))
                self.assertEqual(len(hashes), 25)
        self.assertEqual(fixtures.timing_shift(fixtures.WARMUP), (25, 75, 125))
        with self.assertRaisesRegex(ValueError, "warm-up"):
            fixtures.timing_initial("mixed", 32, 24)

    def test_rational_controls_and_repeat_neighbors(self):
        for n in (1, 2, 3, 5):
            start = fixtures.rational_initial(n)
            stages, slopes, seams = reference.rational_step(start, Fraction(1, 16))
            for state in stages:
                self.assertEqual(sum(state.flat), sum(start.flat))
                self.assertGreaterEqual(min(state.flat), min(start.flat))
                self.assertLessEqual(max(state.flat), max(start.flat))
            if n <= 2:
                self.assertEqual(slopes, ([0, 0, 0], [0, 0, 0]))
            else:
                self.assertGreater(min(map(min, slopes)), 0)
                self.assertGreater(min(map(min, seams)), 0)
            if n == 5:
                for mutation in ("sign", "neighbor", "volume"):
                    wrong = reference.rational_step(start, Fraction(1, 16), mutation)[0][-1]
                    self.assertGreater(verify.max_gap(wrong.astype(float), stages[-1].astype(float)), 1e-4)

    def test_replay_rejects_wrong_orientation(self):
        name, n, variant, provider = "mixed", 32, 3, "raw"
        original = fixtures.timing_initial(name, n)
        shifted = fixtures.timing_initial(name, n, variant)
        hashes = {"initial_sha256": native.field_sha256(shifted), "final_sha256": native.field_sha256(shifted),
                  "trace_lower_bound": 0.125, "steps": n, "rhs_evaluations": 2 * n, "observed_frames": 3 * n + 1,
                  "max_mean_drift": 0.0, "max_range_excess": 0.0}
        evidence = {"providers": {key: hashes for key in ("generated", "raw")}, "max_final_gaps": {"raw": 0.0}}
        baseline = {"generated": original, "raw": original}
        row = verify.timing_row(name, n, variant, provider, evidence, {"generated": shifted, "raw": shifted}, baseline)
        self.assertEqual(row["undo_ck_sha256"], row["baseline_ck_sha256"])
        self.assertEqual(row["undo_public_sha256"], row["baseline_public_sha256"])
        self.assertGreater(row["minimum_trace"], 0)
        wrong = np.roll(original, fixtures.timing_shift(variant), axis=(0, 1, 2))
        with self.assertRaisesRegex(ValueError, "Translation replay differs"):
            verify.timing_row(name, n, variant, provider, evidence, {"generated": shifted, "raw": wrong}, baseline)


if __name__ == "__main__":
    unittest.main()
