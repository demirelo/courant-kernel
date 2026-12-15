"""Regression controls for the supplemental cube verifier."""

import ctypes as ct
from fractions import Fraction
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

import fixtures
import native
import reference
import supplement
import verify


class SupplementControls(unittest.TestCase):
    def test_zero_pairs_are_isolated_by_axis(self):
        for axis in range(3):
            with self.subTest(axis=axis):
                q, counts = supplement.zero_pair_input(axis)
                self.assertEqual(counts, [int(k == axis) for k in range(3)])
                coordinates = np.argwhere(q == 0.0)
                delta = coordinates[1] - coordinates[0]
                self.assertEqual(delta.tolist(), [int(k == 2 - axis) for k in range(3)])
        with self.assertRaisesRegex(ValueError, "physical x, y or z axis"):
            supplement.zero_pair_input(3)

    def test_rational_mutations_are_exact_and_distinct(self):
        q = fixtures.rational_initial(5)
        scale = Fraction(1, 16)
        exact = reference.rational_step(q, scale)[0][-1]
        wrong_x = supplement.wrong_x_neighbor(q, scale)
        wrong_z = reference.rational_step(q, scale, "neighbor")[0][-1]
        flat_x = supplement.wrong_slope(q, scale)
        self.assertFalse(np.array_equal(wrong_x, wrong_z))
        for field in (wrong_x, wrong_z, flat_x):
            self.assertTrue(all(isinstance(value, Fraction) for value in field.flat))
            self.assertEqual(sum(field.flat), sum(q.flat))
            self.assertGreater(verify.max_gap(field.astype(float), exact.astype(float)), 1e-4)

    def test_exact_stage_rejects_a_missing_direction(self):
        q = fixtures.rational_initial(5)
        scale = Fraction(1, 16)
        expected = reference.rational_euler(q, scale)[0]
        self.assertTrue(np.array_equal(supplement.checked_exact_stage(q, scale), expected))
        changes = [supplement.x_flux_change(np.swapaxes(q, k, 2)) for k in range(3)]
        for axis in range(3):
            with self.subTest(axis=axis):
                missing = changes.copy()
                missing[axis] = np.zeros_like(q)
                with patch.object(supplement, "x_flux_change", side_effect=missing):
                    with self.assertRaisesRegex(ValueError, "Exact slope stencil"):
                        supplement.checked_exact_stage(q, scale)

    def test_plain_comparison_rejects_a_signed_zero_change(self):
        q = np.zeros((1, 1, 1))
        negative = np.full_like(q, -0.0)
        stats = native.Stats(1, 2, 0.1, 0., 0., 0.)
        evidence = {"steps": 1, "rhs_evaluations": 2, "time": 0.1, "observed_frames": 4,
                    "initial_sha256": native.field_sha256(q), "final_sha256": native.field_sha256(q),
                    "phase_checks": {}, "max_reference_field_gap": 0.0}
        with patch.object(supplement, "plain_solve", return_value=(0, q, stats)):
            row = supplement.compare_plain_observed(None, "raw", None, q, evidence, q)
            self.assertTrue(row["output_bits_match"])
        with (patch.object(supplement, "plain_solve", return_value=(0, negative, stats)),
              self.assertRaisesRegex(ValueError, "differ in output bits")):
            supplement.compare_plain_observed(None, "raw", None, q, evidence, q)

    def test_tiny_probe_checks_signed_zero_bits(self):
        def different(_axis, guard, _left, _right, out_minus, out_plus):
            ct.cast(out_minus, ct.POINTER(ct.c_double)).contents.value = -0.0 if guard else 0.0
            ct.cast(out_plus, ct.POINTER(ct.c_double)).contents.value = 0.0

        lib = SimpleNamespace(ck_burgers_cube_public_fluctuations=different)
        with self.assertRaisesRegex(ValueError, "tiny nonzero fluctuation bits"):
            supplement.tiny_nonzero_probes(lib)

    def test_rejects_a_different_binary_before_loading_it(self):
        with TemporaryDirectory() as folder:
            directory = Path(folder)
            library = directory / "burgers-cube.so"
            library.write_bytes(b"different binary")
            freeze = directory / "freeze.json"
            freeze.write_text(json.dumps({"correctness_passed": True, "library": library.name,
                                          "binary_sha256": "1" * 64, "build": {"library_sha256": "1" * 64}}))
            with self.assertRaisesRegex(ValueError, "library differs from the timing freeze"):
                supplement.verify_freeze(library, freeze)


if __name__ == "__main__":
    unittest.main()
