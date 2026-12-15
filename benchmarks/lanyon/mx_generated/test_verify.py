"""Test the live Maxwell capture and bit comparison gates."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

import verify
from mx_synthesis import synthesize


class PhasesTest(unittest.TestCase):
    def test_compare_checks_raw_second_euler_and_signed_zero(self):
        original = np.zeros((7, 3, 3, 6), dtype=np.float64)
        generated = original.copy()
        generated[2, 1, 2, 4] = -0.0
        generated[6, 2, 0, 5] = 1.0
        result = verify.phase_comparison(original, generated)
        self.assertEqual(result["frames_compared"], 7)
        self.assertEqual(result["word_mismatches"], 2)
        self.assertEqual(result["first_mismatch"], {
            "step": 1, "phase": "euler_second", "y": 1, "x": 2, "component": "By",
            "original_bits": "0000000000000000", "generated_bits": "8000000000000000"})
        self.assertEqual(result["frames"][-1]["phase"], "ssprk2")

    def test_equal_nonfinite_words_are_detected(self):
        a = np.zeros((4, 3, 3, 6), dtype=np.float64)
        a[2, 0, 0, 0] = np.inf
        result = verify.phase_comparison(a, a.copy())
        self.assertEqual(result["word_mismatches"], 0)
        self.assertEqual(result["nonfinite_words"], 2)

    def test_rejects_an_incomplete_step(self):
        field = np.zeros((6, 3, 3, 6), dtype=np.float64)
        with self.assertRaisesRegex(ValueError, "phase layout"):
            verify.phase_comparison(field, field)


class LiveCaptureTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        scratch = TemporaryDirectory(prefix="test-ck-maxwell-generated-")
        cls.addClassCleanup(scratch.cleanup)
        cls.folder = Path(scratch.name).resolve()
        cls.native, _ = verify.build_c(cls.folder, "clang")
        cls.case = next(case for case in verify.fixtures.cases() if case.name == "seeded_dense")
        cls.reference, record, _ = verify.capture(cls.native, cls.case.initial, False)
        if not record["dispatch_matches"]:
            raise ValueError("Original solve has the wrong Euler dispatch")

    def test_matches_every_euler_and_blend_frame(self):
        fields, report, _ = verify.capture(self.native, self.case.initial, True)
        self.assertTrue(report["dispatch_matches"])
        self.assertTrue(report["observed_and_unobserved_native_outputs_match"])
        self.assertEqual(report["euler_calls"], 10)
        self.assertEqual(report["captured_frames"], 16)
        self.assertEqual(verify.phase_comparison(self.reference, fields)["word_mismatches"], 0)

    def test_detects_wrong_live_dispatch_when_fields_match(self):
        scratch = self.folder / "dispatch"
        scratch.mkdir()
        native, _ = verify.build_c(scratch, "clang", wrong_dispatch=True)
        row = verify.execute_mutation(self.case, self.reference, native, "dispatch")
        self.assertTrue(row["passed"])
        self.assertFalse(row["capture"]["dispatch_matches"])
        self.assertEqual(row["word_mismatches"], 0)

    def test_detects_generated_neighbor_mutation(self):
        scratch = self.folder / "neighbor"
        scratch.mkdir()
        header = verify.mutation_header(scratch, "neighbor", synthesize())
        native, _ = verify.build_c(scratch, "clang", header)
        row = verify.execute_mutation(self.case, self.reference, native, "neighbor")
        self.assertTrue(row["passed"])
        self.assertEqual(row["first_mismatch"]["step"], 1)
        self.assertEqual(row["first_mismatch"]["phase"], "euler_first")

    def test_rejects_invertible_mixed_basis(self):
        result = verify.mixed_basis_control(synthesize())
        self.assertTrue(result["passed"])
        self.assertTrue(result["eigenvector_preserved"])


if __name__ == "__main__":
    unittest.main()
