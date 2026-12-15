"""Exercise Burgers capture, replay and negative controls."""

import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

import verify
from bg_emit_c import render
from bg_synthesis import mutate_graph, synthesize


class BitChecks(unittest.TestCase):
    def test_counts_step_and_signed_zero_difference(self):
        first = np.zeros(2, dtype=verify.trace_dtype(3))
        first["step"] = [0, 1]
        second = first.copy()
        second["second"][1, 2] = -0.0
        second["first_rate"][1] = 0.125
        out = verify.compare_bits(first, second)
        self.assertEqual(out["second"]["zero_sign_differences"], 1)
        self.assertEqual(out["second"]["first_mismatch"], {"step": 1, "cell": 2,
                         "native_bits": "0000000000000000", "lean_bits": "8000000000000000"})
        self.assertEqual(out["first_rate"]["word_mismatches"], 1)
        self.assertEqual(out["first_rate"]["zero_sign_differences"], 0)

    def test_rejects_wrong_ordinals_and_marks_equal_nonfinite_bits(self):
        first = np.zeros(2, dtype=verify.trace_dtype(3))
        first["first"][1, 0] = np.inf
        result = verify.compare_bits(first, first.copy())
        self.assertEqual(result["first"]["word_mismatches"], 0)
        self.assertEqual(result["first"]["nonfinite_words"], 2)
        second = first.copy()
        second["step"][1] = 1
        with self.assertRaisesRegex(ValueError, "ordinals"):
            verify.compare_bits(first, second)


class NativeReplay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        scratch = TemporaryDirectory(prefix="test-ck-burgers-generated-")
        cls.addClassCleanup(scratch.cleanup)
        cls.folder = Path(scratch.name).resolve()
        cls.native, _ = verify.build_c(cls.folder)
        cls.lean, _ = verify.build_lean(cls.folder, "lean", "leanc")
        cls.cases = {case.label: case for case in verify.cases()}
        cls.baseline = json.loads(verify.original.BASELINE.read_text())

    def test_actual_steps_and_open_transfer(self):
        for label, sign in (("open_mass_gain-8", 1), ("open_mass_loss-8", -1)):
            with self.subTest(label=label):
                case = self.cases[label]
                row = {}
                verify.execute_case(case, self.baseline, self.native, self.lean, self.folder, row)
                self.assertTrue(row["passed"])
                self.assertEqual(row["generated"]["euler_calls"], 2 * row["schedule"]["steps"])
                self.assertGreater(sign * row["physics"]["integrated_transfer"], 1e-3)
                self.assertEqual(row["comparison"]["first_rate"]["word_mismatches"], 0)
                self.assertEqual(row["comparison"]["second_rate"]["word_mismatches"], 0)

    def test_signed_zeros_and_subnormals_exactly(self):
        for label in ("signed_zero_periodic-8", "signed_zero_open-8", "subnormal_periodic-4", "subnormal_open-4"):
            with self.subTest(label=label):
                row = {}
                verify.execute_case(self.cases[label], self.baseline, self.native, self.lean, self.folder, row)
                self.assertTrue(row["passed"])
                self.assertTrue(all(item["word_mismatches"] == 0 for item in row["comparison"].values()))

    def test_live_open_face_and_dispatch_mutations(self):
        for kind in ("open_face", "dispatch"):
            with self.subTest(kind=kind):
                folder = self.folder / kind
                folder.mkdir()
                source = folder / "generated.c"
                source.write_text(render(mutate_graph(synthesize(), kind)) if kind == "open_face" else
                                  verify.SOURCE.read_text())
                native, _ = verify.build_c(folder, source=source, wrong_dispatch=kind == "dispatch")
                case = self.cases["seeded_open-17"]
                reference, _, _ = verify.capture(self.native, case, True)
                original, _, _ = verify.capture(self.native, case, False)
                row = verify.execute_mutation(case, reference, native, kind, original)
                self.assertTrue(row["passed"])
                self.assertEqual(row["capture"]["dispatch_matches"], kind != "dispatch")

    def test_actual_lean_binary_rejects_invalid_inputs(self):
        report = verify.lean_negative_controls(self.lean, self.folder)
        self.assertEqual(len(report), 3)
        self.assertTrue(all(row["passed"] for row in report))


if __name__ == "__main__":
    unittest.main()
