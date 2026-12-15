"""Check wave-stage bit equality and live mutation gates."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

import verify
from bw_emit_c import render
from bw_synthesis import mutate_graph, synthesize


class WaveBits(unittest.TestCase):
    def test_first_and_second_stage_words_are_checked(self):
        fields = np.zeros(2, dtype=verify.shared.trace_dtype(3))
        fields["step"] = [0, 1]
        changed = fields.copy()
        changed["first"][1, 0] = 0.125
        changed["second"][1, 2] = -0.0
        evidence = verify.exact_comparison(fields, changed, "lean")
        self.assertEqual(evidence["first"]["word_mismatches"], 1)
        self.assertEqual(evidence["second"]["zero_sign_differences"], 1)
        self.assertEqual(evidence["second"]["first_mismatch"], {"step": 1, "cell": 2,
                         "generated_bits": "0000000000000000", "lean_bits": "8000000000000000"})

    def test_public_pin_mismatch_is_rejected(self):
        with TemporaryDirectory(prefix="test-ck-burgers-pin-") as scratch:
            folder = Path(scratch)
            source = folder / "bad.c"
            source.write_text("void fn(void) {}\n")
            with self.assertRaisesRegex(ValueError, "source digest differs"):
                verify.check_pin(source, folder)
            self.assertFalse((folder / verify.PIN_NAME).exists())


class LiveWaves(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        scratch = TemporaryDirectory(prefix="test-ck-burgers-waves-")
        cls.addClassCleanup(scratch.cleanup)
        cls.folder = Path(scratch.name).resolve()
        cls.wave, _ = verify.build_c(cls.folder)
        cls.lean, _ = verify.build_lean(cls.folder, "lean", "leanc")
        cls.cases = {case.label: case for case in verify.shared.cases()}

    def test_stage_and_transfer_match_with_signed_zero_and_open_boundaries(self):
        tests = (("signed_zero_periodic-8", 0), ("subnormal_open-4", 0),
                 ("open_mass_gain-8", 1), ("open_mass_loss-8", -1))
        for label, sign in tests:
            with self.subTest(label=label):
                case = self.cases[label]
                fields, checks, schedule = verify.checked_capture(self.wave, case)
                direct, _, direct_schedule = verify.checked_capture(self.wave, case, generated=False)
                lean = verify.shared.run_lean(self.lean, case, schedule, self.folder)
                self.assertEqual(schedule, direct_schedule)
                self.assertEqual(checks["euler_calls"], 2 * schedule["steps"])
                for path, data in (("handwritten", direct), ("lean", lean)):
                    result = verify.exact_comparison(fields, data, path)
                    self.assertTrue(all(not r["word_mismatches"] and not r["nonfinite_words"] for r in result.values()))
                self.assertEqual(int(np.sign(fields["cumulative"][-1])), sign)

    def test_driver_mutation_fails_identity_gate_with_exact_fields(self):
        folder = self.folder / "wrong-dispatch"
        folder.mkdir()
        wrong, _ = verify.build_c(folder, wrong_dispatch=True)
        case = self.cases["seeded_periodic-17"]
        fields, _, _ = verify.checked_capture(self.wave, case)
        result = verify.execute_mutation(case, fields, wrong, "dispatch")
        self.assertTrue(result["passed"])
        self.assertFalse(result["capture"]["dispatch_matches"])
        self.assertEqual(result["trajectory_word_mismatches"], 0)

    def test_live_cut_mutation_exposes_first_stage(self):
        folder = self.folder / "wrong-cut"
        folder.mkdir()
        source = folder / "generated.c"
        source.write_text(render(mutate_graph(synthesize(), "cut")))
        wrong, _ = verify.build_c(folder, source=source)
        case = self.cases["seeded_open-17"]
        fields, _, _ = verify.checked_capture(self.wave, case)
        result = verify.execute_mutation(case, fields, wrong, "cut")
        self.assertTrue(result["passed"])
        self.assertEqual(result["first_euler_mismatch"]["step"], 1)


if __name__ == "__main__":
    unittest.main()
