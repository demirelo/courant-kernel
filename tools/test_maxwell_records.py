"""Portable source, coverage and consistency checks on the archived Maxwell run."""
import hashlib
from itertools import product
import json
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
TRACE = ROOT / "benchmarks/lanyon/maxwell_trace"
CASES = {"diagonal": (100, 69), "mixed": (64, 44),
         **{f"axis_{a}_{p}_{s}": (32, 22) for a, p, s in product("xy", ("te", "tm"), ("positive", "negative"))},
         **{key: (7, 5) for key in ("periodic_corner_impulse", "seeded_dense", "signed_zero")}}


class MaxwellRecords(unittest.TestCase):
    def setUp(self):
        self.report = json.loads((TRACE / "results-m4-max.json").read_text())

    def test_sources(self):
        files = self.report["sources_sha256"]
        self.assertEqual(len(files), 18)
        for name, expected in files.items():
            self.assertEqual(hashlib.sha256((ROOT / name).read_bytes()).hexdigest(), expected, name)
        for name, key in (("native_c", "command"), ("lean", "c_command")):
            build = self.report["build"][name]
            self.assertIn("-ffp-contract=off", build[key])
            self.assertIn("-fno-fast-math", build[key])
            self.assertTrue(build["actions"])
            for action in build["actions"]:
                self.assertEqual(action["fp_contract"], "off")
                self.assertFalse(action["unsafe_fp_options"])
                self.assertFalse(action["finite_math_only"])
                self.assertFalse(action["fast_math_macro"])

    def check_cases(self):
        rows = self.report["cases"]
        self.assertEqual(len(rows), len(CASES))
        self.assertEqual({r["case"] for r in rows}, set(CASES))
        for row in rows:
            n, steps = CASES[row["case"]]
            plan, cmp = row["schedule"], row["comparison"]
            self.assertEqual((plan["n"], plan["steps"], plan["observer_frames"]), (n, steps, steps + 1))
            self.assertEqual((cmp["frames_compared"], cmp["words_compared"]), (steps+1, (steps+1)*6*n*n))
            self.assertEqual(row["trace_bytes"], (steps+1)*(8 + 48*n*n))
            self.assertTrue(row["observed_and_unobserved_native_outputs_match"])
            self.assertEqual(row["native_trace_sha256"], row["lean_trace_sha256"])
            self.assertEqual((cmp["nonzero_bit_mismatches"], cmp["zero_sign_differences"]), (0, 0))
            self.assertEqual(cmp["frames"][0]["native_field_sha256"], row["initial_sha256"])
            self.assertEqual([f["step"] for f in cmp["frames"]], list(range(steps+1)))
            for f in cmp["frames"]:
                self.assertEqual(f["native_field_sha256"], f["lean_field_sha256"])
                self.assertRegex(f["lean_field_sha256"], "^[a-f0-9]{64}$")
                self.assertEqual((f["native_negative_lean_positive"], f["native_positive_lean_negative"]), (0, 0))
        for key in ("words_compared", "frames_compared", "zero_sign_differences", "nonzero_bit_mismatches"):
            self.assertEqual(sum(r["comparison"][key] for r in rows), self.report[key])

    def test_complete_frames(self):
        self.check_cases()

    def test_omitted_frame(self):
        self.report["cases"][0]["comparison"]["frames"].pop()
        with self.assertRaises(AssertionError):
            self.check_cases()

    def test_changed_field(self):
        self.report["cases"][0]["comparison"]["frames"][1]["lean_field_sha256"] = "0" * 64
        with self.assertRaises(AssertionError):
            self.check_cases()


if __name__ == "__main__":
    unittest.main()
