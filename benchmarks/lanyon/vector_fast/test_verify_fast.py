"""Check that the untimed acceptance driver rejects altered evidence."""
from copy import deepcopy
from dataclasses import replace
import unittest
from unittest.mock import patch

import verify_fast as verify


class VerifyFastTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _, archive = verify.replay.read_archive(verify.HERE.parent / "vector_lf")
        cls.model = verify.native_lf.model_for("IdealMHD", "ideal_mhd_1d")
        cls.direction = archive[cls.model.prefix]["axes"]["x"]

    def cases(self, direction):
        return list(verify.direction_cases(self.model, "x", direction))

    def test_replays_frozen_wrap_face(self):
        cases = self.cases(self.direction)
        pairs = [case for kind, case in cases if kind == "pair"]
        lines = [case for kind, case in cases if kind == "line"]
        self.assertEqual(len(pairs), 40)
        self.assertTrue(lines and len(lines) % 8 == 0)
        seam = lines[7]
        line_name = seam.label.split("/")[-2]
        line = self.direction["lines"][line_name]
        self.assertEqual(seam.args[2], {k: verify.Q(v) for k, v in line["points"][7].items()})
        self.assertEqual(seam.args[3], {k: verify.Q(v) for k, v in line["points"][0].items()})
        _, counts = verify.verify_case(seam)
        self.assertGreater(counts["oracle"]["predicates"], 0)
        self.assertEqual(counts["forced"]["steps"], 4)
        self.assertTrue(counts["forced"]["fallback"])

    def test_rejects_reordered_wrap_face(self):
        bad = deepcopy(self.direction)
        line = next(iter(bad["lines"].values()))
        line["raw"]["faces"][-1]["right"] = 1
        with self.assertRaisesRegex(ValueError, "face order differs"):
            self.cases(bad)

    def test_rejects_missing_pair(self):
        bad = deepcopy(self.direction)
        bad["pairs"].pop(next(iter(bad["pairs"])))
        with self.assertRaisesRegex(ValueError, "pair coverage differs"):
            self.cases(bad)

    def test_rejects_signed_zero_change(self):
        case, _ = next((case, error) for case, error in verify.special_cases() if case.label == "zero")
        result, certificate = verify.synthesis.synthesize(*case.args)
        altered = replace(result, minus=result.minus | {"f": -0.0})
        with self.assertRaisesRegex(ValueError, "binary64 result or certificate mismatch"):
            verify.verify_case(replace(case, archived=(altered, certificate)))

    def test_rejects_unmeasured_predicate_count(self):
        case = self.cases(self.direction)[0][1]
        implementation = verify.fast.synthesize

        def incorrect_count(*args, **kwargs):
            result, certificate, stats = implementation(*args, **kwargs)
            return result, certificate, stats | {"predicates": stats["predicates"] + 1}

        with patch.object(verify.fast, "synthesize", incorrect_count):
            with self.assertRaisesRegex(ValueError, "independent instrumentation"):
                verify.verify_case(case)

    def test_rejects_forced_path_without_fallback(self):
        with self.assertRaisesRegex(ValueError, "skipped four neighbor steps or fallback"):
            verify.verify_stats({"fallback": False, "steps": 4, "predicates": 8}, 8, True)

    def test_edge_and_refusal_controls(self):
        controls = verify.controls()
        self.assertTrue(controls["wrong_certificate"]["rejected"])
        for label in ("speed_overflow", "split_overflow"):
            self.assertEqual(controls[label]["oracle"]["type"], "OverflowError")
            self.assertEqual(controls[label]["oracle"], controls[label]["forced"])


if __name__ == "__main__":
    unittest.main()
