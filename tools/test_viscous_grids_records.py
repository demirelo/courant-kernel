"""Recompute local viscous-grid decisions and reject modified observations."""

import json
import sys
import unittest
from pathlib import Path

SUITE = Path(__file__).resolve().parents[1] / "benchmarks/lanyon/viscous_grids"
RUNS = SUITE / "m4-max"
sys.path.insert(0, str(SUITE))
import analysis
import protocol

sys.path.pop(0)


def read(name):
    return json.loads((RUNS / (name + ".json")).read_bytes())


class ViscousResults(unittest.TestCase):
    def test_replay(self):
        findings = analysis.check_archive(RUNS)
        self.assertEqual(findings, read("paired"))
        self.assertEqual(findings["physical_cases"], 8)
        self.assertEqual(len(findings["conditions"]), 8)
        self.assertEqual(findings["timed_solves"], 768)
        self.assertEqual(findings["unique_inputs_including_warmup"], 200)
        for case in findings["conditions"]:
            self.assertEqual(len(case["runs"]), 2)
            for stats in case["runs"]:
                self.assertLessEqual(stats["max_gap"], 1e-11)

    def test_tampering(self):
        freeze = read("freeze")
        digest = protocol.sha(RUNS / "freeze.json")
        for key, wrong in [
            ("ns", 0),
            ("steps", 222),
            ("rhs_evaluations", 0),
            ("status", 1),
            ("symbol", "ck_viscous_grids_public_guarded_solve"),
            ("input_sha256", "0" * 64),
            ("output_sha256", "0" * 64),
            ("time", 0.0),
            ("boundary_mass", 1.0),
        ]:
            report = read("run-1")
            report["pairs"][0]["public"][key] = wrong
            with self.subTest(key=key), self.assertRaises(ValueError):
                analysis.validate(report, 1, freeze, digest)
        for change in ("missing", "order", "alias", "preflight", "freeze", "failure"):
            report = read("run-2")
            rows = report["pairs"]
            if change == "missing":
                rows.pop()
            elif change == "order":
                rows.reverse()
            elif change == "alias":
                rows[0]["ck"] = rows[0]["public"]
            elif change == "preflight":
                rows[0]["preflight"]["public_min_signed_cell"] = 0
            elif change == "freeze":
                report["freeze_sha256"] = "0" * 64
            else:
                report["complete"] = False
            with self.subTest(change=change), self.assertRaises(ValueError):
                analysis.validate(report, 2, freeze, digest)


if __name__ == "__main__":
    unittest.main()
