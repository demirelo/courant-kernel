"""Check links between the compact checked report and the original collection."""
import unittest

import audit


class ArchivedEvidence(unittest.TestCase):
    def test_bound_records(self):
        root = audit.HERE / "study"
        report = audit.read_json(audit.HERE / "results.json")
        self.assertIs(report["audit_pass"], True)
        self.assertEqual(report["auditor_sha256"], audit.digest(audit.HERE / "audit.py"))
        summary = audit.read_json(root / "summary.json")
        self.assertEqual(report["study_summary_sha256"], audit.digest(root / "summary.json"))
        audit.check_values(summary, report["recomputed_summary"], "summary", rtol=2e-15, atol=0.0)
        self.assertEqual(summary["build_sha256"], audit.digest(root / "build.json"))
        build = audit.read_json(root / "build.json")
        audit.verify_build(build)
        self.assertEqual(summary["historical_primary"], audit.historical_primary(build))
        self.assertFalse(summary["historical_primary"]["gates_pass"])
        self.assertTrue(summary["designate_rounded_reference_input"])
        self.assertTrue(summary["both_tested_perturbations_pass"])
        entries = summary["rounded"] + summary["sensitivity"]
        for entry, case, spec in zip(entries, report["cases"], audit.case_specs(), strict=True):
            name, n, seed = spec
            path = root / name / "record.json"
            self.assertEqual(entry["path"], str(path.relative_to(root)))
            self.assertEqual(entry["sha256"], audit.digest(path))
            record = audit.read_json(path)
            self.assertEqual((record["n"], record["seed"]), (n, seed))
            for key in ("n", "seed", "initial_sha256", "final_sha256", "observed",
                        "gates", "gate_failures", "predictions", "final_half_turn_max"):
                self.assertEqual(record[key], case[key], (name, key))
            self.assertEqual(record["observed"]["last_time"], audit.FINAL_TIME)
            self.assertTrue(all(record["gates"].values()))
            if seed is None:
                self.assertEqual(case["final_half_turn_max"], 0.0)
            else:
                self.assertGreater(case["final_half_turn_max"], 1e-12)
                self.assertLessEqual(case["final_half_turn_max"], audit.HALF_TURN_LIMIT)
