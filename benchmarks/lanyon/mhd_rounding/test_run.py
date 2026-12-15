"""Keep study acceptance separate from audit success."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import run


class AcceptanceTests(unittest.TestCase):
    def check(self, reference, sensitivity, expected, *, audit_pass=True, status=0):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            report = root / "audit.json"

            def evaluate(argv):
                self.assertEqual(argv, [str(root), "--out", str(report)])
                report.write_text(json.dumps({
                    "audit_pass": audit_pass,
                    "recomputed_summary": {
                        "designate_rounded_reference_input": reference,
                        "both_tested_perturbations_pass": sensitivity,
                    },
                }))
                return status

            with patch.object(run.audit, "main", side_effect=evaluate) as audit:
                self.assertEqual(run.accept(root, report), expected)
                with self.assertRaises(FileExistsError):
                    run.accept(root, report)
                audit.assert_called_once()

    def test_all_checks_pass(self):
        self.check(True, True, 0)

    def test_sensitivity_failure(self):
        self.check(True, False, 1)

    def test_reference_failure(self):
        self.check(False, True, 1)

    def test_bad_audit(self):
        self.check(True, True, 2, audit_pass=False)
        self.check(True, True, 2, status=1)

    def test_truthy_string_is_not_acceptance(self):
        self.check("false", True, 1)
        self.check(True, "true", 1)


if __name__ == "__main__":
    unittest.main()
