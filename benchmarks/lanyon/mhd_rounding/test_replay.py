"""Exercise the command parser and real saved-output audit on small fixtures."""
from contextlib import redirect_stdout, redirect_stderr
from io import StringIO
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import audit
import initial
import run
import study
from test_audit import save_build, synthetic_solver


class ReplayTests(unittest.TestCase):
    def test_replay_decisions(self):
        grids = (4, 8, 16, 32)
        for reference, sensitive in ((True, False), (False, True), (True, True)):
            def synthetic(_lib, q, path):
                status, out, report, prev, obs = synthetic_solver(_lib, q, path)
                if not reference and path.parent.name == "rounded-8":
                    out[..., audit.ENERGY] += 2e-9
                if sensitive and path.parent.name.startswith("sensitivity-"):
                    out[..., audit.ENERGY] = q[..., audit.ENERGY]
                return status, out, report, prev, obs

            with self.subTest(reference=reference, sensitive=sensitive), TemporaryDirectory() as tmp:
                root = Path(tmp)
                save_build(root / "build.json")
                with patch.object(study, "solve", new=synthetic), redirect_stdout(StringIO()):
                    result = study.run_study(None, root, initial.initial_state, grids, audit.SEEDS)
                study.write_json(root / "summary.json", study.summarize(*result, root) | {"grids": list(grids)})
                report = root / "audit.json"
                with patch.object(audit, "GRIDS", new=grids), redirect_stdout(StringIO()):
                    code = run.main(["--out", str(root), "--audit", str(report), "--replay"])
                self.assertEqual(code, 0 if reference and sensitive else 1)
                data = json.loads(report.read_bytes())
                self.assertTrue(data["audit_pass"])
                self.assertIs(data["recomputed_summary"]["designate_rounded_reference_input"], reference)
                self.assertIs(data["recomputed_summary"]["both_tested_perturbations_pass"], sensitive)

    def test_missing_archive_cli(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            report = root / "audit.json"
            result = subprocess.run([sys.executable, "-B", run.__file__, "--replay",
                                     "--out", str(root), "--audit", str(report)], capture_output=True)
            self.assertEqual(result.returncode, 2)
            self.assertFalse(json.loads(report.read_bytes())["audit_pass"])

    def test_collection_requires_eight_partitions(self):
        with TemporaryDirectory() as tmp, patch.object(sys, "platform", "linux"), redirect_stderr(StringIO()):
            root = Path(tmp)
            with self.assertRaises(SystemExit) as err:
                run.main(["--out", str(root / "data"), "--audit", str(root / "audit.json")])
            self.assertEqual(err.exception.code, 2)
            self.assertFalse((root / "data").exists())
