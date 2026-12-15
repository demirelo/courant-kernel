"""Check complete Euler regressions and intentionally wrong dispatch."""

import ctypes as ct
import json
import tempfile
import unittest
from pathlib import Path

import run_full as f


class FullTests(unittest.TestCase):
    def test_verified_archive(self):
        data = json.loads((f.HERE / "full.json").read_bytes())
        self.assertEqual(data["sources"], f.sources())
        self.assertEqual(f.digest(f.spliced()), data["build"]["spliced_sha256"])
        self.assertTrue(
            data["passed"] and data["dispatch_rejected"] and data["build"]["probe"]["all_match_threshold"]
        )
        self.assertEqual(len(data["runs"]), 21)
        retry = data["geometry"]["partition_checks"]["retry_and_flatten"]
        self.assertEqual((retry["retries"], retry["flattened"]), (1, 18))
        for x in data["runs"]:
            self.assertEqual(x["paths"]["generated"], x["paths"]["native"])
            self.assertLessEqual(max(x["gaps"].values()), 5e-8)
            for k in ("steps", "retries", "flattened", "workers"):
                self.assertEqual(x["paths"]["generated"][k], x["paths"]["public"][k])

    def test_external_pin(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / f.FILE
            path.write_bytes(b"changed")
            with self.assertRaisesRegex(ValueError, "wrong public"):
                f.public_file(path)

    def test_native_dispatch(self):
        with tempfile.TemporaryDirectory() as tmp:
            lib, _ = f.base.build(Path(tmp), None, False)
            with self.assertRaisesRegex(ValueError, "wrong solver dispatch"):
                f.invoke(lib.ck_euler_solve, ct.c_void_p(1), f.base.quadrant(5), 0.02, 1)

    def test_balance_and_pressure(self):
        q = f.base.quadrant(5)
        r = f.base.Report(1, 0, 0, 1, 0.1, 0.01, 0.4)
        f.validate(q, q, r, 1)
        changed = q.copy()
        changed[0, 0, 3] += 1.0
        with self.assertRaisesRegex(ValueError, "balance"):
            f.validate(q, changed, r, 1)
        changed[0, 0, 3] = -1.0
        with self.assertRaisesRegex(ValueError, "invalid endpoint"):
            f.validate(q, changed, r, 1)
