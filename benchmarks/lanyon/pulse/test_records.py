"""Check all timing rows and replay every decision after measurement."""

import unittest
from copy import deepcopy
from pathlib import Path

import pulse_protocol as p

FOLDER = Path(__file__).resolve().parent / "m4-max"


class Records(unittest.TestCase):
    def test_replay(self):
        result = p.replay(FOLDER)
        self.assertEqual(result, p.read(FOLDER / "paired.json"))
        self.assertEqual(result["measured_solves"], 196608)
        self.assertEqual(len(result["conditions"]), 4)

    def test_decision_before_relabeling(self):
        f = p.read(FOLDER / "freeze.json")
        for ratio, expected in [
            (1.0, "Match"),
            (1.10, "CK faster"),
            (0.90, "Baseline faster"),
            (None, "Inconclusive"),
        ]:
            reports = []
            for i in (1, 2):
                rows = []
                for spec in p.schedule(i)[1]:
                    r = ratio if ratio else (1.1 if spec["first"] == "ck" else 0.9)
                    rows.append({**spec, "ck": {"ns": 1000000}, "other": {"ns": round(r * 1000000)}})
                reports.append({"pairs": rows})
            for c in p.estimates(reports, f)["conditions"]:
                self.assertEqual(c["decision"], expected)
                for row in c["runs"]:
                    self.assertIn("baseline_first", row)
                    self.assertNotIn("public_first", row)

    def test_historical_run_digests(self):
        import tempfile

        with tempfile.TemporaryDirectory() as name:
            folder = Path(name)
            for file in ("freeze.json", "run-1.json", "run-2.json"):
                (folder / file).write_bytes((FOLDER / file).read_bytes())
            for file in ("run-1.json", "run-2.json"):
                (folder / file).write_bytes((FOLDER / file).read_bytes() + b" ")
                with self.assertRaisesRegex(ValueError, "changed historical measurements"):
                    p.check_freeze(folder, p.read(folder / "freeze.json"))
                (folder / file).write_bytes((FOLDER / file).read_bytes())

    def test_reporting_revision_pins(self):
        import pulse_archive as archive
        from unittest.mock import patch

        freeze = p.read(FOLDER / "freeze.json")
        for key in ("FREEZE", "ORIGINAL", "CORRECTED"):
            with self.subTest(key=key), patch.object(archive, key, "0" * 64), self.assertRaises(ValueError):
                archive.verify_revision(FOLDER, p.sources(), freeze)

    def test_portable_source_pins(self):
        import pulse_archive as archive

        freeze = p.read(FOLDER / "freeze.json")
        for key in archive.PORTABLE:
            with self.subTest(key=key):
                sources = p.sources()
                sources[key] = "0" * 64
                with self.assertRaisesRegex(ValueError, "unreviewed signed-zero change"):
                    archive.verify_revision(FOLDER, sources, freeze)

    def test_bad_fields(self):
        freeze = p.read(FOLDER / "freeze.json")
        inputs, tables = p.catalogs(FOLDER, freeze)
        item = p.read(FOLDER / "run-1.json")["pairs"][0]
        spec = p.schedule(1)[1][0]
        for key, value in [
            ("ns", 499999),
            ("status", 4),
            ("count", 511),
            ("plan", {}),
            ("address", 0),
            ("plans_sha256", "0" * 64),
            ("symbol", "old"),
            ("input_sha256", "f" * 64),
            ("output_sha256", "f" * 64),
            ("velocity", 0),
        ]:
            for side in ("ck", "other"):
                row = deepcopy(item)
                row[side][key] = value
                with self.subTest(key=key, side=side), self.assertRaises(ValueError):
                    p.validate_row(row, spec, inputs, tables, freeze["assembly"]["addresses"])

    def test_no_filtering(self):
        freeze = p.read(FOLDER / "freeze.json")
        h = p.sha(FOLDER / "freeze.json")
        inputs, tables = p.catalogs(FOLDER, freeze)
        for issue in ("missing", "order", "stale", "incomplete", "load_before", "load_after"):
            report = p.read(FOLDER / "run-2.json")
            if issue.startswith("load_"):
                del report[issue]
            if issue == "missing":
                report["pairs"].pop()
            if issue == "order":
                report["pairs"].reverse()
            if issue == "stale":
                report["library_sha256"] = "a" * 64
            if issue == "incomplete":
                report["complete"] = False
            with self.assertRaises(ValueError):
                p.validate_run(report, 2, freeze, h, inputs, tables)


if __name__ == "__main__":
    unittest.main()
