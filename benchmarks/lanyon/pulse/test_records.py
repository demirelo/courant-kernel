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
