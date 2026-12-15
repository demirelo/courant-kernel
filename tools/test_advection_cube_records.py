"""Replay the signed transport decisions and check that altered records fail."""

import json
from pathlib import Path
import sys
import unittest

SUITE = Path(__file__).resolve().parents[1] / "benchmarks/lanyon/advection_cube"
RUNS = SUITE / "m4-max"
sys.path.insert(0, str(SUITE))
import analysis
import machine
import traversal

sys.path.pop(0)


def read(name):
    return json.loads((RUNS / (name + ".json")).read_bytes())


class AdvectionRecords(unittest.TestCase):
    def test_replay(self):
        result = analysis.check_archive(RUNS)
        self.assertEqual(result, read("paired"))
        self.assertEqual(result["timed_solves"], 768)
        self.assertEqual(len(result["withheld"]), 4)
        self.assertEqual(len(result["conditions"]), 8)
        self.assertEqual(result["unique_inputs_including_warmup"], 100)

    def test_reported_pairwise_results(self):
        for run in (1, 2):
            rows = read(f"run-{run}")["pairs"]
            self.assertEqual(len(rows), 192)
            for row in rows:
                self.assertLess(row["ck"]["ns"], row["public"]["ns"])
                self.assertEqual(row["ck"]["output_sha256"], row["public"]["output_sha256"])

    def test_wrong_dispatch(self):
        text = (RUNS / "sweeps.s").read_text()
        machine.inspect_text(text)
        start = text.index("_ck_advection_cube_solve:\n")
        wrong = text[:start] + text[start:].replace("#0x9b0", "#0x9b4", 1)
        with self.assertRaisesRegex(ValueError, "wrong stage address"):
            machine.inspect_text(wrong)
        for change in ("b\t_ck_advection_cube_run", "add\tx7, x7,"):
            wrong = text[:start] + text[start:].replace(change, "fdiv\tx7, x7,", 1)
            self.assertNotEqual(text, wrong)
            with self.assertRaises(ValueError):
                machine.inspect_text(wrong)

    def test_counted_work(self):
        build = read("freeze")["build"]
        for change in ("missing", "drops", "flags"):
            counts = read("counts")
            if change == "missing":
                counts["rows"].pop()
            elif change == "drops":
                counts["rows"][0]["observed_by_axis"][1][2] -= 1
            else:
                counts["build"]["flags"].append("-ffast-math")
            with self.assertRaises(ValueError):
                traversal.check_counts(counts, build, analysis.SPEEDS)

    def test_wrong_scratch_fields(self):
        for key in ("scratch_values", "field_sha256"):
            manifest = read("freeze")
            manifest["scratch_checks"][0][key] = 1 if key == "scratch_values" else "a" * 64
            with self.assertRaises(ValueError):
                traversal.check_machine(manifest, RUNS, analysis.SPEEDS, analysis.sha)

    def test_trial_controls(self):
        for key, wrong in [
            ("ns", 0),
            ("output_sha256", "0" * 64),
            ("steps", 1),
            ("rhs_evaluations", 0),
            ("velocity", [1, 0, -0.5]),
            ("boundary_mass", 1),
        ]:
            report = read("run-1")
            report["pairs"][0]["public"][key] = wrong
            with self.subTest(key=key), self.assertRaises(ValueError):
                analysis.validate(report, 1)
        for change in ("order", "missing", "guard", "preflight"):
            report = read("run-2")
            pairs = report["pairs"]
            if change == "order":
                pairs.reverse()
            elif change == "missing":
                pairs.pop()
            elif change == "guard":
                pairs[0]["path"] = "guarded"
            else:
                pairs[0]["preflight"]["max_public_translation_gap"] = 1e-5
            with self.subTest(change=change), self.assertRaises(ValueError):
                analysis.validate(report, 2)


if __name__ == "__main__":
    unittest.main()
