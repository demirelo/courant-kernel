"""Recheck cube trial assignments, paired estimates, and numerical acceptance."""
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import unittest


SUITE = Path(__file__).resolve().parents[1] / "benchmarks/lanyon/burgers_cube"
RUNS = SUITE / "m4-max"
SPEC = spec_from_file_location("cube_analysis", SUITE / "analysis.py")
analysis = module_from_spec(SPEC)
SPEC.loader.exec_module(analysis)


def read(name):
    return json.loads((RUNS / (name + ".json")).read_bytes())


class CubeRecords(unittest.TestCase):
    def test_estimates(self):
        reports = [read(f"run-{i}") for i in (1, 2)]
        result = analysis.check_archive(reports, RUNS / "freeze.json", RUNS / "validation.json")
        result["archive_sha256"] = [analysis.sha(RUNS / f"run-{i}.json") for i in (1, 2)]
        self.assertEqual(result, read("paired"))
        self.assertEqual(result["timed_solves"], 576)
        self.assertEqual(result["unique_inputs_including_warmup"], 100)

    def test_same_binary_supplement(self):
        report, freeze = read("supplement"), read("freeze")
        self.assertTrue(report["passed"])
        self.assertEqual(report["supplement_sha256"], analysis.sha(SUITE / "supplement.py"))
        self.assertEqual(report["provenance"]["freeze_sha256"], analysis.sha(RUNS / "freeze.json"))
        self.assertEqual(report["provenance"]["library_sha256"], freeze["binary_sha256"])
        self.assertEqual(report["matched_frozen_accuracy_hashes"], 68)
        before = read("validation")
        expected = [(key, value["final_sha256"]) for example in before["rational_cases"] + before["cases"]
                    for key, value in example["providers"].items()]
        checked = report["accuracy"]["plain_observed_comparisons"]
        self.assertEqual(len(checked), 68)
        for (key, digest), row in zip(expected, checked, strict=True):
            self.assertEqual(key, row["provider"])
            self.assertEqual(row["plain_sha256"], digest)
            self.assertEqual(row["observed_sha256"], digest)
            self.assertEqual(set(row["independent_phase_checks"]), {"1", "2", "3"})
            for phase in row["independent_phase_checks"].values():
                self.assertEqual(phase["count"], row["steps"])
                self.assertLessEqual(phase["max_reference_gap"], 1e-11)
        self.assertEqual(len(report["tiny_nonzero_pairs"]), 48)
        for pair in report["tiny_nonzero_pairs"]:
            self.assertEqual(pair["raw_bits"], pair["guarded_bits"])
        self.assertEqual([row["axis"] for row in report["isolated_zero_pairs"]], [0, 1, 2])
        for row in report["isolated_zero_pairs"]:
            self.assertTrue(row["raw_output_unchanged"])
            self.assertEqual((row["raw_status"], row["guarded_status"]), (4, 0))
            self.assertLessEqual(row["guarded_max_reference_gap"], 1e-11)

    def test_orders(self):
        for run in (1, 2):
            warm, pairs = analysis.schedule(run)
            self.assertEqual(len(warm), 6)
            self.assertTrue(all(row["variant"] == 25 for row in warm))
            for case in analysis.CONDITIONS:
                subset = [row for row in pairs if (row["name"], row["n"], row["path"]) == case]
                self.assertEqual(sorted(row["variant"] for row in subset), list(range(24)))
                self.assertEqual(sum(row["first"] == "public" for row in subset), 12)

    def test_work_or_output_tamper(self):
        for method in ("ck", "public"):
            for key, value in (("ns", 0), ("status", 1), ("steps", 0), ("output_sha256", "0" * 64),
                               ("input_sha256", "0" * 64), ("rhs_evaluations", 0)):
                report = read("run-1")
                report["pairs"][0][method][key] = value
                with self.subTest(method=method, key=key), self.assertRaises(ValueError):
                    analysis.validate(report, 1)

    def test_rejects_missing_and_reassigned_pairs(self):
        report = read("run-1")
        report["pairs"].pop()
        with self.assertRaises(ValueError):
            analysis.validate(report, 1)
        report = read("run-2")
        report["pairs"][:2] = reversed(report["pairs"][:2])
        with self.assertRaises(ValueError):
            analysis.validate(report, 2)

    def test_invalid_preflight(self):
        for key, value in (("observed_frames", 1), ("minimum_trace", 0.0), ("max_gap", 1e-8),
                           ("shift_xyz", [5, 42, 19]), ("max_public_translation_gap", 0.2),
                           ("generated_max_mean_drift", 1e-8), ("public_max_range_excess", 2e-12)):
            report = read("run-2")
            row = next(row for row in report["pairs"] if row["path"] == "raw")
            row["preflight"][key] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                analysis.validate(report, 2)

    def test_synthetic_preflight_without_trials(self):
        spec = {"name": "mixed", "n": 32, "variant": 3, "path": "raw"}
        check = {
            "name": "mixed", "n": 32, "variant": 3, "provider": "raw", "shift_xyz": [3, 9, 15],
            "steps": 32, "rhs_evaluations": 64, "observed_frames": 97, "minimum_trace": 0.126,
            "initial_sha256": "a"*64, "ck_sha256": "b"*64, "public_sha256": "c"*64,
            "max_gap": 1e-16, "max_generated_translation_gap": 0, "max_public_translation_gap": 0,
            "generated_max_mean_drift": 0, "public_max_mean_drift": 0,
            "generated_max_range_excess": 0, "public_max_range_excess": 0,
        }
        evidence = {"input_sha256": "a"*64, "preflight": check}
        analysis.check_evidence(evidence, spec)
        for key, bad in (("observed_frames", 96), ("minimum_trace", 0), ("max_gap", 1.01e-11),
                         ("initial_sha256", "0"*64), ("shift_xyz", [3, 15, 9]), ("steps", 31),
                         ("generated_max_range_excess", 2e-12), ("public_max_mean_drift", 2e-12),
                         ("max_public_translation_gap", 2e-11), ("max_generated_translation_gap", 2e-11)):
            with self.subTest(key=key), self.assertRaises(ValueError):
                analysis.check_evidence(evidence | {"preflight": check | {key: bad}}, spec)

    def test_accuracy(self):
        report = read("validation")
        analysis.check_validation(report)
        self.assertEqual(report["native_solve_count"], 68)
        self.assertEqual(report["observed_frame_count"], 9674)
        for row in report["cases"]:
            if row["case"].startswith("line_"):
                self.assertLessEqual(max(row["max_line_gaps"].values()), 1e-11)
            if row["case"] == "smooth_diagonal":
                self.assertLess(row["max_quadrature_refinement_gap"], 1e-11)
        for provider in ("generated", "guarded"):
            report = read("validation")
            report["convergence"]["smooth_diagonal"][provider]["errors"][-1] = 1
            with self.assertRaises(ValueError):
                analysis.check_validation(report)


if __name__ == "__main__":
    unittest.main()
