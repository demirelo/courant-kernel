"""Recheck the planar Burgers evidence, paired assignments and controls."""
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from itertools import product
import json
import math
from pathlib import Path
import unittest

SUITE = Path(__file__).resolve().parents[1] / "benchmarks/lanyon/burgers_plane"
RUNS = SUITE / "m4-max"
SPEC = spec_from_file_location("plane_analysis", SUITE / "analysis.py")
analysis = module_from_spec(SPEC)
SPEC.loader.exec_module(analysis)


def read(path):
    return json.loads(path.read_bytes())


class Plane(unittest.TestCase):
    def test_correctness(self):
        report = read(SUITE / "correctness-m4-max.json")
        for path, digest in report["build"]["sources_sha256"].items():
            self.assertEqual(analysis.sha(analysis.ROOT / path), digest)
        self.assertEqual(report["build"]["public_pin"]["git_blob_sha1"],
                         "1ebe139049bf21c8fdde5e97b8593851a4041010")
        expected = list(product((32, 64, 128),
                                ("line_x", "line_y", "smooth_diagonal", "stationary_diagonal", "mixed",
                                 "mixed_signed", "patch", "open_xy_gain", "open_xy_loss", "open_x_gain",
                                 "open_x_loss", "open_y_gain", "open_y_loss")))
        expected += [(32, k) for k in ("zero", "constant_negative_open_x", "constant_positive_open_y")]
        self.assertCountEqual(expected, [(r["n"], r["case"]) for r in report["cases"]])
        self.assertEqual(report["native_solve_count"], 95)
        self.assertEqual(report["observed_frame_count"], 5343)
        for row in report["cases"] + report["rational_cases"]:
            self.assertTrue(0 < Fraction(*row["two_dimensional_cfl"]) <= Fraction(1, 3))
            for r in row["providers"].values():
                self.assertEqual(r["steps"] + 1, r["observed_frames"])
                self.assertEqual(2 * r["steps"], r["rhs_evaluations"])
                for k in ("max_range_excess", "max_mass_residual", "max_euler_mass_residual"):
                    self.assertTrue(0 <= r[k] <= 1e-11)
                for k in ("max_cross_field_gap", "max_reference_field_gap"):
                    self.assertTrue(0 <= r[k] <= 1e-10)
                if row["case"].startswith("open_"):
                    sign = 1 if row["case"].endswith("gain") else -1
                    self.assertGreater(sign * r["boundary_mass"], 1e-3)
        for name, limit in (("smooth_diagonal", 1.4), ("stationary_diagonal", 1.3)):
            for method in ("generated", "guarded"):
                errors = [r["mean_absolute_errors"][method] for r in report["cases"] if r["case"] == name]
                self.assertTrue(errors[0] > errors[1] > errors[2] > 0)
                self.assertGreaterEqual(math.log2(errors[1] / errors[2]), limit)
        probes = report["public_probes"]
        self.assertTrue(probes["raw_zero_output_unchanged"])
        self.assertEqual(probes["raw_zero_solve_status"], 4)
        for probe in probes["fluctuation_probes"]:
            if not any(probe["pair"]):
                self.assertEqual(probe["outputs"], [0, 0] if probe["guarded"] else ["NaN", "NaN"])
        controls = report["rational_cases"][0]["mutation_gaps"]
        self.assertEqual(set(controls), {"volume", "neighbor", "sign"})
        self.assertGreater(min(controls.values()), 1e-4)

    def test_campaign(self):
        paths = [RUNS / f"run-{k}.json" for k in (1, 2)]
        actual = analysis.check_archive(list(map(read, paths)), RUNS / "freeze.json", RUNS / "validation.json")
        actual["archive_sha256"] = list(map(analysis.sha, paths))
        self.assertEqual(actual, read(RUNS / "paired.json"))
        self.assertEqual(actual["timed_solves"], 576)
        self.assertEqual(actual["unique_inputs_including_warmup"], 300)
        correctness = read(SUITE / "correctness-m4-max.json")
        for key, value in read(RUNS / "validation.json").items():
            self.assertEqual(value, correctness[key])

    def test_bad_record(self):
        for key, value in (("steps", 0), ("ns", -1), ("output_sha256", "0" * 64)):
            row = read(RUNS / "run-1.json")
            row["pairs"][0]["ck"][key] = value
            with self.assertRaises(ValueError):
                analysis.validate(row, 1, set())
        row = read(RUNS / "run-1.json")
        row["pairs"][1]["input_sha256"] = row["pairs"][0]["input_sha256"]
        with self.assertRaises(ValueError):
            analysis.validate(row, 1, set())

    def test_decision(self):
        def case(x):
            return dict(interval_95=[x, x], ck_first=x, public_first=x)
        self.assertEqual(analysis.decision([case(1.025)] * 2), "CK faster")
        self.assertEqual(analysis.decision([case(0.97)] * 2), "Public faster")
        self.assertEqual(analysis.decision([case(1.02)] * 2), "Match")
        self.assertEqual(analysis.decision([case(0.9), case(1.2)]), "Inconclusive")
        self.assertEqual(analysis.decision([case(1.3), dict(case(1.3), ck_first=1)]), "Inconclusive")


if __name__ == "__main__":
    unittest.main()
