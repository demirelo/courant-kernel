"""Validate the frozen DG step experiment independently of the timing summaries."""
import hashlib
import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "benchmarks/lanyon/dg_steps"
PROVIDERS = ("native_gauss", "public_gauss", "synthesized")


class StepRecords(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.control = json.loads((HERE / "accuracy-m4-max.json").read_bytes())
        cls.runs = [json.loads((HERE / f"timing-m4-max-{i}.json").read_bytes()) for i in (1, 2)]

    def test_host_record(self):
        host = json.loads((HERE / "host-record.json").read_bytes())
        self.assertEqual(host["processor"], "Apple M4 Max")
        self.assertEqual(set(host["reports"]), {"accuracy-m4-max.json",
                         "timing-m4-max-1.json", "timing-m4-max-2.json"})
        for name, metadata in host["reports"].items():
            data = (HERE / name).read_bytes()
            self.assertEqual(hashlib.sha256(data).hexdigest(), metadata["sha256"])
            report = json.loads(data)
            self.assertEqual(len(report["gates"]), metadata["checks"])
            self.assertCountEqual(report["numerical_gate_failures"], metadata["failures"])
            self.assertEqual(report["compiler"], metadata["compiler"])
            if name.startswith("timing"):
                self.assertEqual(metadata["timed_sine_limited"], [False, False])

    def test_recorded_failures(self):
        expected = {f"smaller {provider} (2, 'sine_pre_shock', {n}, False) archived matching-provider L1 tolerance"
                    for provider in PROVIDERS for n in (64, 128, 256)}
        self.assertEqual(len(self.control["gates"]), 2022)
        for run in [self.control, *self.runs]:
            self.assertCountEqual(run["numerical_gate_failures"], expected)
            self.assertEqual({name for name, ok in run["gates"].items() if not ok}, expected)
            for path, digest in run["sources"].items():
                self.assertEqual(hashlib.sha256((ROOT / path).read_bytes()).hexdigest(), digest, path)

    def test_timed_calls(self):
        count = 0
        for run in self.runs:
            cases = {(row["case"], row["limited"]): row for row in run["cases"]
                     if row["degree"] == 2 and row["n"] == 128}
            self.assertEqual(len(run["timing"]["problems"]), 4)
            for problem in run["timing"]["problems"]:
                row = cases[problem["case"], problem["limited"]]
                if problem["case"].startswith("sine"):
                    self.assertFalse(problem["limited"])
                    control = row["rules"]["control"]["providers"]
                    for key in ("steps", "retries", "slope_changes", "scalings", "rhs_evaluations"):
                        self.assertEqual(control["public_gauss"][key], control["synthesized"][key])
                for block in problem["blocks"]:
                    for rule in ("control", "smaller"):
                        ref = row["rules"][rule]
                        self.assertEqual(problem["input_sha256"], ref["initial_sha256"])
                        for provider in PROVIDERS:
                            entry = block["candidates"][rule + "_" + provider]
                            baseline = ref["providers"][provider]
                            self.assertTrue(entry["validation_pass"] and baseline["complete"])
                            self.assertGreater(entry["ticks"], 0)
                            self.assertEqual(entry["time"], ref["requested_time"])
                            self.assertEqual(entry["output_sha256"], baseline["field_sha256"])
                            for key in ("steps", "retries", "slope_changes", "scalings"):
                                self.assertEqual(entry[key], baseline[key])
                            count += 1
        self.assertEqual(count, 576)


if __name__ == "__main__":
    unittest.main()
