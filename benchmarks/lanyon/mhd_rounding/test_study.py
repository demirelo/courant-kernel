"""Exercise the archival workflow on small native Orszag–Tang grids."""

import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import study


def reflected_fixture(n):
    # Use the prior reflected initializer only as a small workflow fixture.
    q = study.mhd2.initial_state(n, reflected=True)
    return q, {"state_sha256": study.array_digest(q), "fixture": "reflected_test_data"}


class StudyTests(unittest.TestCase):
    def test_one_word_and_one_energy_ulp_per_cell(self):
        original, _ = reflected_fixture(7)
        seed = study.SEEDS[0]
        props = np.random.PCG64(seed)
        walked = np.empty((7, 7), dtype=np.float64)
        for y in range(7):
            for x in range(7):
                direction = np.inf if props.random_raw() & 1 else -np.inf
                walked[y, x] = np.nextafter(original[y, x, study.mhd2.ENERGY], direction)
        state, evidence = study.perturb(original, seed)
        np.testing.assert_array_equal(state[:, :, study.mhd2.ENERGY], walked)
        self.assertTrue(np.all(state[:, :, study.mhd2.ENERGY] != original[:, :, study.mhd2.ENERGY]))
        for k in range(9):
            if k != study.mhd2.ENERGY:
                np.testing.assert_array_equal(state[:, :, k].view(np.uint64), original[:, :, k].view(np.uint64))
        self.assertEqual(evidence["words"], 49)
        self.assertGreater(max(study.half_turn(state)), 0.0)

    def test_small_native_archive(self):
        with tempfile.TemporaryDirectory(prefix="ck-mhd-rounding-test-") as work:
            work = Path(work)
            lib = study.mhd2.native(work)
            rounded, sensitivity, comparisons, _ = study.run_study(lib, work, reflected_fixture, (4, 8), study.SEEDS)
            self.assertEqual(len(rounded), 2)
            self.assertEqual(len(sensitivity), 2)
            self.assertEqual([(x["coarse"], x["fine"]) for x in comparisons], [(4, 8)])
            self.assertGreater(comparisons[0]["density_l1"], 0.0)
            for path, record in rounded + sensitivity:
                self.assertEqual(record["native_status"], 0)
                self.assertEqual(record["config"]["workers"], 8)
                self.assertTrue(all(record["gates"][k] for k in study.ORIGINAL_GATES))
                for name, sha in record["files"].items():
                    self.assertEqual(study.file_digest(path / name), sha)
                state = np.load(path / "initial.npy", allow_pickle=False)
                self.assertEqual(study.array_digest(state), record["initial_sha256"])
                trace = [json.loads(line) for line in (path / "steps.jsonl").read_text().splitlines()]
                self.assertEqual(trace[0], {"step": 0, "time": 0.0})
                self.assertEqual(trace[-1], {"step": record["metrics"]["steps"], "time": study.mhd2.FINAL})
                self.assertEqual(trace[-2]["time"], record["penultimate_time"])
                self.assertEqual(np.load(path / "penultimate.npy").shape, (record["n"], record["n"], 3))

    def test_failed_native_case_does_not_stop_later_cases(self):
        state, _ = reflected_fixture(4)
        count = 0

        def failed(_library, _initial, steps_path):
            nonlocal count
            count += 1
            steps_path.write_text("")
            return 5, np.empty_like(state), study.mhd2.Report(), None, {"last_step": None, "last_time": None}

        with tempfile.TemporaryDirectory(prefix="ck-mhd-rounding-fail-") as work:
            with patch.object(study, "solve", failed):
                rounded, sensitivity, _, _ = study.run_study(None, Path(work), reflected_fixture, (4,), study.SEEDS)
            self.assertEqual(count, 3)
            for path, record in rounded + sensitivity:
                self.assertEqual(record["status"], "native_failure")
                self.assertFalse(record["gates_pass"])
                self.assertIsNone(record["final_half_turn_max"])
                self.assertTrue((path / "record.json").is_file())
                self.assertNotIn("final.npy", record["files"])


if __name__ == "__main__":
    unittest.main()
