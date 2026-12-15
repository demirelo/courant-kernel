"""Portable checks on the AD3 timing evidence. No host-specific libm replay."""
import hashlib
from itertools import permutations, product
import json
from pathlib import Path
from statistics import median
import unittest

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "benchmarks/lanyon/ad3_time"
PROVIDERS = {"direct", "public_derived", "fft"}
CASES = list(product((32, 64), ("iso", "full"), (1, 4, 16, 64)))
COMPARISONS = {
    "fft_vs_direct": ("direct", "fft"),
    "fft_vs_public_derived": ("public_derived", "fft"),
    "direct_vs_public_derived": ("public_derived", "direct"),
}


def sha(filename):
    return hashlib.sha256(filename.read_bytes()).hexdigest()


def verdict(times):
    """Recompute the strict margin in integer ticks."""
    if len(times) != 24 or any(min(a, b) <= 0 for a, b in times):
        raise ValueError("expected 24 positive pairs")
    if all(a - b > 2 and (a - b) * 50 > max(a, b) for a, b in times):
        return "contender faster"
    if all(b - a > 2 and (b - a) * 50 > max(a, b) for a, b in times):
        return "control faster"
    return "inconclusive"


class AD3Records(unittest.TestCase):
    def test_thresholds(self):
        for a, b in [(100, 98), (1000, 980), (23, 21), (1, 1)]:
            self.assertEqual(verdict([(a, b)] * 24), "inconclusive")
        self.assertEqual(verdict([(100, 97)] * 24), "contender faster")
        self.assertEqual(verdict([(97, 100)] * 24), "control faster")
        self.assertEqual(verdict([(100, 97)] * 23 + [(97, 100)]), "inconclusive")
        with self.assertRaises(ValueError):
            verdict([(100, 97)] * 23)

    def check_call(self, p, call, case):
        cfg, work = case["config"], call["work"]
        self.assertEqual(call["status"], 0)
        self.assertEqual(work["dt"], cfg["dt"])
        self.assertEqual(work["steps"], cfg["steps"])
        transform = p == "fft"
        self.assertEqual(work["executed"], 2 if transform else 1)
        self.assertEqual(work["rhs_evaluations"], 0 if transform else 3 * cfg["steps"])
        self.assertEqual(work["powered_modes"], cfg["n"]**3 if transform else 0)
        self.assertEqual((work["forward_ffts"], work["inverse_ffts"]), (int(transform),) * 2)
        self.assertTrue(call["valid"])
        self.assertEqual(call["input_after_sha256"], case["input_sha256"])
        expected = case["validation"][p]
        self.assertEqual(work, expected["work"])
        self.assertEqual(call["output_sha256"], expected["output_sha256"])
        self.assertGreater(call["ticks"], 0)

    def test_timing(self):
        manifest = HERE / "frozen-manifest.json"
        freeze = json.loads(manifest.read_text())
        for name, digest in freeze["files"].items():
            self.assertEqual(sha(ROOT / name), digest, name)
        accuracy = json.loads((HERE.parent / "ad3/accuracy.json").read_text())
        checked = {k: v for k, v in freeze["files"].items()
                   if k.startswith(("solver/", "benchmarks/lanyon/ad3/")) and not k.endswith(".json")}
        self.assertEqual(len(checked), 9)
        self.assertEqual(accuracy["source_sha256"], checked)
        summary = json.loads((HERE / "paired-m4-max.json").read_text())
        files = [HERE / f"timing-m4-max-{i}.json" for i in (1, 2)]
        self.assertEqual(summary["input_archives_sha256"], [sha(path) for path in files])
        self.assertTrue(summary["all_timed_calls_verified"])
        self.assertEqual(len(summary["cases"]), 16)
        runs = [json.loads(f.read_text()) for f in files]
        self.assertNotEqual(runs[0]["process_id"], runs[1]["process_id"])
        self.assertLessEqual(runs[0]["finished_utc"], runs[1]["started_utc"])
        self.assertEqual(runs[0]["build"]["link_order"], runs[1]["build"]["link_order"][::-1])
        for i, (run, seed) in enumerate(zip(runs, (31159, 74177)), 1):
            self.assertEqual(run["seed"], seed)
            self.assertEqual(run["evidence"]["manifest_sha256"], sha(manifest))
            self.assertEqual(run["build"]["flags"], freeze["flags"])
            self.assertFalse(run["clock"]["overhead_subtracted"])
            self.assertTrue(0 < run["clock"]["smallest_positive_interval_ns"] < 100)
            pre = json.loads((HERE / f"preflight-m4-max-{i}.json").read_text())
            self.assertEqual(pre["evidence"], run["evidence"])
            self.assertLessEqual(pre["finished_utc"], run["started_utc"])
            self.assertEqual(len(pre["cases"]), 16)
            for case, expected in zip(run["cases"], pre["cases"], strict=True):
                self.assertEqual(expected["blocks"], [])
                for key in expected.keys() - {"blocks"}:
                    self.assertEqual(case[key], expected[key], key)
                self.assertTrue(case["preflight"]["pass"])
                self.assertNotEqual(case["warmup_input_sha256"], case["input_sha256"])
                self.assertEqual(case["public_setup_validation"]["impulses"], 27)
                self.assertEqual(case["public_setup_validation"]["solve"], case["validation"]["public_derived"])
                self.assertEqual(set(case["max_abs_pair_gap"]), set(COMPARISONS))
                for gap in case["max_abs_pair_gap"].values():
                    self.assertTrue(0 <= gap <= 1e-9)
                for section in ("validation", "warmup"):
                    self.assertEqual(set(case[section]), PROVIDERS)
                    for trial in case[section].values():
                        self.assertTrue(trial["metrics"]["finite"])
                        self.assertTrue(0 <= trial["metrics"]["mean_drift"] <= 1e-11)
                        self.assertTrue(0 <= trial["metrics"]["max_abs_error"] <= 1e-9)
                self.assertEqual(sorted(tuple(b["order"]) for b in case["blocks"]),
                                 sorted(list(permutations(PROVIDERS)) * 2))
                for block in case["blocks"]:
                    self.assertEqual(list(block["calls"]), block["order"])
                    for provider, call in block["calls"].items():
                        self.check_call(provider, call, case)
        wins = {}
        for (n, tensor, k), a, b, result in zip(
                CASES, runs[0]["cases"], reversed(runs[1]["cases"]), summary["cases"], strict=True):
            self.assertEqual((a["config"]["n"], a["tensor"], a["config"]["steps"]), (n, tensor, k))
            self.assertEqual((result["n"], result["tensor"], result["steps"]), (n, tensor, k))
            self.assertEqual(a["input_sha256"], b["input_sha256"])
            self.assertEqual(a["validation"], b["validation"])
            calls = [block["calls"] for case in [a, b] for block in case["blocks"]]
            for name, (x, y) in COMPARISONS.items():
                pairs = [(c[x]["ticks"], c[y]["ticks"]) for c in calls]
                recorded = result["comparisons"][name]
                self.assertEqual(recorded["decision"], verdict(pairs))
                self.assertEqual(recorded["median_paired_control_over_contender"], median(u/v for u, v in pairs))
                if name == "fft_vs_direct" and verdict(pairs) == "contender faster":
                    wins.setdefault((n, tensor), k)
        self.assertEqual(summary["first_tested_fft_win"],
                         [{"n": n, "tensor": t, "steps": wins.get((n, t))}
                          for n, t in product((32, 64), ("iso", "full"))])


if __name__ == "__main__":
    unittest.main()
