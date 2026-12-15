"""Exercise the selection protocol with synthetic tick pairs."""
from itertools import product
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory
import unittest

if __package__:
    from . import select_ad3 as rule
else:
    import select_ad3 as rule


def report(steps, ticks):
    seeds = rule.SEEDS[steps]
    cases = []
    for n, tensor in rule.GROUPS:
        for k in steps:
            times = [dict(zip(("direct", "public_derived", "fft"), ticks(k, i), strict=True))
                     for i in range(24)]
            comparisons = {}
            for a, b in rule.ROUTES:
                pairs = [(row[a], row[b]) for row in times]
                comparisons[f"{b}_vs_{a}"] = {
                    "control": a, "contender": b, "eligible": True, "decision": rule.decision(pairs),
                    "median_paired_control_over_contender": median(x/y for x, y in pairs),
                    "pairs": [{"control_ticks": x, "contender_ticks": y, "seed": seed, "block": block}
                              for (x, y), (seed, block) in zip(pairs, product(seeds, range(1, 13)))]}
            cases.append(dict(n=n, tensor=tensor, steps=k, comparisons=comparisons, preflight_verified=True))
    return dict(mode="timing", seeds=seeds, all_preflight_checks_verified=True, all_timed_calls_verified=True,
                host={"chip": "test"}, cases=cases)


class SelectionTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.train, self.frozen, self.test = [Path(tmp.name) / name for name in ("train", "frozen", "test")]
        self.training = report(rule.TRAIN, lambda k, i: (111, 99 if k == 4 else 120, 100))
        self.train.write_bytes(rule.encode(self.training))
        self.frozen.write_bytes(rule.encode(rule.predict(self.train)))

    def score(self, ticks):
        self.test.write_bytes(rule.encode(report(rule.HOLDOUT, ticks)))
        return rule.score(self.train, self.frozen, self.test)

    def test_two_controls_and_monotone_suffix(self):
        # A win at 1 cannot skip the inconclusive public comparison at 4.
        expected = [16] * 4
        self.assertEqual([row["fft_from"] for row in rule.predict(self.train)["thresholds"]], expected)
        result = self.score(lambda k, i: (110, 120, 100) if k >= 16 else (90, 120, 100))
        self.assertTrue(result["recommend"])
        self.assertEqual([c["selected"] for c in result["cases"]], ["direct", "direct", "fft"] * 4)
        self.train.write_bytes(rule.encode(report(rule.TRAIN, lambda k, i: (100, 100, 100))))
        self.assertTrue(all(r["fft_from"] is None for r in rule.predict(self.train)["thresholds"]))

    def test_loss_and_inconclusive_boundary(self):
        self.assertFalse(self.score(lambda k, i: (103, 105, 100))["recommend"])
        for direct, expected in [(105, True), (106, False)]:
            out = self.score(lambda k, i: (direct if i else 100, 110, 100))
            self.assertEqual(out["recommend"], expected)
            self.assertFalse(any(c["decisive_loss"] for c in out["cases"]))
        # Inverting the direct-to-FFT median would give 8/3 instead of 3.
        out = self.score(lambda k, i: (100, 120, 200 if i < 12 else 400))
        self.assertEqual(out["cases"][2]["median_selected_over_other"], 3)

    def test_stale_selection(self):
        self.frozen.write_bytes(b"{}")
        with self.assertRaisesRegex(ValueError, "selection"):
            self.score(lambda k, i: (110, 110, 100))

    def test_invalid_training(self):
        self.training["cases"][0]["comparisons"]["fft_vs_direct"]["pairs"][0]["control_ticks"] += 1
        self.train.write_bytes(rule.encode(self.training))
        with self.assertRaisesRegex(ValueError, "shared measurement"):
            rule.predict(self.train)
        self.training["cases"].pop()
        self.train.write_bytes(rule.encode(self.training))
        with self.assertRaisesRegex(ValueError, "missing cases"):
            rule.predict(self.train)


if __name__ == "__main__":
    unittest.main()
