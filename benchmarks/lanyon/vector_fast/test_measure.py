"""Test campaign mechanics without running measured solvers or using the real clock."""

from contextlib import redirect_stdout
from io import StringIO
from itertools import count
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import measure


def batches():
    models = [SimpleNamespace(prefix=f"model_{idx}", axes=("x",)) for idx in range(72)]
    batches = []
    for mode in measure.MODES:
        for index in range(measure.TRIALS + 1):
            offset = float(4 * len(batches))
            faces = tuple((model, "x", {"q": offset + float(j)}, {"q": -1.0}, {"q": 1.0}, {"q": 0.0})
                          for model in models for j in range(4))
            batches.append({"mode": mode, "index": index, "order": "AB" if index <= 6 else "BA",
                            "sha256": f"{len(batches):064x}", "faces": faces})
    return batches


def batch(order="AB", mode="normal", faces=((1,), (2,), (3,))):
    return dict(mode=mode, index=1, order=order, sha256="0" * 64, faces=faces)


def samples(mode, oracle_ns, optimized_by_order):
    def timing(ns):
        return {"ns": ns, "completed_faces": measure.FACES}

    records = []
    for index in range(measure.TRIALS + 1):
        order = "AB" if index <= 6 else "BA"
        times = {"oracle": timing(oracle_ns), "optimized": timing(optimized_by_order[order])}
        if index == 0:
            times = {"oracle": timing(1), "optimized": timing(1234567)}
        records.append({"mode": mode, "index": index, "order": order, "timings": times, "passed": True})
    return records


class Measure(unittest.TestCase):
    def test_batch_controls(self):
        data = batches()
        self.assertEqual(measure.check_batches(iter(data)), data)
        for change, message in (({"sha256": data[0]["sha256"]}, "repeated"),
                                ({"order": "BA"}, "unbalanced"),
                                ({"faces": data[1]["faces"][:-1]}, "288 faces"),
                                ({"faces": data[1]["faces"][:-1] + data[1]["faces"][-2:-1]}, "distinct faces")):
            with self.subTest(change=next(iter(change))):
                corrupted = data[:1] + [data[1] | change] + data[2:]
                with self.assertRaisesRegex(ValueError, message):
                    measure.check_batches(corrupted)

    def test_timers_bracket_collection_and_comparison(self):
        for order in measure.ORDERS:
            with self.subTest(order=order):
                ticks = iter((10, 30, 31, 42))
                events = []
                left, right = {"x": 0.0}, {"x": 1.0}

                def clock():
                    events.append("clock")
                    return next(ticks)

                def oracle(*args):
                    events.append("oracle")
                    self.assertIs(args[0], left)
                    self.assertIs(args[1], right)
                    return "result", "certificate"

                def candidate(*args):
                    events.append("optimized")
                    self.assertIs(args[0], left)
                    self.assertIs(args[1], right)
                    return "result", "certificate", {"fallback": False, "steps": 1, "predicates": 8}

                def compare(ref, opt):
                    events.append("compare")
                    self.assertEqual(ref, opt)

                row = measure.trial(batch(order, faces=((left, right),) * 2),
                                    oracle, candidate, compare, clock=clock)
                first, second = measure.ORDERS[order]
                self.assertEqual(events, ["clock", first, first, "clock", "clock", second, second,
                                          "clock", "compare", "compare"])
                self.assertEqual(row["timings"], {first: {"ns": 20, "completed_faces": 2},
                                                  second: {"ns": 11, "completed_faces": 2}})
                self.assertEqual(row["optimized_stats"], {"count": 2, "fallback_count": 0,
                                 "neighbor_steps": {"0": 0, "1": 2, "2": 0, "3": 0, "4": 0},
                                 "endpoint_predicate_calls": 16})
                self.assertTrue(row["passed"])

    def test_failure_retains_durations_and_comparisons(self):
        def oracle(index):
            if index == 3:
                raise ValueError("oracle failure")
            return index, {}

        def optimized(index):
            return -index, {}, {"fallback": False, "steps": 2, "predicates": 12}

        row = measure.trial(batch(), oracle, optimized, lambda ref, opt: ref == opt,
                            clock=iter((0, 17, 18, 58)).__next__)
        self.assertEqual(row["timings"], {"oracle": {"ns": 17, "completed_faces": 2},
                                         "optimized": {"ns": 40, "completed_faces": 3}})
        self.assertEqual([(err["kind"], err["face"]) for err in row["errors"]],
                         [("method", 2), ("comparison", 0), ("comparison", 1)])
        self.assertEqual(row["compared_faces"], 2)
        self.assertFalse(row["passed"])

    def test_interruption_preserves_partial_pair(self):
        calls = []

        def oracle(index):
            calls.append(index)
            if index == 2:
                raise KeyboardInterrupt
            return index, {}

        row = measure.trial(batch(), oracle, lambda _: self.fail("candidate ran after interrupt"),
                            lambda *_: self.fail("a pair cannot be compared"), clock=iter((0, 30)).__next__)
        self.assertEqual(calls, [1, 2])
        self.assertEqual(row["timings"], {"oracle": {"ns": 30, "completed_faces": 1}})
        self.assertTrue(row["interrupted"])
        self.assertFalse(row["passed"])

    def test_stress_checks_every_call(self):
        def oracle(index):
            return index, {}

        def optimized(index):
            return index, {}, {"fallback": index != 1, "steps": 4 if index != 2 else 3, "predicates": 10}

        row = measure.trial(batch(mode="stress"), oracle, optimized, lambda ref, opt: ref == opt,
                            clock=iter((0, 5, 6, 12)).__next__)
        self.assertEqual([(err["kind"], err["face"]) for err in row["errors"]], [("telemetry", 0), ("telemetry", 1)])
        self.assertEqual(row["optimized_stats"]["fallback_count"], 2)
        self.assertEqual(row["compared_faces"], 3)
        self.assertFalse(row["passed"])

    def test_gates_and_descriptive_stress_interval(self):
        seed = measure.SEEDS[0]
        normal = measure.summarize(samples("normal", 150, {"AB": 100, "BA": 100}), "normal", seed)
        self.assertEqual(normal["interval_95"], [1.5, 1.5])
        self.assertEqual(normal["bootstrap_replicates"], 20_000)
        self.assertEqual(normal["bootstrap_seed"], seed + 100)
        self.assertEqual(normal["ratio"], "oracle/optimized")
        self.assertTrue(normal["passed"])

        with patch.object(measure, "bootstrap", return_value=[1.1, 1.9]):
            self.assertFalse(measure.summarize(samples("normal", 150, {"AB": 100, "BA": 100}),
                                               "normal", seed)["passed"])
            stress = measure.summarize(samples("stress", 100, {"AB": 134, "BA": 135}), "stress", seed)
        self.assertEqual(stress["ratio"], "optimized/oracle")
        self.assertEqual(stress["order_medians"], {"AB": 1.34, "BA": 1.35})
        self.assertTrue(stress["passed"])

        with patch.object(measure, "bootstrap", return_value=[1.3, 1.4]):
            uneven = measure.summarize(samples("normal", 120, {"AB": 100, "BA": 80}), "normal", seed)
            self.assertGreater(uneven["paired_median"], 1.20)
            self.assertFalse(uneven["passed"])
            stress = measure.summarize(samples("stress", 100, {"AB": 130, "BA": 136}), "stress", seed)
            self.assertLess(stress["paired_median"], 1.35)
            self.assertFalse(stress["passed"])

    def test_incomplete_run_never_passes(self):
        rows = samples("normal", 150, {"AB": 100, "BA": 100})
        rows[2]["timings"]["oracle"]["completed_faces"] -= 1
        incomplete = measure.summarize(rows, "normal", measure.SEEDS[0])
        self.assertFalse(incomplete["timing_complete"])
        self.assertFalse(incomplete["passed"])
        self.assertIsNone(incomplete["paired_median"])
        rows[2]["timings"]["oracle"]["completed_faces"] += 1
        rows[0]["passed"] = False
        with patch.object(measure, "bootstrap", return_value=[1.5, 1.5]):
            failed_warmup = measure.summarize(rows, "normal", measure.SEEDS[0])
        self.assertTrue(failed_warmup["timing_complete"])
        self.assertTrue(failed_warmup["performance_pass"])
        self.assertFalse(failed_warmup["passed"])

    def test_campaign_uses_forced_proposal_only_for_stress(self):
        forced = []

        def oracle(*face):
            return face[2]["q"], {}

        def candidate(*face, force=False):
            forced.append(force)
            return face[2]["q"], {}, {"fallback": force, "steps": 4 if force else 0, "predicates": 10}

        rows = []
        with patch.object(measure, "bootstrap", return_value=[1.0, 1.0]):
            summaries = measure.campaign(measure.SEEDS[0], batches(), oracle, candidate,
                                         lambda ref, opt: ref == opt, rows, clock=count().__next__)
        faces_per_mode = (measure.TRIALS + 1) * measure.FACES
        self.assertEqual(forced, [False] * faces_per_mode + [True] * faces_per_mode)
        self.assertEqual(len(rows), 26)
        self.assertTrue(all(row["passed"] for row in rows))
        self.assertFalse(summaries["normal"]["passed"])
        self.assertTrue(summaries["stress"]["passed"])

    def test_archives_error_and_refuses_overwrite(self):
        with TemporaryDirectory() as scratch, patch.object(measure, "host", side_effect=OSError("test failure")):
            out = Path(scratch) / "attempt.json"
            args = ["--seed", str(measure.SEEDS[0]), "--out", str(out)]
            with redirect_stdout(StringIO()):
                self.assertEqual(measure.main(args), 1)
            first = out.read_bytes()
            self.assertEqual(json.loads(first)["errors"], [{"kind": "campaign", "type": "OSError",
                                                            "message": "test failure"}])
            with self.assertRaises(FileExistsError):
                measure.main(args)
            self.assertEqual(out.read_bytes(), first)


if __name__ == "__main__":
    unittest.main()
