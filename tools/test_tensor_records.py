"""Replay both complete-solve records, including paired negative controls."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

HERE = Path(__file__).resolve().parents[1] / "benchmarks/lanyon/burgers2_time"
RUNS = [HERE / f"timing-m4-max-{i}.json" for i in (1, 2)]


class TensorTiming(unittest.TestCase):
    def replay(self, mutate=None):
        with TemporaryDirectory() as temp:
            output = Path(temp) / "review.json"
            archives = []
            for source in RUNS:
                data = json.loads(source.read_text())
                if mutate:
                    mutate(data)
                archive = Path(temp) / source.name
                archive.write_bytes(json.dumps(data).encode() if mutate else source.read_bytes())
                archives.append(archive)
            process = subprocess.run(
                [sys.executable, str(HERE / "review.py"), *archives, "--output", output],
                capture_output=True, text=True)
            if mutate:
                self.assertNotEqual(process.returncode, 0, f"accepted {mutate}")
            else:
                self.assertEqual(process.returncode, 0, process.stderr)
                self.assertEqual(output.read_bytes(), (HERE / "paired-m4-max.json").read_bytes())

    def test_untimed_preflight(self):
        for i, run in enumerate(RUNS, 1):
            pre = json.loads((HERE / f"preflight-v2-m4-max-{i}.json").read_text())
            timed = json.loads(run.read_text())
            self.assertEqual(pre["mode"], "validation")
            self.assertEqual(pre["evidence"], timed["evidence"])
            self.assertEqual(pre["seed"], timed["seed"])
            self.assertLessEqual(pre["finished_utc"], timed["started_utc"])
            for expected, observed in zip(pre["cases"], timed["cases"], strict=True):
                self.assertEqual(expected["blocks"], [])
                for key in expected.keys() - {"blocks"}:
                    self.assertEqual(expected[key], observed[key], key)

    def test_replay(self):
        self.replay()

    def test_both_archives_changed(self):
        # Agreement between the two runs alone must never suffice.
        for label, mutate in {
            "clock": lambda r: r["clock"].update(overhead_subtracted=True),
            "flags": lambda r: r["build"]["flags"].remove("-fno-fast-math"),
            "compiler": lambda r: r["build"].update(compiler="unknown"),
            "probe": lambda r: r["evidence"].update(probe_sha256="0" * 64),
            "grid": lambda r: r["cases"][0].update(nx=47),
            "projection": lambda r: r["cases"][0].update(initial_sha256="0" * 64),
            "counter": lambda r: r["cases"][0]["counted_validation"]["public_faces"]["counts"].update(x_trace_calls=0),
            "warmup": lambda r: r["cases"][0]["warmup"]["providers"]["generated"].update(steps=119),
            "stage": lambda r: r["cases"][0]["blocks"][0]["calls"]["generated"].update(rhs_evaluations=359),
            "field": lambda r: r["cases"][0]["blocks"][0]["calls"]["gauss"].update(sha256="0" * 64),
            "order": lambda r: r["cases"][0]["blocks"][0].update(order=["generated"] * 3),
        }.items():
            with self.subTest(change=label):
                self.replay(mutate)

    def test_decisions_from_raw_ticks(self):
        summary = json.loads((HERE / "paired-m4-max.json").read_text())
        self.assertTrue(summary["all_timed_calls_verified"])
        self.assertEqual(len(summary["cases"]), 6)
        a, b = [json.loads(path.read_text()) for path in RUNS]
        calls = 0
        for case, x, y in zip(summary["cases"], a["cases"], reversed(b["cases"]), strict=True):
            observed = [block["calls"] for run in (x, y) for block in run["blocks"]]
            self.assertEqual(len(observed), 24)
            for block in observed:
                self.assertEqual(set(block), {"generated", "gauss", "public_faces"})
                for call in block.values():
                    self.assertTrue(call["valid"])
                    self.assertEqual((call["steps"], call["rhs_evaluations"]), (120, 360))
                    self.assertEqual((call["x_face_nodes"], call["y_face_nodes"]), (3317760, 3317760))
                    calls += 1
            for name, first, second in [("generated_vs_gauss", "gauss", "generated"),
                                        ("public_faces_vs_ck_faces", "generated", "public_faces")]:
                result = case["comparisons"][name]
                self.assertTrue(result["eligible"])
                self.assertEqual((result["control"], result["contender"]), (first, second))
                ticks = [(c[first]["ticks"], c[second]["ticks"]) for c in observed]
                # Check both strict cutoffs without floating-point arithmetic.
                def wins(i, j):
                    return all(t[j] - t[i] > 2 and 50 * (t[j] - t[i]) > max(t) for t in ticks)
                expected = ("control faster" if wins(0, 1) else
                            "contender faster" if wins(1, 0) else "inconclusive")
                self.assertEqual(result["decision"], expected)
        self.assertEqual(calls, 432)


if __name__ == "__main__":
    unittest.main()
