"""Challenge the explicit-wave study without timing any solvers."""

import unittest
from copy import deepcopy

import wave_study as wave
from bg_audit import check_freeze

p = wave.p
W = wave.WAVES


class WaveTests(unittest.TestCase):
    def test_controls(self):
        self.assertEqual(len(W.conditions), 12)
        self.assertEqual(W.symbols["generated"], "bw_generated_euler")
        self.assertNotEqual(W.seeds, p.FACE.seeds)
        for run in (1, 2):
            warm, rows = p.schedule(run, W)
            self.assertEqual((len(warm), len(rows)), (12, 288))
            for name, method in W.conditions:
                group = [r for r in rows if (r["case"], r["baseline"]) == (name, method)]
                self.assertEqual(sorted(r["shift"] for r in group), list(range(24)))
                self.assertEqual(sum(r["first"] == "ck" for r in group), 12)

    def test_replay(self):
        folder = wave.HERE / "m4-max"
        f = p.read(folder / "freeze.json")
        tables = check_freeze(folder, f, W)
        for case in p.CASES:
            self.assertEqual(tables[case, "native"], tables[case, "generated"])
        with self.assertRaisesRegex(ValueError, "source drift"):
            check_freeze(folder, f, p.FACE)
        bad = deepcopy(tables)
        k = next(iter(p.CASES)), "generated"
        bad[k] = bytearray(bad[k])
        bad[k][1024] ^= 1
        with self.assertRaisesRegex(ValueError, "canonical solve"):
            W.extra.check_evidence(bad)
        self.assertEqual(p.replay(folder, W), p.read(folder / "paired.json"))
