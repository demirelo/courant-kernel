"""Replay checks for full-size Euler pairs. No timing in CI."""

import unittest
from copy import deepcopy

import eu_audit as a


class AuditTests(unittest.TestCase):
    def test_pair_rule(self):
        def decision(ratios):
            pairs = [
                {"order": [first], "public": {"ns": int(ratio * 10000)}, "generated": {"ns": 10000}}
                for ratio, first in zip(ratios, ["public", "generated"] * 4, strict=True)
            ]
            return a.analyze([{"pairs": pairs[:4]}, {"pairs": pairs[4:]}])["decision"]

        self.assertEqual(decision([1.05] * 8), "Generated faster in all pairs")
        self.assertEqual(decision([0.94] * 8), "Adapted public C faster in all pairs")
        self.assertEqual(decision([1.00] * 8), "Match in all pairs")
        self.assertEqual(decision([1.09] * 7 + [1.02]), "Inconclusive")
        self.assertEqual(decision([1.09] * 7 + [0.91]), "Inconclusive")

    def test_frozen(self):
        folder = a.HERE / "m4-max"
        f = a.freeze(folder)
        self.assertEqual(a.replay(folder), a.read(folder / "paired.json"))
        checksum = a.sha(folder / "freeze.json")
        orig = a.read(folder / "run-1.json")
        for change in ("dropped", "order", "address", "partial", "hash", "mass"):
            r = deepcopy(orig)
            row = r["pairs"][0]
            if change == "dropped":
                r["pairs"].pop()
            if change == "order":
                row["order"].reverse()
            if change == "address":
                row["generated"]["pc"] = f["pcs"]["public"]
            if change == "partial":
                r["complete"] = False
            if change == "hash":
                row["public"]["diagnostics"]["field_sha256"] = "0" * 64
            if change == "mass":
                row["public"]["diagnostics"]["boundary_change"][0] += 0.01
            with self.assertRaises(ValueError):
                a.check_run(r, 1, f, checksum)
        info = deepcopy(f["results"]["generated"])
        info["min_pressure"] = -1
        with self.assertRaises(ValueError):
            a.check_report(info)
        code = (folder / "driver.s").read_text()
        with self.assertRaisesRegex(ValueError, "fused arithmetic"):
            a.inspect(code.replace("fmul", "fmadd"), f["pcs"])
        with self.assertRaisesRegex(ValueError, "clock or dispatch"):
            a.inspect(code.replace("blr\tx22", "blr\tx21"), f["pcs"])
