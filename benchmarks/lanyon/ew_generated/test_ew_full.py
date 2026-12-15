"""Check the archived two-wave solver study without a timing rerun."""

from copy import deepcopy
import unittest

import ew_audit as a
import ew_full as ew


class EulerWavesTests(unittest.TestCase):
    def test_reject_wrong_solution(self):
        q = ew.base.quadrant(10)
        ew.gaps(q, q.copy())
        bad = q.copy()
        bad[1, 2, 0] += 6e-8
        with self.assertRaisesRegex(ValueError, "field mismatch"):
            ew.gaps(q, bad)
        # The momentum change alone is below tolerance. Pressure must fail independently.
        bad = q.copy()
        bad[1, 2, 1:3] += 4.9e-8
        bad[1, 2, 3] -= 4.9e-8
        with self.assertRaisesRegex(ValueError, "field mismatch"):
            ew.gaps(q, bad)
        self.assertEqual(ew.restriction(q, ew.base.quadrant(20)), {"density": 0.0, "pressure": 0.0})

    def test_numerical_evidence(self):
        original = a.read(a.HERE / "checks.json")
        a.evidence(original)
        for key in a.METHODS:
            for error in (
                "reference",
                "paired",
                "symmetry",
                "balance",
                "policy",
                "1d",
                "2d",
                "source",
                "guard",
                "compile",
            ):
                with self.subTest(path=key, error=error):
                    data = deepcopy(original)
                    last = data["grids"][-1]
                    stats = last["paths"][key]
                    if error == "reference":
                        last["against_R38"][key]["pressure"] = 5.01e-8
                    elif error == "paired":
                        last["gaps"]["conserved"] = 5.01e-8
                    elif error == "symmetry":
                        stats["rho_symmetry"] = 5.1e-7
                    elif error == "balance":
                        stats["balance_residual"][3] = -1.1e-9
                    elif error == "policy":
                        data["small"]["runs"][1][key]["flattened"] += 1
                    elif error == "1d":
                        data["small"][key]["riemann"]["sonic_sod"]["axes"]["x"][2]["density_l1"] = 1.0
                    elif error == "2d":
                        last["differences"][key]["pressure"] = data["grids"][-2]["differences"][key][
                            "pressure"
                        ]
                    elif error == "source":
                        data["sources"]["solver/euler.c"] = "0" * 64
                    elif error == "guard":
                        data["small"][key]["geometry"]["partition_checks"]["retry_and_flatten"][
                            "flattened"
                        ] = 0
                    elif error == "compile":
                        data["build"]["args"].append("-ffast-math")
                    with self.assertRaises(ValueError):
                        a.evidence(data)

    def test_assembly(self):
        f = a.freeze(a.ARCHIVE)
        original = (a.ARCHIVE / "driver.s").read_text()
        for change in (
            original.replace("blr\tx22", "blr\tx23"),
            original + "\nfmla\n",
            original.replace("add\tx3, x3, #0xe9c", "add\tx3, x3, #0xe98", 1),
        ):
            with self.assertRaises(ValueError):
                a.inspect(change, f["pcs"])
        for key in a.METHODS:
            for axis in "xy":
                sym = f["assembly"][key][axis]["symbol"]
                with self.assertRaises(ValueError):
                    a.inspect(original.replace(sym, "_missing"), f["pcs"])

    def test_synthetic_processes(self):
        # Exercise the audit with invented durations before the first timed call.
        # Keep them entirely in memory. Never append these to a timing log.
        f = a.freeze(a.ARCHIVE)
        digest = a.sha(a.ARCHIVE / "freeze.json")
        runs = []
        for i, seed in enumerate(a.SEEDS, 1):
            rows = []
            for first in a.order(i):
                p = {"order": [first, *[k for k in a.METHODS if k != first]]}
                for k in a.METHODS:
                    p[k] = {
                        "ns": 100 if k == "generated" else 103,
                        "status": 0,
                        "pc": f["pcs"][k],
                        "diagnostics": deepcopy(f["results"][k]),
                    }
                rows.append(p)
            r = dict(
                complete=True,
                run=i,
                seed=seed,
                host=f["host"],
                freeze_sha256=digest,
                library_sha256=f["build"]["library_sha256"],
                warm=f["warm"],
                load_before=[1] * 3,
                load_after=[2] * 3,
                pairs=rows,
            )
            a.check_run(r, i, f, digest)
            runs.append(r)
        self.assertEqual(a.analyze(runs)["decision"], "Generated faster in all pairs")
        p = runs[0]["pairs"][0]
        p["public"]["ns"] = 102
        self.assertEqual(a.analyze(runs)["decision"], "Inconclusive")
        p["generated"]["diagnostics"].pop("field_sha256")
        with self.assertRaisesRegex(ValueError, "dispatch or bytes"):
            a.check_run(runs[0], 1, f, digest)
        runs[1]["pairs"].pop()
        with self.assertRaises(ValueError):
            a.check_run(runs[1], 2, f, digest)

    def test_results(self):
        self.assertEqual(a.replay(a.ARCHIVE), a.read(a.ARCHIVE / "paired.json"))
        f = a.freeze(a.ARCHIVE)
        checksum = a.sha(a.ARCHIVE / "freeze.json")
        for i in (1, 2):
            orig = a.read(a.ARCHIVE / f"run-{i}.json")
            for change in (
                "incomplete",
                "drop",
                "order",
                "dispatch",
                "bytes",
                "seed",
                "warm",
                "duration",
                "library",
            ):
                with self.subTest(run=i, error=change):
                    row = deepcopy(orig)
                    pair = row["pairs"][0]
                    if change == "incomplete":
                        row["complete"] = False
                    elif change == "drop":
                        row["pairs"].pop()
                    elif change == "order":
                        pair["order"].reverse()
                    elif change == "dispatch":
                        pair["public"]["pc"] = f["pcs"]["generated"]
                    elif change == "bytes":
                        pair["generated"]["diagnostics"]["field_sha256"] = "0" * 64
                    elif change == "seed":
                        row["seed"] += 1
                    elif change == "warm":
                        row["warm"] = {}
                    elif change == "duration":
                        pair["generated"]["ns"] = 0
                    elif change == "library":
                        row["library_sha256"] = "0" * 64
                    with self.assertRaises(ValueError):
                        a.check_run(row, i, f, checksum)
