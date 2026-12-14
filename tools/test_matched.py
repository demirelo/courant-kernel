"""Offline checks of the reference, paired design and evidence validator."""
import json
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"benchmarks"/"ad2"))
import audit
import trial
from trial import ref


class MatchedTests(unittest.TestCase):
    def test_schedule(self):
        rows = list(trial.schedule())
        self.assertEqual(sorted(x["index"] for x in rows),list(range(50)))
        for i in range(0,50,10):
            group = rows[i:i+10]
            for c in trial.CASES:
                self.assertEqual(sum(x["first"][c]=="ck" for x in group),5)
                self.assertEqual(sum(x["cases"][0]==c for x in group),5)

    def test_fourier_initial_derivative(self):
        # Independent physical-space quadrature of v.grad(q) + diffusion
        # checks signs, x/y coupling, phases and integration over each cell.
        n, m, l = 32, 2, -1
        quad, w = np.polynomial.legendre.leggauss(6)
        pts = (np.arange(n)[:,None]+.5+quad/2)*ref.TAU/n
        x,y = pts[None,None,:,:],pts[:,:,None,None]
        wave = np.exp(1j*(m*x+l*y))
        for shear in (False,True):
            adv = m*np.sin(y) if shear else m*np.sin(x)*np.cos(y)-l*np.cos(x)*np.sin(y)
            rhs = wave*(-1j*adv-ref.D*ref.TAU**2*(m*m+l*l))
            expected = np.einsum("ijkl,j,l->ik",rhs,w,w)/4
            start = ref.plane(n,m,l)
            t = ref.T
            try:
                ref.T = 1e-6
                end = ref.evolve(m,l,8,1,shear,n)
                np.testing.assert_allclose((end-start)/ref.T,expected,rtol=0,atol=4e-6)
            finally:
                ref.T = t

    def test_record_and_report(self):
        data = json.loads(audit.FILE.read_text())
        self.assertEqual(audit.report(data),(audit.HERE/"README.md").read_text().split(audit.MARK)[1].strip())
        for c in trial.CASES:
            pairs = [r["measurements"][c]["pair"] for r in data["batches"]]
            import statistics
            ratio = statistics.median(p["lanyon"]["ns"]/p["ck"]["ns"] for p in pairs)
            self.assertAlmostEqual(ratio,audit.stats(data,c)["ratio"],places=13)

    def test_arm64_record(self):
        import arm64_trial
        import statistics
        record = json.loads((trial.HERE/"arm64-m4-max.json").read_text())
        self.assertEqual(record["source_sha256"],trial.digest((trial.HERE/"arm64.cpp").read_bytes()))
        self.assertEqual(record["flags"],arm64_trial.FLAGS)
        self.assertEqual(len(record["rows"]),24)
        report = (trial.HERE/"ARM64.md").read_text()
        for case in ("swept","primed"):
            rows = [r for r in record["rows"] if r["condition"]==case]
            self.assertEqual(sorted(r["batch"] for r in rows),list(range(12)))
            for method in arm64_trial.NAMES:
                self.assertEqual(sum(r["first"]==method for r in rows),6)
            for row in rows:
                self.assertTrue(row["bitwise_equal"])
                self.assertEqual(next(iter(row["ns"])),row["first"])
                self.assertGreater(row["ns"]["asm"],row["ns"]["cpp"])
            ratio = statistics.median(r["ns"]["asm"]/r["ns"]["cpp"] for r in rows)
            self.assertIn(f"{ratio:.3f}×",report)
            for key in arm64_trial.NAMES:
                ms = statistics.median(r["ns"][key] for r in rows)/1e6
                self.assertIn(f"{ms:.2f} ms",report)

    def test_invalid_records(self):
        raw = audit.FILE.read_text()
        for change in ("compiler_flags","schedule","drift","gap","time","error","input","stale","reuse"):
            d = json.loads(raw)
            r = d["batches"][0]
            p = r["measurements"]["fresh"]
            if change=="compiler_flags":
                d["metadata"]["flags"].append("-ffast-math")
            elif change=="schedule":
                r["cases"].reverse()
            elif change=="drift":
                p["pair"]["lanyon"]["drift"] = 1e-6
            elif change=="gap":
                p["gap"] = .1
            elif change=="time":
                p["pair"]["ck"]["setup_ns"] += 1
            elif change=="error":
                d["shear"]["measurements"]["fresh"]["pair"]["ck"]["error"] = .00995
            elif change=="input":
                r["inputs"][1] = r["inputs"][0]
            elif change=="stale":
                d["metadata"]["hashes"]["solver/ck_ad2.c"] = "obsolete"
            else:
                r["measurements"]["reused"]["pair"]["ck"]["setup_ns"] = 10
            with self.subTest(change=change), self.assertRaises(ValueError):
                audit.validate(d)
