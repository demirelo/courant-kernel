"""Independent Fourier checks, planner boundaries and matched design tests."""
import collections
import itertools
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

from benchmarks.synthesis import audit_trial as audit
from benchmarks.synthesis import run_trial as run
from tools import ad2, synthesize as syn


class Synthesis(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = tempfile.TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        cls.lib = syn.build(folder.name)

    def test_numpy_spectrum(self):
        rng = np.random.default_rng(223)
        for n in (8,32,128):
            d = .125/n
            v = (.1875,-.125)
            e,f = (np.full((n,n),a) for a in v)
            with syn.Plan(self.lib,e,f,3,d,1,"fourier") as p:
                for scale in (1.,1e-80,1e80,0.):
                    q = scale*rng.normal(size=(n,n,3))
                    out,m = p.solve(q)
                    angles = 2*np.pi*np.fft.fftfreq(n)
                    x,y = angles[None,:],angles[:,None]
                    z = (1+2*d*n*n*m["dt"]*(np.cos(x)+np.cos(y)-2)
                         -1j*m["dt"]*n*(v[0]*np.sin(x)+v[1]*np.sin(y)))
                    spectrum = np.fft.fft2(q,axes=(0,1))*z[:,:,None]**m["steps"]
                    oracle = np.fft.ifft2(spectrum,axes=(0,1)).real
                    repeat,_ = ad2.solve(self.lib,q,e,f,d,1)
                    norm = np.abs(q).max()
                    for expected in (repeat,oracle):
                        np.testing.assert_allclose(out,expected,rtol=0,atol=1e-10*norm)
                    self.assertLessEqual(out.max(),q.max()+1e-11*norm)
                    self.assertGreaterEqual(out.min(),q.min()-1e-11*norm)
                    self.assertEqual(m["executed"],"fourier")

    def test_modes_and_reuse(self):
        n = 128
        q,e,f = ad2.demo(n)
        with syn.Plan(self.lib,e,f,1,.002,1) as p:
            for mode in (q, np.eye(n)[:,:,None],np.zeros_like(q)):
                actual,m = p.solve(mode)
                reference,_ = ad2.solve(self.lib,mode,e,f,.002,1)
                self.assertEqual(m["executed"],"fourier")
                np.testing.assert_allclose(actual,reference,atol=1e-10,rtol=0)
            with self.assertRaises(ValueError):
                p.solve(q*np.inf)
            with self.assertRaises(ValueError):
                p.solve(q[:2])
        with self.assertRaises(ValueError):
            p.solve(q)

    def test_strict_selection(self):
        for n,reason in [(64,"cost"),(127,"unsupported_grid"),(128,"variable_faces")]:
            q,e,f = ad2.demo(n)
            if n==128:
                e[0,:] = np.nextafter(e[0,:],np.inf)
            with syn.Plan(self.lib,e,f,1,.002,1) as p:
                _,m = p.solve(q)
                self.assertEqual((m["executed"],m["reason"]),("repeated",reason))
            if n!=64:
                with self.assertRaises(ValueError):
                    syn.Plan(self.lib,e,f,1,.002,1,"fourier")

    def test_cli(self):
        with tempfile.TemporaryDirectory() as td:
            folder=Path(td)
            q,e,f=ad2.demo(128)
            np.savez(folder/"in.npz",initial=q,east=e,north=f)
            cmd=[sys.executable,str(ad2.ROOT/"tools/synthesize.py"),"--input","in.npz","--out","out.npy"]
            p=subprocess.run(cmd,cwd=folder,check=True,capture_output=True)
            self.assertEqual(json.loads(p.stdout)["executed"],"fourier")
            np.testing.assert_allclose(np.load(folder/"out.npy"), ad2.solve(self.lib,q,e,f,.002,1)[0],
                                       atol=1e-10,rtol=0)
            self.assertNotEqual(subprocess.run(cmd,cwd=folder,capture_output=True).returncode,0)


class Evidence(unittest.TestCase):
    def test_balanced(self):
        rows = list(run.schedule())
        self.assertEqual(len({(*r["velocity"],r["phase"]) for r in rows}),24)
        for c in run.CASES:
            orders = [tuple(r["order"][c]) for r in rows]
            self.assertEqual(set(orders),set(itertools.permutations(run.ARMS)))
            counts = collections.Counter((a,b) for order in orders for a,b in zip(order,order[1:]))
            self.assertEqual(set(counts.values()),{6})
            for i in range(0,24,4):
                self.assertEqual(sum(next(iter(r["order"]))==c for r in rows[i:i+4]),2)
                for j in range(4):
                    self.assertEqual({o[j] for o in orders[i:i+4]},set(run.ARMS))

    def test_audit(self):
        raw = audit.FILE.read_text()
        table = audit.tables(json.loads(raw))
        self.assertEqual(table,(audit.FILE.parent/"README.md").read_text().split(audit.MARK)[1].strip())
        for key,value in (("executed","repeated"),("drift",.2),("error",.02),("warm_ns",0),
                          ("ns",0),("minimum",-.01),("steps",582)):
            data=json.loads(raw)
            data["rows"][-1]["data"]["reused"]["methods"]["lanyon_auto"][key]=value
            with self.subTest(key=key), self.assertRaises(ValueError):
                audit.validate(data)
