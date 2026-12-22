"""Native interface checks and independent comparisons, without external downloads."""
import copy
import ctypes as ct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

from tools import ad2
from benchmarks.ad2 import reference as ref
from benchmarks.ad2 import run


class SolverTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = tempfile.TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        cls.lib = ad2.build(folder.name)

    def test_manufactured(self):
        n = 64
        q, e, v = ad2.demo(n)
        result, info = ad2.solve(self.lib, q, e, v, .002, 1)
        expected = .5 + .5*(ref.plane(n,1,1) *
                             np.exp(-2*ref.TAU**2*.002 - 1j*ref.TAU/16)).real
        self.assertEqual(info["steps"], 37)
        np.testing.assert_allclose(result[:,:,0], expected, atol=.002, rtol=0)

    def test_rolling_faces(self):
        n = 13
        q = np.random.default_rng(9).normal(size=(n,n,3))
        east, north = ref.faces(n, shift=(1,2))
        d, t = .01, .005
        actual, info = ad2.solve(self.lib,q,east,north,d,t)
        self.assertEqual(info["steps"], 1)
        expected = q.copy()
        for a, axis in [(east,1), (north,0)]:
            shifted = np.roll(q,-1,axis)
            flux = .5*a[:,:,None]*(q + shifted) - d*n*(shifted-q)
            expected -= n*t*(flux - np.roll(flux,1,axis))
        np.testing.assert_allclose(actual,expected,atol=2e-15,rtol=0)

    def test_rejects(self):
        q, e, v = ad2.demo(32)
        for bad in (q[:,:,0], q[:0], q[:3], q.astype(complex), q[:,:,:0], q*np.nan):
            with self.assertRaises(ValueError):
                ad2.solve(self.lib,bad,e,v,.01,1)
        with self.assertRaisesRegex(ValueError,"Peclet"):
            ad2.solve(self.lib,q,e,v,1e-5,1)
        e[0,0] = .06
        with self.assertRaisesRegex(ValueError,"divergence"):
            ad2.solve(self.lib,q,e,v,.01,1)

    def test_divergence_scaling(self):
        q = np.ones((8,8,1))
        e, v = np.zeros((8,8)), np.zeros((8,8))
        e[1,2] = 1e-13
        with self.assertRaisesRegex(ValueError,"divergence"):
            ad2.solve(self.lib, q, e, v, 1, .001, tol=1e-11)
        big = tuple(1e6*x for x in ref.faces(64))
        actual,info = ad2.solve(self.lib,np.ones((64,64,1)),*big,1e6,1e-9)
        np.testing.assert_allclose(actual,1,rtol=0,atol=1e-13)
        self.assertGreaterEqual(info["sup_growth_factor_estimate_per_step"],1)

    def test_growth_over_multiple_steps(self):
        q, e, v = ad2.demo(64)
        e[0, 0] += 1e-15
        _, info = ad2.solve(self.lib, q, e, v, .002, 1)
        step = info["sup_growth_increment_per_step"]
        total = info["sup_growth_increment_full_run"]
        self.assertGreater(info["steps"], 1)
        self.assertGreater(step, 0)
        self.assertGreater(total, step)
        self.assertGreater(info["sup_growth_factor_estimate_full_run"],
                           info["sup_growth_factor_estimate_per_step"])
        from decimal import Decimal, localcontext
        with localcontext() as ctx:
            ctx.prec = 60
            expected = (1 + Decimal.from_float(step))**info["steps"] - 1
            self.assertAlmostEqual(total / float(expected), 1, places=14)
        _, zero = ad2.solve(self.lib, *ad2.demo(64), .002, 1)
        self.assertEqual(zero["sup_growth_factor_estimate_full_run"], 1)
        self.assertEqual(zero["sup_growth_increment_full_run"], 0)

    def test_prepared_solver_parity(self):
        _, e, v = ad2.demo(64)
        e[0, 0] += 1e-15
        east, north = e.copy(), v.copy()
        fields = np.random.default_rng(4).normal(size=(3, 64, 64, 2))
        inputs = [*fields, fields[0, ::-1], np.ones((64, 64, 2), dtype=int)]
        with ad2.PreparedSolver(self.lib, east, north, .002, .1, batch=2) as prepared:
            east.fill(np.nan)
            north.fill(np.nan)
            results = [prepared.solve(q) for q in inputs]
        for q, (actual, info) in zip(inputs, results):
            expected, expected_info = ad2.solve(self.lib, q, e, v, .002, .1)
            np.testing.assert_array_equal(actual, expected)
            self.assertEqual(info, expected_info)
        self.assertGreater(info["steps"], 1)
        self.assertGreater(info["sup_growth_increment_per_step"], 0)

    def test_prepared_solver_errors_and_lifetime(self):
        q, e, v = ad2.demo(32)
        destroy = self.lib.ck_ad2_plan_destroy
        with mock.patch.object(self.lib, "ck_ad2_plan_destroy", wraps=destroy) as spy:
            for faces, batch in (((e[:3], v), 1), ((e, v[:3]), 1),
                                 ((e.astype(complex), v), 1), ((e, v), 0),
                                 ((e, v), ct.c_size_t(-1).value + 2)):
                with self.assertRaises(ValueError):
                    ad2.PreparedSolver(self.lib, *faces, .002, .1, batch=batch)
            with self.assertRaisesRegex(ValueError, "Peclet"):
                ad2.PreparedSolver(self.lib, e, v, 1e-5, .1)
            spy.assert_not_called()
            with self.assertRaisesRegex(RuntimeError, "body"):
                with ad2.PreparedSolver(self.lib, e, v, .002, .1) as prepared:
                    for operation in (copy.copy, copy.deepcopy):
                        with self.assertRaises(TypeError):
                            operation(prepared)
                    for bad in (q[:, :, 0], q[:31, :31], np.repeat(q, 2, axis=2),
                                q[:, :, :0], q.astype(complex), q*np.nan):
                        with self.assertRaises(ValueError):
                            prepared.solve(bad)
                    actual, info = prepared.solve(q)
                    spy.assert_not_called()
                    raise RuntimeError("body")
            spy.assert_called_once()
            prepared.close()
            spy.assert_called_once()
        for action in (prepared.__enter__, lambda: prepared.solve(q)):
            with self.assertRaisesRegex(ValueError, "closed"):
                action()
        expected, expected_info = ad2.solve(self.lib, q, e, v, .002, .1)
        np.testing.assert_array_equal(actual, expected)
        self.assertEqual(info, expected_info)

    def test_cli(self):
        q, e, v = ad2.demo(32)
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            np.savez(p/"input.npz", initial=q, east=e, north=v)
            cmd = [sys.executable, str(ad2.ROOT/"tools/ad2.py"), "--input", "input.npz",
                   "--out", "out.npy"]
            subprocess.run(cmd,cwd=p,check=True,capture_output=True)
            expected,_ = ad2.solve(self.lib,q,e,v,.002,1)
            np.testing.assert_array_equal(np.load(p/"out.npy"),expected)
            self.assertNotEqual(subprocess.run(cmd,cwd=p,capture_output=True).returncode,0)

    def test_reference_translation(self):
        basis = [ref.plane(32,*m) for m in ref.MODES]
        np.testing.assert_allclose(ref.tracers(basis,(13,7)),ref.tracers(basis),atol=1e-14,rtol=0)

    def test_integrity_and_failure_gate(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            bad = p/"wrong.c"
            bad.write_text("")
            with self.assertRaisesRegex(ValueError,"digest mismatch"):
                run.compile_adapter(p,bad)
        ok = {"methods": {name:dict(ns=1,passed=True,max_error=0) for name in run.PATHS}}
        no = {"methods": {**ok["methods"],"ck":dict(ns=1,passed=False,max_error=.5)}}
        self.assertFalse(run.summarize([ok]*49+[no],ok)["eligible"])
        self.assertFalse(run.summarize([ok]*50,no)["ratios"])
        self.assertFalse(run.summarize([ok]*50,ok)["direct_2x"])


if __name__ == "__main__":
    unittest.main()
