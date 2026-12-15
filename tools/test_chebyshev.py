"""Tests for absorbing walk arithmetic, schedule balance and exact replay."""
import collections
import itertools
import unittest

import numpy as np

from tools.verify_chebyshev import verify, walk
from benchmarks.chebyshev.run import design


class Chebyshev(unittest.TestCase):
    def test_escape(self):
        c = [1]+[0]*56
        escaped = 0
        for k in range(146):
            escaped = 2*escaped+c[-1]
            c = walk(c)
            self.assertEqual(sum(c)+escaped,1<<(k+1))
        self.assertAlmostEqual(escaped/(1<<146),3.5409334726678666e-6,places=19)
        self.assertEqual(walk([1,0]),[0,2])
        self.assertEqual(walk([0,2]),[2,0])

    def test_basis(self):
        # Identity matrix, centered nonzero field, m=1. The first update
        # moves to degree one, then half of the weight escapes.
        q = np.arange(9.).reshape(3,3)
        rows = np.zeros((3,3,5))
        rows[:,:,0] = 1.
        basis = np.stack([q-4]*3)
        out = .5*q+2
        args = [rows,q,out,2,basis,4.,'2']
        self.assertEqual(verify(*args),(2,2))
        for field, index, change in ((basis,(1,1,1),.01),(out,(1,1),.01),(rows,(1,1,0),-2)):
            original = field[index]
            field[index] += change
            with self.assertRaises(ValueError):
                verify(*args)
            field[index] = original
        with self.assertRaises(ValueError):
            verify(*args[:-1],'1.999')

    def test_schedule(self):
        schedules=list(design())
        self.assertEqual(collections.Counter(r["process"] for r in schedules),{i:8 for i in range(6)})
        for flow in (True,False):
            selected=[r for r in schedules if r["shear"]==flow]
            self.assertEqual(len(set((r["phase"],tuple(r["mode"]),r["replicate"]) for r in selected)),24)
            for condition in ("fresh","reused"):
                orders=[tuple(r["order"][condition]) for r in selected]
                self.assertCountEqual(orders,itertools.permutations(orders[0]))

class LocalSolver(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import tempfile
        from tools import chebyshev
        work = tempfile.TemporaryDirectory()
        cls.addClassCleanup(work.cleanup)
        cls.lib = chebyshev.build(work.name)
        cls.solve = staticmethod(chebyshev.solve)

    def test_mixed_batch(self):
        n=32
        y,x=np.mgrid[0:n,0:n]
        q=np.stack((np.ones_like(x,dtype=float),np.sin(x*.9+y*.3)),axis=2)
        east=.02*np.sin(y*2*np.pi/n)
        north=np.zeros_like(east)
        out,report=self.solve(self.lib,q,east,north,.02,1,degree=1,tolerance="1e-8",verify=True)
        self.assertEqual([a["method"] for a in report["tracers"]],["chebyshev","repeated"])
        self.assertTrue(report["verified_against_stored_rows"])
        self.assertTrue(all("exact_discrete_bound" in a for a in report["tracers"]))
        np.testing.assert_array_equal(out[:,:,0],q[:,:,0])
        with self.assertRaises(ValueError):
            self.solve(self.lib,q,east,north,.02,1,tolerance="0",verify=True)

    def test_reject(self):
        q=np.ones((8,8,1))
        x=np.zeros((8,8))
        for kwargs in (dict(degree=0),dict(degree=True),dict(tolerance="-1")):
            with self.assertRaises(ValueError):
                self.solve(self.lib,q,x,x,.1,1,**kwargs)
        for field,east in ((q,x[:7]),(q[:7],x),(q.astype(np.float32),x),(q,x+2)):
            with self.assertRaises(ValueError):
                self.solve(self.lib,field,east,x,.1,1)
        x[2,3]=.05
        with self.assertRaises(ValueError):
            self.solve(self.lib,q,x,x,.1,1)
