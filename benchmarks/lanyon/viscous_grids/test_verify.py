"""Regression checks for certified averages, periodic axes and exact witnesses."""

from fractions import Fraction
import math
import unittest

import numpy as np

import fixtures
import native
import reference
import verify


class TestAverages(unittest.TestCase):
    def test_diagonal_quadrature_and_symmetry(self):
        for d,n in ((2,32),(3,16)):
            phases,check = fixtures.diagonal_values(n,d,0.0,fixtures.TIME)
            self.assertLess(check["fourier_tail_bound"],1e-30)
            self.assertEqual([x["phase"] for x in check["quadrature"]],[0,n//3,3*n//4])
            self.assertAlmostEqual(math.fsum(phases),0.0,places=15)
            for x in check["quadrature"]:
                self.assertLessEqual(x["gap"],x["quadrature_remainder_bound"]+2*check["max_enclosure_radius"])

    def test_axis_orientation_and_pde(self):
        d,n = 3,16
        for axis,fixture in enumerate("xyz"):
            field,check = fixtures.analytic(fixture,d,n,0.5,fixtures.TIME)
            self.assertTrue(check["rounding_certified"])
            native_axis = d-1-axis
            self.assertGreater(np.max(abs(np.roll(field,1,native_axis)-field)),0.0)
            for other in set(range(d))-{native_axis}:
                np.testing.assert_array_equal(field,np.roll(field,1,other))
        for d in (2,3):
            self.assertLess(fixtures.pde_residual("diagonal",d,-0.5,fixtures.TIME,0.3125),1e-50)
            self.assertLess(fixtures.pde_residual("x",d,-0.5,fixtures.TIME,0.3125),1e-50)

    def test_distinct_translations(self):
        identifiers = set()
        for d,grids in fixtures.TIMING_GRIDS.items():
            for n in grids:
                for name in fixtures.TIMING_NAMES:
                    base = fixtures.timing_initial(name,d,n)
                    for variant in fixtures.VARIANTS:
                        shift = fixtures.timing_shift(variant,d)
                        sample = fixtures.translate(base,shift)
                        identifiers.add(native.field_sha256(sample))
                        np.testing.assert_array_equal(fixtures.undo_translation(sample,variant),base)
                        for a,b in verify.translated_views(n,shift):
                            np.testing.assert_array_equal(sample[a],base[b])
        self.assertEqual(len(identifiers),200)
        with self.assertRaises(ValueError):
            fixtures.timing_shift(24,3)


class TestRationalOracle(unittest.TestCase):
    def test_manual_checkerboard_equality(self):
        d,n,dt,nu = 2,2,Fraction(1,4),Fraction(1,16)
        q = {i:Fraction((-1)**sum(i),4) for i in reference.points(d,n)}
        states,slopes,zeros = reference.rational_step(q,d,n,dt,nu)
        self.assertTrue(all(x == 0 for state in states[:2] for x in state.values()))
        self.assertEqual(states[2],{i:x/2 for i,x in q.items()})
        self.assertEqual(slopes,([0,0],[0,0]))
        self.assertEqual(zeros,([0,0],[4,4]))

    def test_every_direction_has_distinct_mutation_witnesses(self):
        for d in (2,3):
            q = verify.signed_values(d,5)
            controls = (q,d,5,Fraction(1,128),Fraction(1,64))
            good,slopes,_ = reference.rational_step(*controls)
            self.assertTrue(all(slopes[0]))
            for axis in range(d):
                for label in ("axis","seam","flux_sign","viscosity_sign","viscosity_factor","dx_power","slope"):
                    bad,_,_ = reference.rational_step(*controls,(label,axis))
                    self.assertGreater(max(abs(x[i]-y[i]) for x,y in zip(good,bad,strict=True) for i in q),Fraction(1,10000))


if __name__ == "__main__":
    unittest.main()
