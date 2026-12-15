"""Test gas fixture admissibility and independent characteristic references."""

from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "flux_audit"))

from models import model_for
import models
from rational import Polynomial
from gas import _check_cleaning_block
from gas import lines, pairs, pressure, speed, validate


def model(family, dimension):
    repository = "IdealMHD" if family.endswith("mhd") else "CompressibleEuler"
    return model_for(repository, f"{family}_{dimension}d")


class GasTests(unittest.TestCase):
    def test_fixture_shape_admissibility_and_binary64_conversion(self):
        families = ("isothermal_euler", "compressible_euler", "ideal_mhd", "hyperbolic_ideal_mhd")
        for family in families:
            for dimension in (1, 2, 3):
                m = model(family, dimension)
                keys = {*m.axes, *m.parameters, *m.state}
                for axis in m.axes:
                    with self.subTest(family=family, dimension=dimension, axis=axis):
                        fixtures = pairs(m, axis)
                        self.assertEqual(len(fixtures), 40)
                        self.assertEqual(fixtures, pairs(m, axis))
                        self.assertEqual(len({(tuple(sorted(a.items())), tuple(sorted(b.items())))
                                              for a, b in fixtures.values()}), 40)
                        for left, right in fixtures.values():
                            for tangent in m.axes:
                                if tangent != axis:
                                    self.assertEqual(left[tangent], right[tangent])
                            self.assertEqual(set(left), keys)
                            self.assertEqual(set(right), keys)
                            self.check_pair(m, axis, left, right)
                        for name, line in lines(m, axis).items():
                            self.assertEqual(len(line), 8)
                            self.assertEqual([point[axis] for point in line], [Fraction(2*i+1, 2) for i in range(8)])
                            self.assertGreater(len({tuple(p[field] for field in m.state) for p in line}), 1)
                            if m.kind == "mhd" and name != "cleaning_dominant":
                                self.assertEqual(len({point["B" + axis] for point in line}), 1)
                            for left, right in zip(line, line[1:] + line[:1], strict=True):
                                self.check_pair(m, axis, left, right)
                                self.assertLessEqual(speed(m, axis, left) / 64, Decimal(1) / 4)

    def check_pair(self, m, axis, left, right):
        validate(m, axis, left, right)
        for point in (left, right):
            self.assertGreater(point["rho"], 0)
            self.assertGreater(pressure(m, point), 0)
            for value in point.values():
                self.assertIsInstance(value, Fraction)
                self.assertEqual(value, Fraction.from_float(float(value)))

    def test_euler_and_isothermal_speeds(self):
        iso = model("isothermal_euler", 1)
        q = {"x": Fraction(0), "rho": Fraction(2), "mom": Fraction(-2), "vt": Fraction(3, 4)}
        self.assertEqual(pressure(iso, q), Fraction(9, 8))
        self.assertEqual(speed(iso, "x", q), Decimal("1.75"))
        euler = model("compressible_euler", 2)
        q = {"x": Fraction(0), "y": Fraction(0), "rho": Fraction(1), "momx": Fraction(-1, 2),
             "momy": Fraction(3, 4), "energy": Fraction(45, 32), "gas_gamma": Fraction(3, 2)}
        self.assertEqual(pressure(euler, q), Fraction(1, 2))
        with localcontext() as context:
            context.prec = 90
            sound = Decimal("0.75").sqrt()
            self.assertLess(abs(speed(euler, "x", q) - (Decimal("0.5") + sound)), Decimal("1e-75"))
            self.assertLess(abs(speed(euler, "y", q) - (Decimal("0.75") + sound)), Decimal("1e-75"))

    def test_mhd_normal_transverse_and_degenerate_root(self):
        mhd = model("ideal_mhd", 3)
        fixtures = pairs(mhd, "y")
        parallel = fixtures["parallel_rest_equal"][0]
        transverse = fixtures["transverse_rest_equal"][0]
        self.assertEqual(parallel["By"], Fraction(5, 4))
        self.assertEqual(transverse["By"], 0)
        self.assertEqual(speed(mhd, "y", parallel), Decimal("1.25"))
        with localcontext() as context:
            context.prec = 90
            expected = Decimal("2.3125").sqrt()
            self.assertLess(abs(speed(mhd, "y", transverse) - expected), Decimal("1e-75"))
        repeated_root = parallel | {"gas_gamma": Fraction(2), "By": Fraction(1, 2), "energy": Fraction(1, 4)}
        self.assertEqual(speed(mhd, "y", repeated_root), Decimal("0.5"))

    def test_cleaning_dominates_and_uses_no_cleaning_energy(self):
        mhd = model("hyperbolic_ideal_mhd", 2)
        for q in pairs(mhd, "y")["cleaning_dominant"]:
            self.assertEqual(q["chi"], 1)
            self.assertEqual(speed(mhd, "y", q), Decimal(1))
            self.assertEqual(pressure(mhd, q), Fraction(1, 8))
            self.assertLess(speed(mhd, "y", q | {"chi": Fraction(0)}), Decimal(1))
        for q in lines(mhd, "y")["cleaning_dominant"]:
            self.assertEqual(speed(mhd, "y", q), Decimal(1))

    def test_cleaning_speed_rejects_wrong_flux_rows(self):
        mhd = model("hyperbolic_ideal_mhd", 3)
        q = pairs(mhd, "y")["cleaning_rest_equal"][0] | {"chi": Fraction(0)}
        exact = models.reference(mhd, "y")
        self.addCleanup(_check_cleaning_block.cache_clear)
        mutations = {
            "flux_psi": 2 * exact["flux_psi"],
            "flux_By": exact["flux_By"] + Polynomial.variable("momx"),
        }
        for row, polynomial in mutations.items():
            with self.subTest(row=row), patch.object(models, "reference", return_value=exact | {row: polynomial}):
                _check_cleaning_block.cache_clear()
                with self.assertRaisesRegex(ValueError, f"cleaning flux row {row}"):
                    speed(mhd, "y", q)

    def test_validation_rejects_inadmissible_inputs(self):
        mhd = model("hyperbolic_ideal_mhd", 2)
        q = pairs(mhd, "y")["moving_equal"][0]
        for key, value in (("rho", Fraction(0)), ("energy", Fraction(1, 64)), ("chi", Fraction(17, 16)),
                           ("chi", -Fraction(1, 16)), ("gas_gamma", Fraction(1)), ("By", float("nan"))):
            with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                validate(mhd, "y", q, q | {key: value})
        with self.assertRaisesRegex(ValueError, "same parameters"):
            validate(mhd, "y", q, q | {"chi": Fraction(1)})
        with self.assertRaisesRegex(ValueError, "Missing gas input"):
            validate(mhd, "y", q, {key: value for key, value in q.items() if key != "psi"})
        iso = model("isothermal_euler", 1)
        q = pairs(iso, "x")["rest_equal"][0]
        with self.assertRaisesRegex(ValueError, "Isothermal sound speed"):
            validate(iso, "x", q, q | {"vt": Fraction(0)})


if __name__ == "__main__":
    unittest.main()
