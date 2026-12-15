"""Test vector LF synthesis and exact predecessor certificates without adapters."""

from decimal import Decimal, localcontext
from fractions import Fraction
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lf_audit"))

from synthesis import _fast_branch, synthesize
from models import model_for, reference
import field
import gas


def flux(model, axis, q):
    values = reference(model, axis, q)
    return {name: float(values["flux_" + name]) for name in model.state}


def vlasov_states(charge, mass, electric):
    base = dict(x=Fraction(0), vx=Fraction(0), q=charge, m=mass, Ex=electric)
    return base | {"f": Fraction(1, 4)}, base | {"vx": Fraction(1, 2), "f": Fraction(3, 4)}


class SynthesisTests(unittest.TestCase):
    def test_exact_vlasov_acceleration_requires_round_up(self):
        model = model_for("ElectrostaticVlasov", "es_vlasov_1x1v")
        axis = "vx"
        left, right = vlasov_states(Fraction(1, 2), Fraction(3, 4), Fraction(1, 2))
        result, cert = synthesize(model, axis, left, right, flux(model, axis, left), flux(model, axis, right))
        rounded_down = float(Fraction(1, 3))
        self.assertEqual(result.speed2, math.nextafter(rounded_down, math.inf))
        self.assertEqual(result.speed1, -result.speed2)
        self.assertTrue(cert["predecessor_rejected"])
        self.assertEqual(cert["predecessor_hex"], rounded_down.hex())
        self.assertEqual(cert["predecessor_endpoint_accepted"], [False, False])
        self.assertFalse(result.guarded)

    def test_zero_and_subnormal_speed(self):
        model = model_for("ElectrostaticVlasov", "es_vlasov_1x1v")
        zeros = dict.fromkeys(model.state, 0.0)
        left, right = vlasov_states(Fraction(1, 2), Fraction(1), Fraction(0))
        result, cert = synthesize(model, "vx", left, right, zeros, zeros)
        self.assertEqual(result.speed2, 0.0)
        self.assertEqual(result.minus, zeros)
        self.assertEqual(result.plus, zeros)
        self.assertIsNone(cert["predecessor_hex"])
        self.assertIsNone(cert["predecessor_rejected"])
        minsub = math.ulp(0.0)
        left, right = vlasov_states(Fraction(1, 2), Fraction(1), Fraction.from_float(minsub))
        result, cert = synthesize(model, "vx", left, right, zeros, zeros)
        self.assertEqual(result.speed2, minsub)
        self.assertEqual(float.fromhex(cert["predecessor_hex"]), 0.0)
        self.assertTrue(cert["predecessor_rejected"])

    def test_fast_branch_excludes_positive_quartic_below_slow_root(self):
        self.assertGreater(1 - 13 + 36, 0)
        self.assertFalse(_fast_branch(Fraction(1), Fraction(4), Fraction(9), Fraction(9)))
        self.assertFalse(_fast_branch(Fraction(2), Fraction(4), Fraction(9), Fraction(9)))
        self.assertFalse(_fast_branch(Fraction(-3), Fraction(4), Fraction(9), Fraction(9)))
        self.assertTrue(_fast_branch(Fraction(3), Fraction(4), Fraction(9), Fraction(9)))

    def test_certificates_against_independent_characteristics(self):
        variants = (
            ("ElectrostaticVlasov", "es_vlasov_1x1v"),
            ("MaxwellEquations", "hyperbolic_maxwell_2d"),
            ("GeneralRelativisticMaxwell", "gr_hyperbolic_maxwell_2d"),
            ("CompressibleEuler", "isothermal_euler_2d"),
            ("CompressibleEuler", "compressible_euler_3d"),
            ("IdealMHD", "ideal_mhd_1d"),
            ("IdealMHD", "hyperbolic_ideal_mhd_3d"),
        )
        for repository, variant in variants:
            model = model_for(repository, variant)
            provider = gas if model.kind in ("mhd", "euler", "isothermal") else field
            for axis in model.axes:
                for label, (left, right) in provider.pairs(model, axis).items():
                    with self.subTest(variant=variant, axis=axis, label=label):
                        fl, fr = flux(model, axis, left), flux(model, axis, right)
                        result, cert = synthesize(model, axis, left, right, fl, fr)
                        expected = max(provider.speed(model, axis, left), provider.speed(model, axis, right))
                        self.check_speed(result, cert, expected)
                        self.assertEqual(result.flux_left, fl)
                        self.assertEqual(result.flux_right, fr)
                        for name in model.state:
                            jump = fr[name] - fl[name]
                            penalty = result.speed2 * (float(right[name]) - float(left[name]))
                            self.assertEqual(result.minus[name], (jump - penalty) / 2)
                            self.assertEqual(result.plus[name], (jump + penalty) / 2)
                            if left == right:
                                self.assertEqual(result.minus[name], 0.0)
                                self.assertEqual(result.plus[name], 0.0)

    def check_speed(self, result, cert, expected):
        self.assertEqual(result.speed1, -result.speed2)
        self.assertEqual(result.speed2.hex(), cert["speed_hex"])
        self.assertEqual(cert["endpoint_accepted"], [True, True])
        if expected == 0:
            self.assertEqual(result.speed2, 0)
            self.assertIsNone(cert["predecessor_rejected"])
            return
        self.assertTrue(cert["predecessor_rejected"])
        self.assertFalse(all(cert["predecessor_endpoint_accepted"]))
        previous = math.nextafter(result.speed2, -math.inf)
        self.assertEqual(previous.hex(), cert["predecessor_hex"])
        with localcontext() as context:
            context.prec = 100
            error_band = expected * Decimal("1e-65")
            self.assertGreaterEqual(Decimal.from_float(result.speed2), expected - error_band)
            self.assertLess(Decimal.from_float(previous), expected + error_band)

    def test_reject_inadmissible_nonfinite_inexact_and_overflow(self):
        m = model_for("CompressibleEuler", "compressible_euler_1d")
        left, right = gas.pairs(m, "x")["signed_jump"]
        fl, fr = flux(m, "x", left), flux(m, "x", right)
        for bad in (left | {"rho": Fraction(0)}, left | {"energy": math.inf}, left | {"x": Fraction(1, 3)}):
            with self.assertRaises(ValueError):
                synthesize(m, "x", bad, right, fl, fr)
        with self.assertRaisesRegex(ValueError, "Physical flux arrays"):
            synthesize(m, "x", left, right, fl | {"rho": math.nan}, fr)
        maximum = float.fromhex("0x1.fffffffffffffp+1023")
        with self.assertRaisesRegex(OverflowError, "Nonfinite LF arithmetic"):
            synthesize(m, "x", left, right, fl | {"rho": -maximum}, fr | {"rho": maximum})

        m = model_for("ElectrostaticVlasov", "es_vlasov_1x1v")
        zeros = dict.fromkeys(m.state, 0.0)
        left, right = vlasov_states(Fraction(1), Fraction.from_float(math.ulp(0.0)), Fraction(1))
        with self.assertRaisesRegex(OverflowError, "No finite binary64"):
            synthesize(m, "vx", left, right, zeros, zeros)


if __name__ == "__main__":
    unittest.main()
