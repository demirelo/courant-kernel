"""Check the search, counters, and exact agreement with the frozen oracle."""

from fractions import Fraction
import math
import struct
import unittest
from unittest.mock import patch

import fast
import synthesis as slow
from models import model_for, reference


def bits(result):
    arrays = (result.minus, result.plus, result.flux_left, result.flux_right)
    values = [result.speed1, result.speed2, *(data[name] for data in arrays for name in sorted(data))]
    return result.status, result.guarded, struct.pack(f">{len(values)}d", *values)


def flux(model, axis, q):
    values = reference(model, axis, q)
    return {name: float(values["flux_" + name]) for name in model.state}


def vlasov(*, charge=Fraction(1, 2), mass=Fraction(1), field=Fraction(1, 2)):
    m = model_for("ElectrostaticVlasov", "es_vlasov_1x1v")
    base = dict(x=Fraction(0), vx=Fraction(0), q=charge, m=mass, Ex=field)
    a = base | {"f": Fraction(1, 4)}
    b = base | {"vx": Fraction(1, 2), "f": Fraction(3, 4)}
    return m, "vx", a, b, flux(m, "vx", a), flux(m, "vx", b)


def mhd_case(field_y):
    m = model_for("IdealMHD", "ideal_mhd_1d")
    q = dict(x=Fraction(0), rho=Fraction(1), momx=Fraction(0), momy=Fraction(0), momz=Fraction(0),
             Bx=Fraction(1, 2), By=field_y, Bz=Fraction(0), energy=Fraction(1, 4), gas_gamma=Fraction(2))
    f = flux(m, "x", q)
    return m, "x", q, q, f, f


class FastSpeedTests(unittest.TestCase):
    def compare(self, problem, *, force=False):
        reference, ref_cert = slow.synthesize(*problem)
        result, certificate, stats = fast.synthesize(*problem, force=force)
        self.assertEqual(bits(result), bits(reference))
        self.assertEqual(certificate, ref_cert)
        self.assertIn(stats["steps"], range(5))
        return result, stats

    def test_exact_zero_and_subnormal_speeds(self):
        for acceleration, expected in ((Fraction(0), 0.0), (Fraction.from_float(math.ulp(0.0)), math.ulp(0.0))):
            with self.subTest(expected=expected):
                problem = vlasov(field=acceleration)
                result, stats = self.compare(problem)
                self.assertEqual(result.speed2, expected)
                self.assertFalse(stats["fallback"])
                self.assertEqual(stats["steps"], int(expected != 0))
                result, stats = self.compare(problem, force=True)
                self.assertTrue(stats["fallback"])
                self.assertEqual(stats["steps"], 4)

    def test_positive_and_negative_neighbor_refinement(self):
        problem = vlasov()
        nearest = 0.25
        for direction, count in ((0.0, 6), (math.inf, 8)):
            candidate = math.nextafter(math.nextafter(nearest, direction), direction)
            with self.subTest(candidate=candidate), patch.object(fast, "_proposal", return_value=candidate):
                result, stats = self.compare(problem)
                self.assertEqual(result.speed2, nearest)
                self.assertEqual(stats, {"fallback": False, "steps": 2, "predicates": count})

    def test_near_parallel_and_repeated_fast_root(self):
        q = Fraction(1, 2**500)
        result, stats = self.compare(mhd_case(q))
        self.assertEqual(result.speed2, math.nextafter(0.5, math.inf))
        self.assertFalse(stats["fallback"])
        result, stats = self.compare(mhd_case(Fraction(0)))
        self.assertEqual(result.speed2, 0.5)
        self.assertFalse(stats["fallback"])

    def test_reject_slow_branch_proposal(self):
        m, axis, q, _, _, _ = mhd_case(Fraction(0))
        q = q | {"Bx": Fraction(3), "energy": Fraction(13, 2)}
        f = flux(m, axis, q)
        with patch.object(fast, "_proposal", return_value=1.0):
            result, stats = self.compare((m, axis, q, q, f, f))
        self.assertEqual(result.speed2, 3.0)
        self.assertEqual(stats["steps"], 4)
        self.assertTrue(stats["fallback"])

    def test_pressure_cancellation_requires_fallback(self):
        m = model_for("CompressibleEuler", "compressible_euler_2d")
        q = dict(x=Fraction(0), y=Fraction(0), rho=Fraction(1), momx=Fraction(0), momy=Fraction(2**27 + 1),
                 energy=Fraction(2**53 + 2**27 + 2), gas_gamma=Fraction(3, 2))
        f = flux(m, "x", q)
        result, stats = self.compare((m, "x", q, q, f, f))
        self.assertGreater(result.speed2, 1.0)
        self.assertLess(result.speed2, 1.1)
        self.assertTrue(stats["fallback"])
        self.assertEqual(stats["steps"], 4)

    def test_approximation_overflow_does_not_reject_valid_speed(self):
        problem = vlasov(charge=Fraction(2**600), field=Fraction(2**600), mass=Fraction(2**900))
        result, stats = self.compare(problem)
        self.assertEqual(result.speed2, float(2**300))
        self.assertEqual(stats, {"fallback": True, "steps": 0, "predicates": fast.oracle_predicates(result.speed2)})

    def test_invalid_input_and_overflow_errors_match(self):
        model, axis, left, right, fl, fr = vlasov()
        extreme = float.fromhex("0x1.fffffffffffffp+1023")
        for problem, exception in (
            ((model, axis, left | {"f": Fraction(-1)}, right, fl, fr), ValueError),
            ((model, axis, left | {"f": Fraction(1, 3)}, right, fl, fr), ValueError),
            ((model, axis, left, right, fl | {"f": math.nan}, fr), ValueError),
            ((model, axis, left, right, fl | {"f": -extreme}, fr | {"f": extreme}), OverflowError),
        ):
            with self.assertRaises(exception) as expected:
                slow.synthesize(*problem)
            with self.assertRaises(exception) as observed:
                fast.synthesize(*problem)
            self.assertEqual(str(observed.exception), str(expected.exception))
        tiny = Fraction.from_float(math.ulp(0.0))
        # Zero distribution keeps physical flux representable at both endpoints.
        both = left | {"f": Fraction(0), "Ex": Fraction(1), "m": tiny}
        zero = dict.fromkeys(model.state, 0.0)
        for candidate in (slow.synthesize, fast.synthesize):
            with self.assertRaisesRegex(OverflowError, "No finite binary64"):
                candidate(model, axis, both, both, zero, zero)

    def test_predicate_counts_against_independent_instrumentation(self):
        original = slow._endpoint_bound
        calls = 0

        def tracked(*args):
            predicate = original(*args)

            def call(candidate):
                nonlocal calls
                calls += 1
                return predicate(candidate)

            return call

        problems = (vlasov(), vlasov(field=Fraction(0)), mhd_case(Fraction(0)))
        with patch.object(slow, "_endpoint_bound", new=tracked):
            for problem in problems:
                calls = 0
                result, _ = slow.synthesize(*problem)
                self.assertEqual(fast.oracle_predicates(result.speed2), calls)
                for force in (False, True):
                    calls = 0
                    _, _, stats = fast.synthesize(*problem, force=force)
                    self.assertEqual(stats["predicates"], calls)
                    self.assertEqual(stats["fallback"], force)


if __name__ == "__main__":
    unittest.main()
