"""Independent tests of the exact scalar LF oracle and report gates."""

from dataclasses import replace
from fractions import Fraction
import json
import math
from types import SimpleNamespace
import unittest

import scalar


def pin(kind, variant, axes, parameters=()):
    repository = {"burgers": "BurgersEquation", "advection": "AdvectionDiffusion"}[kind]
    entry = SimpleNamespace(repository=repository, revision="test", variant=variant, expected_blob="test")
    model = SimpleNamespace(kind=kind, axes=axes, parameters=parameters)
    return SimpleNamespace(entry=entry, model=model, axes=axes, classification="standard_lf", source_sha256="test")


def synthetic_adapter(pinned, *, finite_raw_zero=False, ignore_guard=False):
    """Represent only the output protocol; actual pin failures require the native replay."""
    def call(axis, left, right, guarded=False):
        velocity_key = "a" if len(pinned.axes) == 1 else "a" + axis
        velocity = left[velocity_key] if pinned.model.kind == "advection" else None
        f, g = left["f"], right["f"]
        alpha = max(abs(f), abs(g)) if velocity is None else abs(velocity)
        ff, fg = (f * f / 2, g * g / 2) if velocity is None else (velocity * f, velocity * g)
        applied = guarded and alpha == 0 and not ignore_guard
        if alpha == 0 and not (applied or finite_raw_zero):
            minus = plus = math.nan
        else:
            minus = (fg - ff - alpha * (g - f)) / 2
            plus = (fg - ff + alpha * (g - f)) / 2
        invalid = any(k in left and left[k] <= 0 for k in ("D", "Dxx", "Dyy", "Dzz", "nu"))
        return SimpleNamespace(status=4 if invalid else 0, speed1=-alpha, speed2=alpha,
                               minus={"f": minus}, plus={"f": plus}, flux_left={"f": ff}, flux_right={"f": fg},
                               guarded=applied)
    return call


class ExactOracleTests(unittest.TestCase):
    def test_asymmetric_burgers_splits_and_reverse(self):
        forward = scalar.exact("burgers", -0.25, 0.875)
        reverse = scalar.exact("burgers", 0.875, -0.25)
        self.assertEqual(forward.alpha, Fraction(7, 8))
        self.assertEqual(forward.flux_jump, Fraction(45, 128))
        self.assertEqual(forward.symmetric_split(), (Fraction(-81, 256), Fraction(171, 256)))
        self.assertEqual(reverse.symmetric_split(), tuple(-x for x in forward.symmetric_split()))
        self.assertEqual(forward.conditional_split(-0.875, 0.875), forward.symmetric_split())

    def test_advection_upwind_and_unequal_zero_speed(self):
        for speed in (Fraction(5, 16), Fraction(-7, 16), Fraction(0)):
            oracle = scalar.exact("advection", -0.25, 0.875, speed)
            with self.subTest(speed=speed):
                expected = (min(speed, 0) * Fraction(9, 8), max(speed, 0) * Fraction(9, 8))
                self.assertEqual(oracle.symmetric_split(), expected)
                self.assertEqual(oracle.conditional_split(-abs(speed), abs(speed)), expected)

    def test_independent_negative_checks(self):
        controls = {row["name"]: row["observed"]["checks"] for row in scalar.negative_controls()}
        self.assertEqual(len(controls), 5)
        wrong = controls["consistent_wrong_magnitude_min_instead_of_max"]
        self.assertTrue(wrong["fluctuation_sum"] and wrong["conditional_split"])
        self.assertFalse(wrong["speed_magnitude"] or wrong["reference_split"] or wrong["passed"])
        self.assertFalse(controls["changed_flux_term"]["pin_flux_right"])
        self.assertFalse(controls["small_nonzero_equal_state"]["exact_zero"])

    def test_nonfinite_fluctuations_do_not_fail_valid_speed_checks(self):
        oracle = scalar.exact("advection", -0.25, 0.875, 0)
        valid = scalar.Observation(0, -0.0, 0.0, 0.0, 0.0, -0.0, 0.0, True)
        self.assertTrue(scalar.score(valid, oracle)["passed"])
        raw = replace(valid, minus=math.nan, plus=math.nan, guarded=False)
        checks = scalar.score(raw, oracle)
        self.assertTrue(checks["speed_magnitude"] and checks["speed_signs"] and checks["pin_flux_left"])
        self.assertFalse(checks["fluctuation_sum"] or checks["conditional_split"] or checks["passed"])

    def test_small_nonzero_component_tolerance_boundary(self):
        oracle = scalar.exact("advection", 0.0, 1.0, 0.25)
        plus_tolerance = float(scalar.TOLERANCE * (1 + Fraction(1, 4)))
        obs = scalar.Observation(0, -0.25, 0.25, 0.0, 0.25 + plus_tolerance * 0.9, 0.0, 0.25, False)
        self.assertTrue(scalar.score(obs, oracle)["reference_split"])
        self.assertFalse(scalar.score(replace(obs, plus=0.25 + plus_tolerance * 1.1), oracle)["reference_split"])


class ReportTests(unittest.TestCase):
    def test_uncaught_raw_zero_fails_harness(self):
        p = pin("burgers", "inviscid_burgers_1d", ("x",))
        with self.assertRaisesRegex(ValueError, "Cannot reproduce raw"):
            scalar.run_pin(p, synthetic_adapter(p, finite_raw_zero=True))
        with self.assertRaisesRegex(ValueError, "Cannot reproduce raw"):
            scalar.run_pin(p, synthetic_adapter(p, ignore_guard=True))

    def test_required_witnesses_fail_closed(self):
        p1 = pin("burgers", "inviscid_burgers_1d", ("x",))
        p2 = pin("burgers", "inviscid_burgers_2d", ("x", "y"))
        report1 = scalar.run_pin(p1, synthetic_adapter(p1))
        report2 = scalar.run_pin(p2, synthetic_adapter(p2))
        with self.assertRaisesRegex(ValueError, "Missing raw zero failure"):
            scalar.verify_required_zero_witnesses([report1])
        self.assertEqual(len(scalar.verify_required_zero_witnesses([report1, report2])), 3)
        with self.assertRaisesRegex(ValueError, "duplicate zero witness"):
            scalar.verify_required_zero_witnesses([report1, report2, report1])

    def test_y_normal_zero_unequal_advection_and_parameter_predicates(self):
        p = pin("advection", "advection_diffusion_full_2d", ("x", "y"), ("ax", "ay", "Dxx", "Dxy", "Dyx", "Dyy"))
        report = scalar.run_pin(p, synthetic_adapter(p))
        y = report["axes"]["y"]
        self.assertEqual(y["normal_velocity_parameter"], "ay")
        self.assertEqual(y["guard_invariant_violations"], 0)
        self.assertEqual(y["guard_application_violations"], 0)
        ql, qr = scalar.inputs(p.model, "y", -0.25, 0.875, 0.0)
        self.assertEqual(ql["ay"], 0.0)
        self.assertNotEqual(ql["ax"], 0.0)
        self.assertEqual(ql["Dxx"], qr["Dxx"])
        self.assertEqual([r["parameter"] for r in report["parameter_controls"]], ["Dxx", "Dyy"])
        self.assertTrue(all(r["parameter_predicate_rejected"] for r in report["parameter_controls"]))
        equal = [row for row in y["rows"] if row["normal_velocity"] == 0.0 and row["f_left"] != row["f_right"]]
        self.assertTrue(equal)
        for row in equal:
            self.assertEqual(row["raw"]["minus"], "NaN")
            self.assertEqual(row["raw"]["plus"], "NaN")
            self.assertTrue(row["guarded"]["guard_applied"])
            self.assertTrue(row["guarded"]["checks"]["exact_zero"])
        json.dumps(report, allow_nan=False)

    def test_seed_and_reversals_are_reproducible(self):
        pairs = dict((name, (a, b)) for name, a, b in scalar.state_pairs())
        self.assertEqual(len([key for key in pairs if key.startswith("seeded") and not key.endswith("reversed")]),
                         scalar.RANDOM_PAIRS)
        self.assertEqual(pairs, dict((name, (a, b)) for name, a, b in scalar.state_pairs()))
        self.assertEqual(pairs["mixed_sign_reversed"], tuple(reversed(pairs["mixed_sign"])))


if __name__ == "__main__":
    unittest.main()
