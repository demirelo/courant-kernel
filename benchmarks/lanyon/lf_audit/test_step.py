"""Check the exact periodic reference, update gates and retained failure cases."""

from fractions import Fraction
import json
from types import SimpleNamespace
import unittest

from step import STEP_SCALE, audit, conservative_step


def make_pin(kind, axes, parameters, variant=None):
    repository = "BurgersEquation" if kind == "burgers" else "AdvectionDiffusion"
    return SimpleNamespace(model=SimpleNamespace(kind=kind, axes=tuple(axes),
                                                 parameters=tuple(parameters), state=("f",)),
                           axes=tuple(axes), source_sha256="f" * 64,
                           entry=SimpleNamespace(repository=repository, variant=variant or kind))


def component_backend(kind, axes, fault=None):
    """Supply test doubles for the signed fluctuation API using its wave formulas."""
    def invoke(axis, left, right, guarded=False):
        l, r = left["f"], right["f"]
        status = 0
        if kind == "burgers":
            speed = max(abs(l), abs(r))
            flux_l, flux_r = l*l/2, r*r/2
        else:
            velocity = left["a" if len(axes) == 1 else "a" + axis]
            speed = abs(velocity)
            flux_l, flux_r = velocity*l, velocity*r
        use_guard = guarded and speed == 0 and flux_l == flux_r and fault != "missing_guard"
        if use_guard:
            minus = plus = 0.0
        elif speed == 0:
            minus = plus = float("nan")
        else:
            jump = r - l
            flux_jump_scaled = (flux_r - flux_l) / speed
            minus = -speed * (jump - flux_jump_scaled) / 2
            plus = speed * (jump + flux_jump_scaled) / 2
        if fault == "swap":
            minus, plus = plus, minus
        if fault == "skip_wrap" and left[axis] > right[axis]:
            minus = plus = 0.0
        if fault == "invalid_wrap" and left[axis] > right[axis]:
            status = 1 | 4
        if fault == "rounding":
            status = 8
        return SimpleNamespace(status=status, minus={"f": minus}, plus={"f": plus}, guarded=use_guard,
                               speed1=-speed, speed2=speed, flux_left={"f": flux_l}, flux_right={"f": flux_r})

    return invoke


class PeriodicStepTests(unittest.TestCase):
    def test_hand_calculated_flux_difference(self):
        states = tuple(Fraction(i, 4) for i in (2, -1, 0, 3))
        fluxes, burgers = conservative_step("burgers", states, STEP_SCALE)
        self.assertEqual(fluxes, tuple(Fraction(i, 64) for i in (17, -1, -9, 19)))
        self.assertEqual(burgers, tuple(Fraction(i, 256) for i in (129, -55, 4, 178)))
        for speed, expected in ((Fraction(1, 2), (33, -13, -1, 45)),
                                (Fraction(-1, 2), (29, -15, 3, 47)),
                                (Fraction(0), (32, -16, 0, 48))):
            with self.subTest(speed=speed):
                actual = conservative_step("advection", states, STEP_SCALE, speed)[1]
                self.assertEqual(actual, tuple(Fraction(i, 64) for i in expected))
                self.assertEqual(sum(actual), sum(states))

    def test_preserve_burgers_zero_wrap_failure_and_guarded_result(self):
        pin = make_pin("burgers", "xy", ("nu",), "viscous_burgers_isotropic_2d_dg_p1")
        result = audit(pin, component_backend("burgers", "xy"))
        self.assertEqual(len(result), 8)
        for row in result:
            singular = row["case"] == "zero_wrap"
            raw = row["mode"] == "raw"
            self.assertEqual(row["status"], "fail_nonfinite" if singular and raw else "pass")
            self.assertEqual(row["guarded_face_indices"], [7] if singular and not raw else [])
            self.assertEqual(row["nonfinite_face_indices"], [7] if singular and raw else [])
            self.assertEqual(row["parameters"], {"nu": "1/4"})
            self.assertEqual(row["faces"][-1]["right"], 0)
            self.assertEqual(row["variant"], pin.entry.variant)
        json.dumps(result, allow_nan=False)

    def test_advection_axes_nonzero_sign_and_zero_speed(self):
        fields = ("ax", "ay", "az", "Dxx", "Dxy", "Dxz", "Dyx", "Dyy", "Dyz", "Dzx", "Dzy", "Dzz")
        pin = make_pin("advection", "xyz", fields)
        result = audit(pin, component_backend("advection", "xyz"))
        self.assertEqual(len(result), 18)
        speeds = {"x": Fraction(3, 4), "y": Fraction(5, 8), "z": Fraction(7, 8)}
        for row in result:
            speed = Fraction(row["normal_velocity"])
            self.assertEqual(abs(speed), 0 if row["case"] == "zero_speed" else speeds[row["axis"]])
            self.assertEqual(dict.fromkeys(("Dxx", "Dyy", "Dzz"), "1/4"),
                             {p: row["parameters"][p] for p in ("Dxx", "Dyy", "Dzz")})
            self.assertEqual(row["parameters"]["a" + row["axis"]], str(speed))
            raw = row["mode"] == "raw"
            singular = speed == 0
            self.assertEqual(row["status"], "fail_nonfinite" if singular and raw else "pass")
            self.assertEqual(row["guarded_face_indices"], list(range(8)) if singular and not raw else [])
            self.assertEqual(row["nonfinite_face_indices"], list(range(8)) if singular and raw else [])
        json.dumps(result, allow_nan=False)

    def test_mass_alone_cannot_detect_swapped_splits(self):
        rows = audit(make_pin("burgers", "x", ()), component_backend("burgers", "x", "swap"))
        row = [item for item in rows if item["case"] == "signed" and item["mode"] == "raw"][0]
        self.assertEqual(row["status"], "fail_mismatch")
        self.assertTrue(row["mass_gate"])
        self.assertFalse(row["field_gate"])

    def test_omitted_wrap_fails(self):
        rows = audit(make_pin("advection", "x", ("a",)), component_backend("advection", "x", "skip_wrap"))
        row = [item for item in rows if item["case"] == "positive_speed" and item["mode"] == "raw"][0]
        self.assertEqual(row["status"], "fail_mismatch")
        self.assertFalse(row["field_gate"])
        self.assertFalse(row["mass_gate"])

    def test_failed_predicates_exclude_face_without_imputing_values(self):
        rows = audit(make_pin("advection", "x", ("a",)), component_backend("advection", "x", "invalid_wrap"))
        row = rows[0]
        self.assertEqual(row["status"], "excluded_invalid_inputs")
        self.assertEqual(row["excluded_face_indices"], [7])
        self.assertEqual(row["faces"][-1]["invalid_predicates"], ["left_state", "parameters"])
        self.assertIsNone(row["actual_field"][0])
        self.assertIsNone(row["actual_field"][-1])
        self.assertIsNone(row["actual_mass_exact"])

    def test_adapter_error_is_not_a_predicate_exclusion(self):
        rows = audit(make_pin("advection", "x", ("a",)), component_backend("advection", "x", "rounding"))
        for row in rows:
            self.assertEqual(row["status"], "fail_adapter")
            self.assertEqual(row["excluded_face_indices"], [])
            self.assertEqual(row["adapter_error_face_indices"], list(range(8)))

    def test_guarded_mode_must_apply_the_guard(self):
        rows = audit(make_pin("burgers", "x", ()), component_backend("burgers", "x", "missing_guard"))
        self.assertEqual(rows[-1]["status"], "fail_nonfinite")
        self.assertFalse(rows[-1]["guard_gate"])


if __name__ == "__main__":
    unittest.main()
