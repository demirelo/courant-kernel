"""Exercise the vector step gates with synthetic face outputs."""
from dataclasses import replace
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
import math
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lf_audit"))
from native_lf import Result
from models import model_for, pressure
from vector_step import CELLS, DT, TOLERANCE, step, step_controls


def faces_for(points, physical, speed):
    flux = [physical(point) for point in points]
    speed = Fraction(speed)
    faces = []
    for i, left in enumerate(flux):
        j = (i + 1) % len(points)
        right = flux[j]
        fhat = {key: (left[key] + right[key] - speed * (points[j][key] - points[i][key])) / 2 for key in left}
        minus = {key: float(fhat[key] - left[key]) for key in left}
        plus = {key: float(right[key] - fhat[key]) for key in left}
        faces.append(Result(0, -float(speed), float(speed), minus, plus,
                            {key: float(x) for key, x in left.items()}, {key: float(x) for key, x in right.items()}, False))
    return faces


def gas_case(speed=2):
    model = model_for("CompressibleEuler", "isothermal_euler_1d")
    points = [{"x": Fraction(i), "vt": Fraction(1), "rho": Fraction(16 + i, 8),
               "mom": Fraction(16 + i, 32)} for i in range(CELLS)]
    # The density is nonuniform, the velocity is 1/4, and the sound speed is 1.
    results = faces_for(points, lambda p: {"rho": p["mom"], "mom": Fraction(17, 16) * p["rho"]}, speed)
    bounds = [Decimal("1.25")] * CELLS
    return model, "x", points, results, bounds


def rest_case(variant):
    model = model_for("CompressibleEuler", variant)
    isothermal = model.kind == "isothermal"
    state = {"rho": Fraction(1), "mom": Fraction(0)}
    flux = {"rho": Fraction(0), "mom": Fraction(1)}
    if isothermal:
        state["vt"] = Fraction(1)
    else:
        state.update(gas_gamma=Fraction(3, 2), energy=Fraction(2))
        flux["energy"] = Fraction(0)
    points = [{"x": Fraction(i), **state} for i in range(CELLS)]
    return model, "x", points, faces_for(points, lambda _: flux, 2), [Decimal(2)] * CELLS


def perturb_first_cell(faces, name, change):
    """Give the adjacent cells opposite changes through their shared face."""
    face = faces[0]
    shift = float(Fraction(change) / DT)
    faces[0] = replace(face, minus=face.minus | {name: face.minus[name] - shift},
                       plus=face.plus | {name: face.plus[name] + shift})


def zero_case():
    model = model_for("MaxwellEquations", "maxwell_1d")
    points = [{"x": Fraction(i), "c": Fraction(1)} | dict.fromkeys(model.state, Fraction()) for i in range(CELLS)]
    faces = faces_for(points, lambda _: dict.fromkeys(model.state, Fraction()), 1)
    return model, "x", points, faces, [Decimal(1)] * CELLS


class VectorStepTest(unittest.TestCase):
    def test_isothermal_periodic_reference_and_positivity(self):
        model, axis, points, faces, bounds = gas_case()
        row = step(model, axis, points, faces, bounds)
        self.assertTrue(row["step"])
        self.assertTrue(row["conservation"])
        self.assertTrue(row["cfl"])
        self.assertTrue(row["signed_speeds"])
        self.assertTrue(row["positivity"])
        self.assertFalse(row["undefined_pressure_cells"])
        self.assertEqual(row["min_density"], min(Fraction(cell["actual"]["rho"]) for cell in row["cells"]))
        self.assertEqual(row["min_pressure"], row["min_density"])
        self.assertEqual(row["returned_cfl"], Fraction(1, 32))
        self.assertEqual(row["independent_cfl"], Fraction(5, 256))
        self.assertEqual(row["faces"][-1]["right"], 0)
        self.assertEqual(row["cells"][0]["scale"]["rho"], abs(points[0]["rho"]) + DT *
                         (row["faces"][-1]["flux_scale"]["rho"] + row["faces"][0]["flux_scale"]["rho"]))
        self.assertEqual(row["line_totals"]["rho"]["scale"], sum(cell["scale"]["rho"] for cell in row["cells"]))

    def test_rounded_initial_does_not_define_the_scale(self):
        model, axis, points, faces, bounds = zero_case()
        for point in points:
            point["Ex"] = Fraction(1, 3)
        row = step(model, axis, points, faces, bounds)
        self.assertTrue(row["step"])
        self.assertTrue(row["conservation"])
        self.assertEqual(row["cells"][0]["scale"]["Ex"], Fraction(1, 3) * (1 + 2 * DT))
        self.assertNotEqual(Fraction(row["cells"][0]["actual"]["Ex"]), points[0]["Ex"])

    def test_speed_underestimate_with_a_conservative_step(self):
        args = gas_case(speed=1)
        row = step(*args)
        self.assertTrue(row["step"])
        self.assertTrue(row["conservation"])
        self.assertTrue(row["cfl"])
        self.assertFalse(row["positivity"])
        self.assertGreater(row["min_density"], 0)
        self.assertGreater(row["min_pressure"], 0)
        self.assertEqual(row["underestimated_faces"], list(range(CELLS)))
        model, axis, points, faces, bounds = gas_case()
        faces[0] = replace(faces[0], speed1=-0.5)
        row = step(model, axis, points, faces, bounds)
        self.assertEqual(row["underestimated_faces"], [0])
        self.assertFalse(row["positivity"])

    def test_asymmetric_speed_pair_fails_speed_and_positivity_without_failing_step(self):
        model, axis, points, faces, bounds = gas_case()
        faces[0] = replace(faces[0], speed1=-1.5)
        row = step(model, axis, points, faces, bounds)
        self.assertTrue(row["step"])
        self.assertTrue(row["conservation"])
        self.assertTrue(row["cfl"])
        self.assertFalse(row["signed_speeds"])
        self.assertTrue(row["faces"][0]["correct_signs"])
        self.assertFalse(row["faces"][0]["symmetric_speeds"])
        self.assertEqual(row["faces"][0]["speed_relation"], "invalid")
        self.assertEqual(row["underestimated_faces"], [])
        self.assertGreater(row["min_density"], 0)
        self.assertGreater(row["min_pressure"], 0)
        self.assertFalse(row["positivity"])

    def test_nonpositive_density_never_reaches_pressure_model(self):
        def checked_pressure(model, point):
            self.assertGreater(point["rho"], 0)
            return pressure(model, point)

        variants = ("isothermal_euler_1d", "compressible_euler_1d")
        for variant in variants:
            for target in (-1, 0):
                with self.subTest(variant=variant, target=target):
                    model, axis, points, faces, bounds = rest_case(variant)
                    perturb_first_cell(faces, "rho", target - 1)
                    with patch("vector_step.pressure", side_effect=checked_pressure) as evaluator:
                        row = step(model, axis, points, faces, bounds)
                    self.assertEqual(evaluator.call_count, CELLS - 1)
                    self.assertEqual(row["min_density"], target)
                    self.assertEqual(row["min_pressure"], 1)
                    self.assertEqual(row["undefined_pressure_cells"], [0])
                    self.assertEqual(row["cells"][0]["actual_density"], target)
                    self.assertIsNone(row["cells"][0]["actual_pressure"])
                    self.assertEqual(row["cells"][0]["pressure_status"], "nonpositive_density")
                    self.assertTrue(row["conservation"])
                    self.assertTrue(row["signed_speeds"])
                    self.assertFalse(row["positivity"])

    def test_nonpositive_pressure_is_evaluated_and_fails_positivity(self):
        for target_energy in (-2, 0):
            with self.subTest(target_energy=target_energy):
                model, axis, points, faces, bounds = rest_case("compressible_euler_1d")
                perturb_first_cell(faces, "energy", target_energy - 2)
                row = step(model, axis, points, faces, bounds)
                expected_pressure = Fraction(target_energy, 2)
                self.assertEqual(row["min_density"], 1)
                self.assertEqual(row["min_pressure"], expected_pressure)
                self.assertEqual(row["undefined_pressure_cells"], [])
                self.assertEqual(row["cells"][0]["actual_pressure"], expected_pressure)
                self.assertEqual(row["cells"][0]["pressure_status"], "evaluated")
                self.assertTrue(row["conservation"])
                self.assertTrue(row["signed_speeds"])
                self.assertFalse(row["positivity"])

    def test_cfl_checks_both_estimates_including_endpoint(self):
        args = gas_case(speed=16)
        self.assertTrue(step(*args)["cfl"])
        args = gas_case(speed=17)
        self.assertFalse(step(*args)["cfl"])
        model, axis, points, faces, bounds = gas_case()
        bounds[3] = Decimal("16.00000000000000000000000000000000000000000000000000001")
        row = step(model, axis, points, faces, bounds)
        self.assertFalse(row["cfl"])
        self.assertTrue(row["step"])
        self.assertTrue(row["conservation"])

    def test_negative_controls(self):
        control = step_controls(*gas_case())
        self.assertTrue(all(case["detected"] for case in control.values()))
        self.assertTrue(control["step"]["conservation"])
        self.assertFalse(control["omitted_wraparound"]["conservation"])
        conservation = control["conservation"]
        self.assertGreater(abs(conservation["residual"]), TOLERANCE * conservation["comparison_scale"])

    def test_nonfinite_raw_status_is_preserved(self):
        model, axis, points, faces, bounds = gas_case()
        face = faces[7]
        faces[7] = replace(face, plus=face.plus | {"rho": math.nan})
        row = step(model, axis, points, faces, bounds)
        self.assertFalse(row["step"])
        self.assertFalse(row["conservation"])
        self.assertTrue(row["cfl"])
        self.assertFalse(row["positivity"])
        self.assertEqual(row["nonfinite_faces"], [7])
        self.assertEqual(row["undefined_pressure_cells"], [0])
        self.assertIsNone(row["cells"][0]["actual_pressure"])
        self.assertEqual(row["cells"][0]["pressure_status"], "nonfinite_or_missing_state")
        self.assertTrue(math.isnan(row["faces"][7]["plus"]["rho"]))
        self.assertTrue(math.isnan(row["cells"][0]["actual"]["rho"]))
        faces[7] = replace(face, speed1=-math.inf)
        row = step(model, axis, points, faces, bounds)
        self.assertEqual(row["nonfinite_faces"], [7])
        self.assertFalse(row["cfl"])
        self.assertIsNone(row["cells"][0]["reference"]["rho"])
        faces[7] = replace(face, status=1)
        row = step(model, axis, points, faces, bounds)
        self.assertEqual(row["invalid_faces"], [7])
        self.assertIsNone(row["cells"][0]["actual"]["rho"])

    def test_zero_scale_requires_exact_zero_and_signed_speed_is_separate(self):
        model, axis, points, faces, bounds = zero_case()
        row = step(model, axis, points, faces, bounds)
        self.assertTrue(row["step"])
        self.assertEqual(row["cells"][0]["scale"]["Ex"], 0)
        self.assertIsNone(row["positivity"])
        faces[0] = replace(faces[0], speed1=1.0, speed2=-1.0)
        row = step(model, axis, points, faces, bounds)
        self.assertTrue(row["step"])
        self.assertFalse(row["signed_speeds"])
        faces[0] = replace(faces[0], minus=faces[0].minus | {"Ex": 1e-300})
        row = step(model, axis, points, faces, bounds)
        self.assertFalse(row["step"])
        self.assertFalse(row["conservation"])

    def test_reject_incomplete_periodic_faces(self):
        model, axis, points, faces, bounds = gas_case()
        with self.assertRaisesRegex(ValueError, "8 states, faces and bounds"):
            step(model, axis, points, faces[:-1], bounds)


if __name__ == "__main__":
    unittest.main()
