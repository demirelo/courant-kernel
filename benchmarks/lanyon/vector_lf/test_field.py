"""Verify independent Vlasov and Maxwell expectations without calling any pin."""

from decimal import Decimal
from fractions import Fraction as Q
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "flux_audit"))

import field
from models import GEOMETRY, model_for, reference


def model_cases():
    for spatial, velocity in ((1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)):
        yield model_for("ElectrostaticVlasov", f"es_vlasov_{spatial}x{velocity}v")
    for repository, prefix in (("MaxwellEquations", ""), ("GeneralRelativisticMaxwell", "gr_")):
        for n in (1, 2, 3):
            for family in ("maxwell", "hyperbolic_maxwell"):
                yield model_for(repository, f"{prefix}{family}_{n}d")


class FieldFixtures(unittest.TestCase):
    def test_every_direction_has_distinct_exact_pairs_and_lines(self):
        counts = {"vlasov": 0, "flat": 0, "gr": 0}
        for model in model_cases():
            counts[model.kind if model.kind == "vlasov" else "gr" if model.relativistic else "flat"] += len(model.axes)
            for axis in model.axes:
                with self.subTest(model=model.prefix, axis=axis):
                    probes = field.pairs(model, axis)
                    self.assertEqual(len(probes), 40)
                    self.assertEqual(probes, field.pairs(model, axis))
                    n_zero = 0
                    for left, right in probes.values():
                        field.validate(model, axis, left, right)
                        self.assertTrue(all(Q(float(value)) == value for q in (left, right) for value in q.values()))
                        a, b = (field.speed(model, axis, q) for q in (left, right))
                        self.assertEqual(a, b)
                        n_zero += a == 0
                        if a == 0:
                            self.assertTrue(all(v == 0 for q in (left, right) for v in reference(model, axis, q).values()))
                    self.assertEqual(n_zero, 3 if model.kind == "vlasov" else 0)
                    for line in field.lines(model, axis).values():
                        self.assertEqual(len(line), 8)
                        self.assertEqual([q[axis] for q in line], [Q(i) + Q(1, 2) for i in range(8)])
                        self.assertGreater(len({tuple(q[k] for k in model.state) for q in line}), 1)
                        for a, b in zip(line, line[1:] + line[:1], strict=True):
                            field.validate(model, axis, a, b)
                            self.assertLessEqual(field.speed(model, axis, a) / 64, Decimal("0.25"))
        self.assertEqual(counts, {"vlasov": 24, "flat": 12, "gr": 12})

    def test_vlasov_separate_degeneracies_prescribed_electric_field(self):
        model = model_for("ElectrostaticVlasov", "es_vlasov_3x3v")
        for normal in ("z", "vz"):
            left, right = field.pairs(model, normal)["zero_speed_unequal"]
            self.assertNotEqual(left["f"], right["f"])
            self.assertTrue(all(left[name] == right[name] for name in model.state if name != "f"))
            if normal == "z":
                self.assertEqual(left["vz"], 0)
                self.assertNotEqual(left["Ez"], 0)
            else:
                self.assertEqual(left["Ez"], 0)
                self.assertNotEqual(left["vz"], 0)
            self.assertEqual(field.speed(model, normal, left), 0)
        a, b = field.pairs(model, "vy")["negative_speed"]
        self.assertNotEqual(a["vy"], b["vy"])
        self.assertEqual(field.speed(model, "vy", a), Decimal("0.875"))
        flux = reference(model, "vy", b)
        self.assertEqual(flux["flux_f"], -b["f"] * Q(7, 8))

    def test_validation_rejects_unphysical_or_mismatched_data(self):
        vlasov = model_for("ElectrostaticVlasov", "es_vlasov_1x1v")
        a, b = field.pairs(vlasov, "x")["positive_speed"]
        for key, value in (("m", Q(0)), ("f", Q(-1)), ("f", Q(1, 3)), ("f", float("inf")),
                           ("Ex", -a["Ex"]), ("vx", -a["vx"])):
            with self.subTest(field=key, value=value), self.assertRaises(ValueError):
                field.validate(vlasov, "x", {**a, key: value}, b)
        gr = model_for("GeneralRelativisticMaxwell", "gr_hyperbolic_maxwell_3d")
        a, b = field.pairs(gr, "x")["longitudinal"]
        for key, value in (("alpha", Q(0)), ("beta_x", Q(1, 4)), ("beta_y", Q(1, 16)),
                           ("c", Q(0)), ("chi", Q(3, 2)), ("gamma", Q(-1, 2))):
            with self.subTest(field=key), self.assertRaises(ValueError):
                field.validate(gr, "x", {**a, key: value}, {**b, key: value})
        with self.assertRaisesRegex(ValueError, "normal coordinate"):
            field.validate(gr, "x", a, {**b, "alpha": Q(1, 2)})


class ExactSpectrum(unittest.TestCase):
    def test_flat_and_gr_longitudinal_eigenvectors(self):
        for repo, variant, eigenvalue, pinned in (
            ("MaxwellEquations", "hyperbolic_maxwell_3d", Q(3), Q(2)),
            ("GeneralRelativisticMaxwell", "gr_hyperbolic_maxwell_3d", Q(1, 2), Q(1, 4)),
        ):
            model = model_for(repo, variant)
            for axis in model.axes:
                for magnetic in (False, True):
                    with self.subTest(repo=repo, axis=axis, magnetic=magnetic):
                        witness = field.longitudinal_witness(model, axis, magnetic)
                        self.assertEqual(witness["eigenvalue"], eigenvalue)
                        self.assertEqual(witness["local_radius"], eigenvalue)
                        self.assertEqual(witness["predicted_published_magnitude"], pinned)
                        self.assertTrue(any(witness["eigenvector"]))
                        for row, vector_entry in zip(witness["matrix"], witness["eigenvector"], strict=True):
                            self.assertEqual(sum(a*b for a, b in zip(row, witness["eigenvector"], strict=True)),
                                             eigenvalue * vector_entry)
                        value = Q(0)
                        for coefficient in witness["characteristic_polynomial"]:
                            value = value * eigenvalue + coefficient
                        self.assertEqual(value, 0)

    def test_gr_matrix_includes_shift_and_zero_geometry_flux(self):
        model = model_for("GeneralRelativisticMaxwell", "gr_maxwell_3d")
        q, _ = field.pairs(model, "y")["all_fields_asymmetric"]
        self.assertEqual(q["alpha"], Q(5, 4))
        self.assertEqual(q["beta_y"], Q(1, 8))
        self.assertEqual(field.speed(model, "y", q), Q(11, 8))
        flux = reference(model, "y", q)
        self.assertEqual([flux["flux_" + key] for key in GEOMETRY], [0] * 4)

    def test_characteristic_check_rejects_wrong_flux_matrix(self):
        model = model_for("MaxwellEquations", "maxwell_1d")
        q, _ = field.pairs(model, "x")["equal_rest"]

        def changed(model, axis, inputs):
            result = reference(model, axis, inputs)
            result["flux_Ey"] += inputs["Ey"]
            return result

        field._matrix_spectrum.cache_clear()
        try:
            with patch.object(field, "reference", changed), self.assertRaisesRegex(ValueError, "characteristic polynomial"):
                field.speed(model, "x", q)
        finally:
            field._matrix_spectrum.cache_clear()

    def test_nonperfect_gr_cleaning_sqrt_uses_high_precision(self):
        model = model_for("GeneralRelativisticMaxwell", "gr_hyperbolic_maxwell_1d")
        q, _ = field.pairs(model, "x")["longitudinal"]
        q["alpha"] = Q(1, 2)
        observed = field.speed(model, "x", q)
        self.assertGreaterEqual(len(observed.as_tuple().digits), 60)
        self.assertTrue(str(observed).startswith("0.7071067811865475244008443621048490392848359376884740365883398"))


if __name__ == "__main__":
    unittest.main()
