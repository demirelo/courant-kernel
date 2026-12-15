"""Independent gates and stationary inputs."""
from dataclasses import replace
from decimal import Decimal
from fractions import Fraction as Q
import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "lf_audit"))
import native_lf
import models
import faces
import controls


class FaceChecks(unittest.TestCase):
    def setUp(self):
        self.model = models.model_for("ElectrostaticVlasov", "es_vlasov_1x1v")
        self.q = dict(x=Q(0), vx=Q(0), f=Q(1), Ex=Q(-1), q=Q(1), m=Q(1))
        zeros = dict(f=0., Ex=0.)
        nan = dict.fromkeys(zeros, math.nan)
        self.raw = native_lf.Result(0, -0., 0., nan, nan, zeros, zeros, False)

    def test_controls(self):
        result = controls.face_controls()
        self.assertEqual(result["baseline"], [])
        self.assertEqual(result["speed"], ["speed"])
        self.assertEqual(result["split"], ["split"])

    def test_guard(self):
        args = self.model, "x", self.q, dict(self.q, f=Q(2))
        out = faces.guard(*args, self.raw, Decimal(0))
        self.assertTrue(out.guarded)
        self.assertTrue(math.isnan(self.raw.minus["f"]))
        self.assertEqual(faces.check(*args, out, Decimal(0))["split"], [])
        for result in (out, replace(self.raw, speed1=-1.), replace(self.raw, status=1),
                       replace(self.raw, flux_left={"f": math.ulp(0.), "Ex": 0.})):
            with self.assertRaises(ValueError):
                faces.guard(*args, result, Decimal(0))
        with self.assertRaises(ValueError):
            faces.guard(*args, self.raw, Decimal("1e-100"))

    def test_equal_split_must_vanish(self):
        q = dict(self.q, vx=Q(1))
        flux = dict(f=1., Ex=0.)
        result = replace(self.raw, speed1=-1., speed2=1., flux_left=flux, flux_right=flux,
                         minus=dict(f=1e-30, Ex=0.), plus=dict(f=-1e-30, Ex=0.))
        report = faces.check(self.model, "x", q, q, result, Decimal(1))
        self.assertEqual(report["split"], ["f"])
        self.assertFalse(report["sum"])

    def test_reject_nonfinite(self):
        self.assertFalse(faces.close(math.inf, Q(1), Q(1)))
        self.assertEqual(faces.relation(replace(self.raw, speed2=math.nan), Decimal(0)), "invalid")
        self.assertFalse(faces.close(math.ulp(0.), Q(0), Q(0)))
        with self.assertRaises(ValueError):
            faces.check(self.model, "x", self.q, self.q, replace(self.raw, status=1), Decimal(0))

    def test_nonfinite_field_evidence_and_overestimate(self):
        finite = faces.guard(self.model, "x", self.q, self.q, self.raw, Decimal(0))
        for name in ("speed1", "speed2"):
            result = replace(finite, **{name: math.inf})
            audit = faces.check(self.model, "x", self.q, self.q, result, Decimal(0))
            self.assertEqual(audit["speed"], "invalid")
            self.assertEqual(audit["nonfinite"], ["f", "Ex"])
        for side in ("flux_left", "flux_right"):
            result = replace(finite, **{side: dict(f=0., Ex=math.inf)})
            audit = faces.check(self.model, "x", self.q, self.q, result, Decimal(0))
            self.assertEqual(audit["nonfinite"], ["Ex"])
            self.assertEqual(audit["flux"], ["Ex"])
            self.assertEqual(audit["sum"], [])
        large = replace(finite, speed1=-1., speed2=1.)
        self.assertEqual(faces.relation(large, Decimal("0.99")), "over")
        audit = faces.check(self.model, "x", self.q, self.q, large, Decimal(0))
        self.assertEqual(audit["speed"], "over")
        self.assertFalse(audit["split"])
