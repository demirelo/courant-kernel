"""Hand-worked reference cases and deterministic archive controls."""
from copy import deepcopy
from dataclasses import replace
from fractions import Fraction as Q
import hashlib
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from model import geometry, gradient, model_for, flux, symmetric_positive, tensor
from run import Evidence, coverage_issues, pin_report, selected_pins

HERE = Path(__file__).resolve().parent
MODEL = model_for("AdvectionDiffusion", "advection_diffusion_full_2d")


class FormulaTest(unittest.TestCase):
    def test_unequal_spacing_and_tensor_rows(self):
        geo = geometry(2, 0, False)
        g = gradient(geo, (1, 2, 1, 4, 1, 7))
        self.assertEqual(g, ((Q(2), Q(2)), (Q(3), Q(3))))
        matrix = tensor(MODEL, (1.5, 0.625, -0.25, 2.75))
        self.assertEqual(flux(matrix, 0, (2, 3)), (Q(39, 8), Q(39, 8)))
        self.assertEqual(flux(matrix, 1, (2, 3)), (Q(31, 4), Q(35, 4)))

    def test_exact_cancellation_keeps_transverse_scale(self):
        geo = geometry(2, 0, False, stretched=True)
        g = gradient(geo, (0.0, 0.0, 0.0, 1.5, 0.0, -2.25))
        self.assertEqual(g, ((Q(), Q()), (Q(), Q(1))))
        matrix = tensor(MODEL, (1.5, 0.625, -0.25, 2.75))
        self.assertEqual(sum(abs(m) * pair[1] for m, pair in zip(matrix[0], g, strict=True)), Q(5, 8))

    def test_guarded_domain(self):
        self.assertTrue(symmetric_positive(MODEL, (1.5, 0.625, -0.25, 2.75)))
        self.assertFalse(symmetric_positive(MODEL, (1.5, 4.0, 4.0, 2.75)))
        self.assertFalse(symmetric_positive(MODEL, (1.5, math.inf, 0.0, 2.75)))
        geo = geometry(1, 0, True)
        with self.assertRaisesRegex(ValueError, "nonpositive spacing"):
            gradient(replace(geo, coordinates=((1.0,), (1.0,))), (0.0, 1.0))
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            gradient(geo, (math.nan, 0.0))

    def test_small_sign_and_exact_zero_detection(self):
        evidence = Evidence()
        evidence.add("tiny sign", -(2 ** -46), Q(1, 2 ** 46), Q(1, 2 ** 46))
        evidence.add("exact zero", 2 ** -46, Q(0), Q(0))
        self.assertEqual(len(evidence.failures), 2)


class LedgerTest(unittest.TestCase):
    def test_missing_evidence_rejected(self):
        ledger = json.loads((HERE / "results.json").read_text())
        self.assertFalse(coverage_issues(ledger["rows"]))
        rows = deepcopy(ledger["rows"])
        rows[0]["interface_gradient"] = {}
        self.assertTrue(coverage_issues(rows))
        self.assertTrue(coverage_issues(ledger["rows"][1:]))
        for name, digest in ledger["audit_source_sha256"].items():
            self.assertEqual(hashlib.sha256((HERE / name).read_bytes()).hexdigest(), digest)
        self.assertTrue(all(c["detected"] for c in ledger["negative_controls"].values()))
        self.assertEqual(len(ledger["rows"]), 48)
        self.assertEqual(len(ledger["parameter_validators"]), 28)
        self.assertTrue(all(r["status"] == "pass" for r in ledger["rows"]))

    def test_hash_rejection_before_native_build(self):
        pins, _ = selected_pins()
        pin = pins[MODEL.repository, MODEL.variant]
        with TemporaryDirectory() as scratch:
            path = pin.cache_path(Path(scratch))
            path.parent.mkdir(parents=True)
            path.write_bytes(b"not valid C")
            rows, validators = pin_report(pin, "compiler-must-not-run", Path(scratch), Path(scratch))
        self.assertEqual([r["status"] for r in rows], ["hash_mismatch", "hash_mismatch"])
        self.assertEqual(validators["status"], "hash_mismatch")


if __name__ == "__main__":
    unittest.main()
