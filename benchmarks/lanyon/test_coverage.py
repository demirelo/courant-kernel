"""The public flux ledger must cover every pinned axis exactly once."""
import hashlib
import importlib.util
import json
from pathlib import Path
import unittest

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("ck_coverage", HERE / "coverage.py")
ledger = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ledger)


class CoverageTests(unittest.TestCase):
    def setUp(self):
        data = (HERE / "upstream.json").read_bytes()
        self.digest = hashlib.sha256(data).hexdigest()
        self.pins = json.loads(data)
        self.audit = json.loads((HERE / "flux_audit/results.json").read_text())

    def count(self):
        return ledger.raw_fluxes(self.audit, self.pins, self.digest)

    def test_full_inventory(self):
        self.assertEqual(self.count(), 144)
        self.assertEqual(ledger.render(), (HERE / "COVERAGE.md").read_text())

    def test_convention_cannot_count_as_physical_match(self):
        row = next(x for x in self.audit["rows"] if x["status"] == "convention_match")
        row["status"] = "pass"
        with self.assertRaisesRegex(ValueError, "unresolved raw flux"):
            self.count()

    def test_vector_wave_coverage(self):
        audit = json.loads((HERE / "vector_lf/results.json").read_bytes())
        labels = ledger.vector_waves(audit, self.pins, self.digest)
        self.assertEqual(len(labels), 29)
        self.assertNotIn("compressible_euler_2d", labels)
        audit["rows"].pop()
        with self.assertRaisesRegex(ValueError, "missing vector direction"):
            ledger.vector_waves(audit, self.pins, self.digest)

    def test_fluctuation_coverage(self):
        audit = json.loads((HERE / "lf_audit/results.json").read_bytes())
        scalar, directions = ledger.fluctuation_axes(audit, self.pins, self.digest)
        self.assertEqual((len(scalar), directions), (42, 72))
        audit["rows"].pop()
        with self.assertRaisesRegex(ValueError, "missing fluctuation direction"):
            ledger.fluctuation_axes(audit, self.pins, self.digest)

    def test_preserve_raw_failures(self):
        audit = json.loads((HERE / "lf_audit/results.json").read_bytes())
        audit["rows"][0]["lines"]["raw"] = {"pass": 2}
        with self.assertRaisesRegex(ValueError, "unaccounted line failure"):
            ledger.fluctuation_axes(audit, self.pins, self.digest)

    def test_diffusion_evidence(self):
        data = json.loads((HERE / "diffusion_audit/results.json").read_text())
        names, count = ledger.diffusion_axes(data, self.pins, self.digest)
        self.assertEqual((len(names), count), (28, 48))
        data["rows"].pop()
        with self.assertRaisesRegex(ValueError, "missing diffusion evidence"):
            ledger.diffusion_axes(data, self.pins, self.digest)

    def test_diffusion_failed_sample(self):
        data = json.loads((HERE / "diffusion_audit/results.json").read_text())
        data["rows"][0]["interface_flux"]["failed_samples"].append({"sample": "changed sign"})
        with self.assertRaisesRegex(ValueError, "failed diffusion check"):
            ledger.diffusion_axes(data, self.pins, self.digest)

    def test_diffusion_missing_gradient(self):
        data = json.loads((HERE / "diffusion_audit/results.json").read_text())
        data["rows"][0]["interface_gradient"].pop("x")
        with self.assertRaisesRegex(ValueError, "incomplete diffusion evidence"):
            ledger.diffusion_axes(data, self.pins, self.digest)

    def test_missing_provenance(self):
        self.audit["compiler_provenance_sha256"] = ""
        with self.assertRaisesRegex(ValueError, "compiler provenance"):
            self.count()

    def test_missing_axis(self):
        self.audit["rows"].pop()
        with self.assertRaisesRegex(ValueError, "missing flux evidence"):
            self.count()

    def test_duplicate_axis(self):
        self.audit["rows"][-1] = self.audit["rows"][0]
        with self.assertRaisesRegex(ValueError, "unexpected flux evidence"):
            self.count()

    def test_wrong_blob(self):
        self.audit["rows"][0]["observed_git_blob_sha1"] = "0" * 40
        with self.assertRaisesRegex(ValueError, "incorrect flux pin"):
            self.count()

    def test_excluded_sample(self):
        self.audit["rows"][0]["compiled"]["exclusions"].append({"sample": 0})
        with self.assertRaisesRegex(ValueError, "unresolved raw flux"):
            self.count()

    def test_error_above_tolerance(self):
        self.audit["rows"][0]["compiled"]["worst_term_scaled_error"]["value"] = "1/999999999999"
        with self.assertRaisesRegex(ValueError, "unresolved raw flux"):
            self.count()


if __name__ == "__main__":
    unittest.main()
