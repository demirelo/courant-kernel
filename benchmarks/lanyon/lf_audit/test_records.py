"""Recheck pinned LF evidence and reject changed scalar records."""
import copy
import gzip
import hashlib
import json
from pathlib import Path
import unittest

import formula
import native_lf
import records
import scalar

HERE = Path(__file__).resolve().parent


class Records(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report = json.loads((HERE / "results.json").read_bytes())
        cls.payload = gzip.decompress((HERE / "samples.json.gz").read_bytes())
        cls.samples = json.loads(cls.payload)
        cls.pins = {p.entry.variant: p for p in native_lf.inventory()}

    def test_provenance(self):
        self.assertEqual(hashlib.sha256(self.payload).hexdigest(), self.report["detail_sha256"])
        self.assertEqual(self.report["inventory"], [p.record() for p in self.pins.values()])
        for name, expected in self.report["sources"].items():
            self.assertEqual(native_lf.sha256((HERE.parents[2] / name).read_bytes()), expected, name)
        self.assertEqual(self.report["compiled_adapters"],
                         {name: native_lf.sha256(native_lf.adapter(pin).encode("ascii"))
                          for name, pin in self.pins.items() if pin.classification in native_lf.RUNNABLE})
        self.assertEqual(len(self.report["compiled_adapters"]), 71)
        self.assertEqual(self.report["negative_controls"], scalar.negative_controls())
        self.assertEqual(len(self.samples), 42)
        self.assertEqual(len(self.report["rows"]), 72)
        self.assertEqual(sum(row["probes"] for row in self.report["rows"]), 5616)
        self.assertEqual(sum(row["raw_nonfinite"] for row in self.report["rows"]), 1512)

    def test_summary_and_sources(self):
        scalar.verify_required_zero_witnesses([item["interfaces"] for item in self.samples])
        computed = []
        for item in self.samples:
            meta = item["interfaces"]
            pin = self.pins[meta["variant"]]
            self.assertEqual(meta["git_blob_sha1"], pin.entry.expected_blob)
            self.assertEqual(meta["source_sha256"], pin.source_sha256)
            self.assertEqual(item["build"]["adapter_sha256"], native_lf.sha256(native_lf.adapter(pin).encode("ascii")))
            self.assertEqual(set(meta["axes"]), set(pin.axes))
            records.check_parameters(meta["variant"], pin.axes, meta["parameter_controls"])
            for axis in pin.axes:
                result = formula.check(pin.source.decode(), pin.model, axis)
                self.assertEqual(result, item["formulas"][axis])
                lines = [r for r in item["lines"] if r["axis"] == axis]
                computed.append(records.summarize(meta["repository"], meta["variant"], axis,
                                                  meta["axes"][axis], lines, result))
        self.assertEqual(computed, self.report["rows"])

    def test_raw_and_guarded_counts(self):
        rows = self.report["rows"]
        self.assertEqual(sum(r["classification"] == "scalar_dg_named" for r in rows), 8)
        self.assertEqual(self.report["scalar_file_counts"], {"standard_lf": 36, "scalar_dg_named": 6})
        for mode, passes, failures in (("raw", 108, 72), ("guarded", 180, 0)):
            counts = [r["lines"][mode] for r in rows]
            self.assertEqual(sum(item["pass"] for item in counts), passes)
            self.assertEqual(sum(item.get("fail_nonfinite", 0) for item in counts), failures)
        for item in self.samples:
            for line in item["lines"]:
                if line["status"] == "pass":
                    self.assertEqual(line["max_field_error_exact"], "0")
                    self.assertEqual(line["mass_error_exact"], "0")
                if line["mode"] == "guarded" and line["case"] == "zero_speed":
                    self.assertEqual(line["guarded_face_indices"], list(range(8)))

    def test_empty_controls(self):
        with self.assertRaisesRegex(ValueError, "parameter controls"):
            records.check_parameters("viscous_burgers_full_2d", ("x", "y"), [])
        records.check_parameters("linear_advection_1d", ("x",), [])

    def test_changed_label_does_not_create_new_input(self):
        item = self.samples[0]
        check = copy.deepcopy(item["interfaces"]["axes"]["x"])
        check["rows"][1] = dict(check["rows"][0], case="renamed")
        with self.assertRaisesRegex(ValueError, "repeated probe values"):
            records.summarize("BurgersEquation", "inviscid_burgers_1d", "x", check,
                              item["lines"], item["formulas"]["x"])

    def test_tampered_line(self):
        line = copy.deepcopy(self.samples[0]["lines"][0])
        line["faces"][0]["plus"] += 0.1
        with self.assertRaises(ValueError):
            records.check_line(line)

    def test_tampered_denominator(self):
        pin = self.pins["inviscid_burgers_2d"]
        changed = pin.source.decode().replace("fmax(fabs(f_L)", "fmin(fabs(f_L)")
        with self.assertRaises(ValueError):
            formula.check(changed, pin.model, "y")

    def test_lost_failure(self):
        first = self.samples[0]
        check = copy.deepcopy(first["interfaces"]["axes"]["x"])
        check["rows"][0]["raw"]["minus"] = 0
        with self.assertRaisesRegex(ValueError, "missing raw failure"):
            records.summarize("BurgersEquation", "inviscid_burgers_1d", "x", check,
                              first["lines"], first["formulas"]["x"])


if __name__ == "__main__":
    unittest.main()
