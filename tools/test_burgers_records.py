"""Check the Burgers evidence without a compiler, network, or NumPy."""
from fractions import Fraction
import hashlib
from itertools import product
import json
import math
from pathlib import Path
import struct
import unittest

ROOT = Path(__file__).resolve().parents[1]
SUITE = ROOT / "benchmarks/lanyon"
ORIGINAL = {"sine_pre_shock": "0.08", "sine_shocked": "0.30",
            "pulse_shock_before_fan": "0.25", "pulse_shock_after_fan": "0.75"}


def read(folder):
    return json.loads((SUITE / folder / "results-m4-max.json").read_text())


def decode(bits):
    return struct.unpack(">d", bytes.fromhex(bits))[0]


class BurgersRecords(unittest.TestCase):
    def setUp(self):
        self.trace = read("burgers_trace")
        self.exact = read("burgers_exact")

    def test_sources(self):
        for files, count in ((self.exact["sources"], 10), (self.trace["sources_sha256"], 19)):
            self.assertEqual(len(files), count)
            for path, digest in files.items():
                self.assertEqual(hashlib.sha256((ROOT / path).read_bytes()).hexdigest(), digest, path)
        self.assertEqual(self.exact["revision"], "dd9b081228ea598daa1a097726a84246f94c075d")
        self.assertEqual(self.exact["public_sha256"],
                         "f045ea7f2355527cf8c3f38f5d922c3b120d9a586959ab8d31e6d3f416789f43")
        for build in self.trace["build"].values():
            self.assertTrue(build["actions"])
            for action in build["actions"]:
                self.assertEqual(action["fp_contract"], "off")
                self.assertFalse(action["unsafe_fp_options"] or action["fast_math_macro"] or action["finite_math_only"])

    def test_rational_sweep(self):
        rows = self.exact["cases"]
        self.assertEqual(Fraction(self.exact["common_abs_tol"]), Fraction(1, 10**12))
        self.assertEqual(self.exact["alphabet"], ["-1", "-1/2", "0", "1/2", "1"])
        self.assertCountEqual([(r["steps"], r["n"], r["periodic"]) for r in rows],
                              product([1, 2], [3, 4, 5], [False, True]))
        for row in rows:
            self.assertEqual(row["inputs"], 5**row["n"])
            self.assertEqual(row["dx"], row["steps"])
            self.assertEqual(Fraction(row["dt"]) / row["dx"], Fraction(1, 4))
            self.assertEqual(row["rejected_controls"], 4)
            faces = row["n"] - int(not row["periodic"])
            self.assertEqual(row["moving_faces"] + row["zero_speed_faces"],
                             2 * faces * row["inputs"] * row["steps"])
            if not row["periodic"]:
                self.assertEqual(row["inflow"] + row["outflow"] + row["balanced"],
                                 row["steps"] * row["inputs"])
                self.assertGreater(row["unequal_stage_transfers"], 0)
            for method in ("ck", "public_adapter"):
                error = row[method + "_max_error"]
                self.assertTrue(0 <= error <= 1e-12)
                self.assertEqual(error == 0, row[method + "_exact_inputs"] == row["inputs"])

    def check_replay(self):
        rows = self.trace["cases"]
        expected = list(product(ORIGINAL, (64, 128, 256, 512)))
        for ending in ("periodic", "open"):
            expected.extend([(f"seeded_{ending}", 17), (f"constant_{ending}", 9), (f"signed_zero_{ending}", 8)])
        expected.extend([("open_mass_gain", 8), ("open_mass_loss", 8), ("nominal_cfl_roundup", 3)])
        self.assertCountEqual([(r["case"], r["schedule"]["cells"]) for r in rows], expected)
        self.assertEqual(len(rows), self.trace["case_count"])
        for row in rows:
            name, plan, cmp = row["case"], row["schedule"], row["comparison"]
            n, steps = plan["cells"], plan["steps"]
            if name in ORIGINAL:
                self.assertEqual(steps, math.ceil(n * Fraction(ORIGINAL[name]) / Fraction("0.3")))
                self.assertEqual(plan["periodic"], int(name.startswith("sine")))
                self.assertEqual(row["physics"]["max_original_final_field_gap"], 0)
            scale = decode(plan["scale_bits"])
            self.assertEqual(scale, decode(plan["dt_bits"]) / decode(plan["dx_bits"]))
            ratio = Fraction(scale) * Fraction(decode(plan["speed_bound_bits"]))
            proof = row["exact_cfl"]
            self.assertEqual(ratio, Fraction(proof["numerator"], proof["denominator"]))
            self.assertTrue(0 < ratio <= Fraction(1, 3))
            self.assertEqual(ratio > Fraction("0.3"), name == "nominal_cfl_roundup")
            self.assertEqual(cmp["frames"], steps + 1)
            self.assertEqual(cmp["field_words"], n * (steps + 1))
            self.assertEqual(cmp["transfer_words"], 2 * (steps + 1))
            self.assertEqual(row["trace_bytes"], 8 * (n + 3) * (steps + 1))
            self.assertEqual(row["native_trace_sha256"], row["lean_trace_sha256"])
            self.assertRegex(row["native_trace_sha256"], "^[a-f0-9]{64}$")
            self.assertTrue(row["repeated_native_matches_full_native"])
            self.assertEqual(cmp["nonzero_bit_mismatches"], 0)
            for key in ("field", "transfer", "cumulative"):
                self.assertEqual(sum(cmp["zero_signs"][key].values()), 0)
            physics = row["physics"]
            self.assertEqual(physics["integrated_transfer"], decode(plan["native_solve_transfer_bits"]))
            self.assertLessEqual(abs(physics["final_mass"] - physics["initial_mass"] -
                                     physics["integrated_transfer"]), 1e-11)
            if name in ("open_mass_gain", "open_mass_loss"):
                self.assertGreater((1 if name.endswith("gain") else -1) * physics["integrated_transfer"], 1e-3)
        for k in ("frames", "field_words", "transfer_words", "nonzero_bit_mismatches"):
            self.assertEqual(self.trace[k], sum(r["comparison"][k] for r in rows))
        self.assertEqual(self.trace["native_api_rejection_checks"], 8 * len(rows))
        self.assertEqual(self.trace["cfl_above_nominal_decimal_cases"], 1)

    def test_replay(self):
        self.check_replay()

    def test_altered_records(self):
        for key in ("field_words", "transfer_words", "frames"):
            self.trace["cases"][0]["comparison"][key] -= 1
            with self.assertRaises(AssertionError):
                self.check_replay()
            self.trace["cases"][0]["comparison"][key] += 1
        self.trace["cases"][0]["exact_cfl"]["numerator"] += 1
        with self.assertRaises(AssertionError):
            self.check_replay()


if __name__ == "__main__":
    unittest.main()
