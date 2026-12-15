"""Exercise Euler capture, independent replay, and executable controls."""

from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from importlib.util import module_from_spec, spec_from_file_location
_spec = spec_from_file_location("generated_euler_verify", Path(__file__).resolve().with_name("verify.py"))
verify = module_from_spec(_spec)
_spec.loader.exec_module(verify)


class BitComparison(unittest.TestCase):
    def test_signed_zero_and_nonfinite_words(self):
        same = np.array([0.0, np.inf])
        changed = np.array([-0.0, np.inf])
        report = verify.compare(same, changed)
        self.assertFalse(verify.equal(report))
        self.assertEqual(report["mismatches"], 1)
        self.assertEqual(report["zero_sign_differences"], 1)
        self.assertEqual(report["nonfinite_words"], 2)
        self.assertEqual(report["first_mismatch"], {
            "index": (0,), "expected_bits": "0000000000000000", "observed_bits": "8000000000000000"})

    def test_sweep_mutations_require_unique_anchors(self):
        for mutation in ("cut", "sweep_sign"):
            with self.assertRaisesRegex(ValueError, "unique sweep anchor"):
                verify.mutate_sweep(b"duplicated or missing anchor", mutation)


class LiveEuler(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        scratch = TemporaryDirectory(prefix="test-ck-euler-generated-")
        cls.addClassCleanup(scratch.cleanup)
        cls.folder = Path(scratch.name).resolve()
        cls.source = verify.DRIVER.read_bytes()
        cls.native, _ = verify.build_c(cls.folder, cls.source)
        from eu_emit_c import splice
        generated = cls.folder / "generated"
        generated.mkdir()
        cls.generated_source = splice(cls.source, verify.GENERATED.read_bytes())
        cls.emitted, _ = verify.build_c(generated, cls.generated_source)
        cls.lean, _ = verify.build_lean(cls.folder, "lean", "leanc")

    def test_runtime_zero_convention_in_both_orders(self):
        result = verify.minmax_probe({"native": self.native, "generated": self.emitted}, self.lean, self.folder)
        self.assertTrue(result["passed"])
        first, second = result["zero_output_bits"]["native"][:2]
        self.assertEqual(first, second)
        self.assertEqual(first, [verify.ZN, verify.ZP, verify.ZP])

    def test_both_invalid_trace_sides_flatten_to_center(self):
        labels, data = verify.component_fixtures()
        evidence = verify.component_report(labels, data, {"native": self.native, "generated": self.emitted}, self.lean, self.folder)
        for row in evidence.values():
            self.assertTrue(row["passed"])
            self.assertEqual(row["guard_witnesses"]["lo_invalid"], [0, 1, 1])
            self.assertEqual(row["guard_witnesses"]["hi_invalid"], [1, 0, 1])
            self.assertEqual(row["both_traces_equal_center"], {"lo_invalid": True, "hi_invalid": True})

    def test_retry_and_both_thin_directions(self):
        paths = {"native": self.native, "generated": self.emitted}
        grids = verify.sweep_fixtures()
        for name in ("thin_x", "thin_y", "retry_and_flatten"):
            with self.subTest(grid=name):
                result = verify.sweep_report(name, grids[name], paths, self.lean, self.folder)
                self.assertTrue(result["passed"])
                self.assertEqual(set(result["peers"]["native"]), {"x", "xy", "stats"})
                if name == "retry_and_flatten":
                    self.assertGreater(result["flattened_after_xy"], 0)

    def test_live_sweep_sign_and_cut_are_detected(self):
        grid = verify.sweep_fixtures()["rectangular_dyadic"]
        for path, lib, source in (("native", self.native, self.source),
                                  ("generated", self.emitted, self.generated_source)):
            original = verify.sweep(lib, grid)
            for kind in ("cut", "sweep_sign", "cut_y", "sign_y"):
                with self.subTest(path=path, kind=kind):
                    scratch = self.folder / (path + kind)
                    scratch.mkdir()
                    altered, _ = verify.build_c(scratch, verify.mutate_sweep(source, kind))
                    changed = verify.sweep(altered, grid)
                    dx = verify.compare(original["x"], changed["x"])
                    self.assertEqual(dx["mismatches"] == 0, kind.endswith("_y"))
                    result = verify.compare(original["xy"], changed["xy"])
                    self.assertGreater(result["finite_mismatches"], 0)
                    self.assertEqual(result["nonfinite_words"], 0)

    def test_inputs_with_nonfinite_state_are_rejected(self):
        grid = verify.sweep_fixtures()["one_cell"]
        grid[0, 0, 3] = np.inf
        with self.assertRaisesRegex(ValueError, "status 2"):
            verify.sweep(self.native, grid)
        data, output = self.folder / "nonfinite.in", self.folder / "nonfinite.out"
        data.write_bytes(verify.records.field_bytes(grid))
        run = subprocess.run([self.lean, "sweeps", "1", "1", data, output], capture_output=True, text=True)
        self.assertNotEqual(run.returncode, 0)
        self.assertIn("nonfinite input", run.stderr)
        self.assertFalse(output.exists())


if __name__ == "__main__":
    unittest.main()
