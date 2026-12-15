"""Test independent Euler wave replay and live signed-call controls."""

from pathlib import Path
from tempfile import TemporaryDirectory
import json
import unittest

import numpy as np

import ew_verify as verify
from ew_emit_c import generated_source, public_source, PIN_ROOTS, PIN_REL

PIN = next((root / PIN_REL for root in PIN_ROOTS if (root / PIN_REL).is_file()), verify.DEFAULT_PIN)


class FixtureAndPinTests(unittest.TestCase):
    def test_pin_mismatch_fails(self):
        with TemporaryDirectory() as scratch:
            source = Path(scratch) / "wrong.c"
            source.write_text("void wrong(void) {}\n")
            with self.assertRaisesRegex(ValueError, "Pinned Euler source digest differs"):
                verify.pin_source(source)

    def test_distinct_probe_blocks_and_endpoint_fixtures(self):
        probes = verify.fixtures()
        self.assertEqual(probes["original_component_probes"][1].shape, (128, 3, 4))
        labels, dyadic = probes["dyadic_and_endpoints"]
        self.assertEqual(len(labels), len(set(labels)))
        self.assertEqual(dyadic.shape, (104, 3, 4))
        for label, start in (("copied_left", 0), ("copied_right", 1)):
            data = dyadic[labels.index(label)]
            np.testing.assert_array_equal(data[start].view(np.uint64), data[start + 1].view(np.uint64))

    def test_archive_replay_and_independent_mutation_rejections(self):
        source = (verify.HERE / "verification.json").read_text()
        verify.check_archive(json.loads(source), PIN)
        edits = (
            lambda row: row["sweeps"][0]["generated"]["x"].update(mismatches=1),
            lambda row: row["components"][0]["axes"][0]["public"].update(max_abs_gap=5e-8),
            lambda row: row["mutations"].pop(),
            lambda row: row["build"]["compiles"]["public"]["command"].remove("-flto"),
        )
        for edit in edits:
            changed = json.loads(source)
            edit(changed)
            with self.assertRaises(ValueError):
                verify.check_archive(changed, PIN)


class LiveWaves(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        scratch = TemporaryDirectory(prefix="test-ck-euler-waves-")
        cls.addClassCleanup(scratch.cleanup)
        cls.folder = Path(scratch.name).resolve()
        cls.pin, _ = verify.pin_source(PIN)
        cls.libraries, _ = verify.build_c(cls.folder, {"generated": generated_source(), "public": public_source()}, cls.pin)
        cls.lean, _ = verify.build_lean(cls.folder, "lean", "leanc")

    def test_wave_and_guard_component_coverage(self):
        labels, data = verify.fixtures()["dyadic_and_endpoints"]
        result = verify.component_report("dyadic_and_endpoints", labels, data, self.libraries, self.lean, self.folder)
        self.assertTrue(result["passed"])
        for axis in result["axes"]:
            self.assertEqual(axis["generated"]["mismatches"], 0)
            self.assertTrue(all(axis["explicit_checks"].values()))
            self.assertEqual(axis["guard_uses"], 2)

    def test_single_cell_negative_zero_and_both_thin_orientations(self):
        all_grids = verify.previous.sweep_fixtures()
        for name in ("one_cell", "thin_x", "thin_y", "retry_and_flatten"):
            with self.subTest(name=name):
                row = verify.sweep_report(name, all_grids[name], self.libraries, self.lean, self.folder)
                self.assertTrue(row["passed"])
                if name == "one_cell":
                    self.assertEqual(row["singleton_zero_words"]["x"], [verify.previous.ZN] * 4)
                    self.assertEqual(row["singleton_zero_words"]["xy"], [verify.previous.ZN] * 4)
                if name == "retry_and_flatten":
                    self.assertEqual(row["lean_flatten_counts_x_xy"], [4, 6])

    def test_public_y_plus_control_preserves_x_and_minus(self):
        folder = self.folder / "public-y-plus"
        folder.mkdir()
        mutated, _ = verify.build_c(folder, {"public": public_source(wave_mutation="y_plus")}, self.pin)
        plain = self.libraries["public"]
        _, states = verify.fixtures()["dyadic_and_endpoints"]
        np.testing.assert_array_equal(verify.components(plain, 0, states).view(np.uint64),
                                      verify.components(mutated["public"], 0, states).view(np.uint64))
        expected, changed = (verify.components(provider, 1, states) for provider in (plain, mutated["public"]))
        np.testing.assert_array_equal(expected[:, 47:51].view(np.uint64), changed[:, 47:51].view(np.uint64))
        self.assertGreater(verify.previous.compare(expected[:, 51:55], changed[:, 51:55])["finite_mismatches"], 0)
        grid = verify.previous.sweep_fixtures()["rectangular_dyadic"]
        a, b = (verify.previous.sweep(lib, grid) for lib in (plain, mutated["public"]))
        self.assertEqual(verify.previous.compare(a["x"], b["x"])["mismatches"], 0)
        self.assertGreater(verify.previous.compare(a["xy"], b["xy"])["finite_mismatches"], 0)


if __name__ == "__main__":
    unittest.main()
