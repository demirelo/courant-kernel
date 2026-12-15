"""Exercise the restricted Euler adapter against the original C pin."""

from dataclasses import replace
from fractions import Fraction
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import adapter
import native_lf


class EulerAdapterTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        work_cache = Path(__file__).resolve().parents[5] / "work" / "public-pde"
        cache = next((candidate for candidate in (native_lf.CACHE, work_cache)
                      if adapter.ENTRY.cache_path(candidate).is_file()), None)
        if cache is None:
            raise FileNotFoundError("Set CK_PDE_CACHE to the verified public pin cache")
        cls.pin = next(pin for pin in native_lf.inventory(cache) if pin.entry == adapter.ENTRY)

    def test_original_and_generation_copy(self):
        adapter.check_pin(self.pin)
        copy = replace(self.pin, classification=adapter.GENERATOR_CLASSIFICATION)
        generated = adapter.check_copy(self.pin, copy)
        self.assertEqual(generated, native_lf.adapter(copy))
        self.assertIn('#include "pin.c"', generated)
        for axis in adapter.AXES:
            self.assertIn(f"{adapter.ROUTINE_PREFIX}_{axis}_right_fluctuation(", generated)
        self.assertEqual(self.pin.classification, adapter.METHOD)

    def test_wrong_pin_prefix_method_and_directions(self):
        wrong_blob = replace(self.pin.entry, expected_blob="0" * 40)
        wrong_revision = replace(self.pin.entry, revision="0" * 40)
        for changed, error in (
            (replace(self.pin, entry=wrong_blob), "pinned allowlist"),
            (replace(self.pin, entry=wrong_revision), "pinned allowlist"),
            (replace(self.pin, source=self.pin.source + b"\n"), "source bytes or digest"),
            (replace(self.pin, routine_prefix="compressible_euler_2d_lax_friedrichs"), "routine prefix"),
            (replace(self.pin, classification="standard_lf"), "wave-propagation classification"),
            (replace(self.pin, axes=("x",)), "directions"),
            (replace(self.pin, interfaces=self.pin.interfaces[:1]), "directions"),
        ):
            with self.subTest(error=error), self.assertRaisesRegex(ValueError, error):
                adapter.check_pin(changed)

    def test_reject_second_copy_change(self):
        copy = replace(self.pin, classification=adapter.GENERATOR_CLASSIFICATION)
        for changed in (replace(copy, source=copy.source + b"\n"), replace(copy, reason="Changed"),
                        replace(copy, axes=("x",)), self.pin):
            with self.assertRaisesRegex(ValueError, "may change only classification"):
                adapter.check_copy(self.pin, changed)

    def test_reject_generated_call_to_other_method(self):
        copy = replace(self.pin, classification=adapter.GENERATOR_CLASSIFICATION)
        generated = native_lf.adapter(copy)
        changed = generated.replace(f"{adapter.ROUTINE_PREFIX}_y_left_fluctuation(",
                                    "compressible_euler_2d_lax_friedrichs_y_left_fluctuation(")
        self.assertNotEqual(changed, generated)
        with patch.object(native_lf, "adapter", return_value=changed):
            with self.assertRaisesRegex(ValueError, "differ from the original"):
                adapter.check_copy(self.pin, copy)

    def test_two_compiles_and_original_predicates(self):
        left = {"x": Fraction(0), "y": Fraction(0), "rho": Fraction(1), "momx": Fraction(1, 4),
                "momy": Fraction(1, 2), "energy": Fraction(3, 2), "gas_gamma": Fraction(3, 2)}
        right = left | {"rho": Fraction(5, 4), "momx": Fraction(-1, 2),
                        "momy": Fraction(1, 4), "energy": Fraction(7, 4)}
        with TemporaryDirectory() as scratch:
            providers = [adapter.compile_euler(native_lf.Compiler("clang", Path(scratch) / str(i)), self.pin)
                         for i in range(2)]
            for native in providers:
                self.assertIs(native.pin, self.pin)
                self.assertEqual(native.metadata["classification"], adapter.METHOD)
                self.assertEqual(native.metadata["generator_classification"], adapter.GENERATOR_CLASSIFICATION)
                self.assertEqual(native.metadata["git_blob_sha1"], adapter.ENTRY.expected_blob)
                self.assertEqual(native.metadata["source_sha256"], adapter.PIN_SHA256)
                for axis in adapter.AXES:
                    with self.subTest(axis=axis):
                        raw = native(axis, left, right)
                        self.assertEqual(raw.status, 0)
                        self.assertFalse(raw.guarded)
                        self.assertTrue(math.isfinite(raw.speed2))
                        self.assertGreater(raw.speed2, 0)
                        self.assertEqual(raw.speed1, -raw.speed2)
                        self.assertEqual(raw.flux_left["rho"], left["mom" + axis])
                        self.assertEqual(raw.flux_right["rho"], right["mom" + axis])
                        self.assertEqual(native(axis, left | {"rho": Fraction(0)}, right).status, 1)
                        self.assertEqual(native(axis, left, right | {"energy": Fraction(0)}).status, 2)
                        self.assertEqual(native(axis, left | {"gas_gamma": Fraction(1)},
                                                right | {"gas_gamma": Fraction(1)}).status, 4)
            self.assertEqual(providers[0].metadata, providers[1].metadata)
            for axis in adapter.AXES:
                self.assertEqual(providers[0](axis, left, right), providers[1](axis, left, right))


if __name__ == "__main__":
    unittest.main()
