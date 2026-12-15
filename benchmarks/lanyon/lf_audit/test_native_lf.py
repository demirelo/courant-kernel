"""Checks for the LF inventory and native adapter, with offline pinned bytes."""
from collections import Counter
from dataclasses import replace
import math
import os
import shutil
import struct
from tempfile import TemporaryDirectory
import unittest

from native_lf import Compiler, RUNNABLE, adapter, inventory, sha256


class InventoryTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.pins = {pin.entry.variant: pin for pin in inventory()}

    def test_all_72_classified_on_declared_api(self):
        self.assertEqual(Counter(pin.classification for pin in self.pins.values()),
                         {"standard_lf": 65, "scalar_dg_named": 6, "wave_propagation": 1})
        self.assertEqual(sum(len(pin.interfaces) for pin in self.pins.values() if pin.classification == "standard_lf"), 134)
        self.assertEqual(sum(len(pin.interfaces) for pin in self.pins.values() if pin.classification == "scalar_dg_named"), 8)
        for name, pin in self.pins.items():
            with self.subTest(name=name):
                self.assertEqual(pin.source_sha256, sha256(pin.source))
                self.assertEqual(pin.axes, tuple(a.axis for a in pin.interfaces))
                self.assertTrue(all(api.minus.endswith("_left_fluctuation") for api in pin.interfaces))
                self.assertTrue(all(api.plus.endswith("_right_fluctuation") for api in pin.interfaces))
                if pin.classification == "standard_lf":
                    self.assertFalse(pin.standard_api_missing)
                else:
                    self.assertEqual(len(pin.standard_api_missing), 3 * len(pin.axes))
                if pin.classification == "scalar_dg_named":
                    self.assertEqual(pin.scalar_equivalent_to, pin.model.prefix)
                    self.assertEqual(pin.model.state, ("f",))
        euler = self.pins["compressible_euler_2d"]
        self.assertEqual(euler.interfaces[0].speed, "compressible_euler_2d_wave_propagation_x_speed_family")
        with self.assertRaisesRegex(ValueError, "no runnable LF"):
            adapter(euler)


class NativeAdapterTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cc = os.environ.get("CC", "clang")
        if shutil.which(cc) is None:
            raise unittest.SkipTest(f"compiler unavailable: {cc}")
        tmp = TemporaryDirectory(prefix="ck-lf-adapter-test-")
        cls.addClassCleanup(tmp.cleanup)
        cls.pins = {pin.entry.variant: pin for pin in inventory()}
        cls.compiler = Compiler(cc, tmp.name)

    def test_pins_build_with_strict_flags(self):
        for pin in self.pins.values():
            if pin.classification not in RUNNABLE:
                continue
            with self.subTest(pin=pin.entry.variant):
                native = self.compiler.compile(pin)
                self.assertEqual(native.metadata["adapter_sha256"], sha256(adapter(pin).encode("ascii")))
                self.assertEqual(native.metadata["source_sha256"], sha256(pin.source))
                self.assertIn("-fno-fast-math", native.metadata["compile_flags"])
                self.assertIn("-ffp-contract=off", native.metadata["compile_flags"])

    def test_changed_pin_rejected(self):
        old = self.pins["inviscid_burgers_1d"]
        changed = old.source + b"\n"
        bad = replace(old, source=changed, source_sha256=sha256(changed))
        with self.assertRaisesRegex(ValueError, "pin changed"):
            self.compiler.compile(bad)

    def assert_raw_and_guard(self, apply, axis, left, right):
        raw = apply(axis, left, right)
        guarded = apply(axis, left, right, guarded=True)
        self.assertEqual(raw.status, 0)
        self.assertFalse(raw.guarded)
        self.assertTrue(math.isnan(raw.minus["f"]))
        self.assertTrue(math.isnan(raw.plus["f"]))
        self.assertEqual(guarded.status, 0)
        self.assertTrue(guarded.guarded)
        self.assertEqual(guarded.minus, {"f": 0.0})
        self.assertEqual(guarded.plus, {"f": 0.0})
        for a, b in ((raw.speed1, guarded.speed1), (raw.speed2, guarded.speed2),
                     (raw.flux_left["f"], guarded.flux_left["f"]), (raw.flux_right["f"], guarded.flux_right["f"])):
            self.assertEqual(struct.pack("<d", a), struct.pack("<d", b))

    def test_burgers_zero_retains_raw_failure(self):
        apply = self.compiler.compile(self.pins["inviscid_burgers_1d"])
        self.assert_raw_and_guard(apply, "x", {"x": 0.25, "f": -0.0}, {"x": 0.75, "f": 0.0})
        l, r = {"x": 0.25, "f": -0.75}, {"x": 0.75, "f": 1.0}
        raw = apply("x", l, r)
        self.assertEqual((raw.speed1, raw.speed2, raw.minus["f"], raw.plus["f"]), (-1, 1, -0.765625, 0.984375))
        self.assertEqual(apply("x", l, r, guarded=True), raw)

    def test_zero_normal_speed_with_unequal_advection_states(self):
        apply = self.compiler.compile(self.pins["linear_advection_2d_dg_p2"])
        left = {"x": 0.25, "y": 0.5, "ax": -0.5, "ay": 0.0, "f": 0.75}
        right = left | {"y": 0.75, "f": -1.0}
        self.assert_raw_and_guard(apply, "y", left, right)
        active = apply("x", left, right, guarded=True)
        self.assertEqual(active.status, 0)
        self.assertFalse(active.guarded)
        self.assertEqual((active.speed1, active.speed2, active.minus["f"], active.plus["f"]), (-0.5, 0.5, 0.875, 0.0))

    def test_predicates_checked_before_guard(self):
        apply = self.compiler.compile(self.pins["advection_diffusion_iso_1d"])
        l, r = {"x": 0.25, "a": 0, "f": -1, "D": 0}, {"x": 0.75, "a": 0, "f": 1, "D": 0}
        result = apply("x", l, r, guarded=True)
        self.assertEqual(result.status, 4)
        self.assertFalse(result.guarded)
        self.assertTrue(math.isnan(result.speed1))
        self.assertTrue(math.isnan(result.minus["f"]))
        with self.assertRaisesRegex(ValueError, "one parameter structure"):
            apply("x", l, r | {"D": 1})
        with self.assertRaisesRegex(ValueError, "finite"):
            apply("x", l | {"f": math.inf}, r)

    def test_validator_bits_are_separate(self):
        apply = self.compiler.compile(self.pins["compressible_euler_1d"])
        inputs = {"x": 0.25, "rho": 1.0, "mom": 0.0, "energy": 2.0, "gas_gamma": 1.5}
        bad = inputs | {"rho": 0.0}
        self.assertEqual(apply("x", bad, inputs).status, 1)
        self.assertEqual(apply("x", inputs, bad).status, 2)
        self.assertEqual(apply("x", bad, bad).status, 3)


if __name__ == "__main__":
    unittest.main()
