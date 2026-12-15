"""Test the R30 algebraic synthesis and selected source bindings."""

from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import synthesize_advection_cube as synthesis


PIN_PATH = Path(f"AdvectionDiffusion/{synthesis.PIN_REVISION}/implementations/linear_advection_3d.c")


def eval_terms(terms, left, right, magnitude):
    return sum(Fraction(coefficient) * left ** l * right ** r * magnitude ** a
               for (l, r, a), coefficient in terms)


class AdvectionCubeSynthesisTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        override = os.environ.get("CK_ADVECTION_CUBE_PIN")
        candidates = ([Path(override)] if override else
                      [synthesis.ROOT / root / PIN_PATH for root in (".lake/public-pde", "../../work/public-pde")])
        cls.pin = next((path for path in candidates if path.is_file()), None)
        if cls.pin is None:
            raise unittest.SkipTest("Set CK_ADVECTION_CUBE_PIN to the pinned public C file")
        data = cls.pin.read_bytes()
        if hashlib.sha256(data).hexdigest() != synthesis.PIN_SHA256:
            raise ValueError("Wrong pinned public C file")
        cls.sources = {"pin": data.decode(),
                       **{key: (synthesis.ROOT / path).read_text() for key, path in synthesis.FILES.items()}}

    def mutate(self, source, old, new, error):
        self.assertIn(old, self.sources[source])
        copies = {**self.sources, source: self.sources[source].replace(old, new, 1)}
        with self.assertRaisesRegex(ValueError, error):
            synthesis.check(**copies)

    def test_all_axes_and_signed_branches(self):
        result = synthesis.check(**self.sources)
        self.assertEqual(tuple(result), synthesis.AXES)
        for axis in synthesis.AXES:
            waves = result[axis]["fluctuations"]
            self.assertEqual(waves["minus"]["factor"], "fmin(0.0, speed)")
            self.assertEqual(waves["plus"]["factor"], "fmax(0.0, speed)")
            self.assertEqual(tuple(waves[side]["zero_speed"] for side in synthesis.SIDES), ("0", "0"))
            for speed in (Fraction(-3, 4), Fraction(-1, 47), Fraction(1, 7), Fraction(9, 8)):
                branch = "negative_speed" if speed < 0 else "positive_speed"
                for left, right in ((Fraction(-3, 7), Fraction(4, 7)), (Fraction(2), Fraction(-3)),
                                    (Fraction(0), Fraction(1, 2)), (Fraction(-1, 3), Fraction(-1, 3))):
                    with self.subTest(axis=axis, speed=speed, left=left, right=right):
                        jump, magnitude = right - left, abs(speed)
                        delta = speed * right - speed * left
                        expected = (-magnitude * (jump - delta / magnitude) / 2,
                                    magnitude * (jump + delta / magnitude) / 2)
                        self.assertEqual(tuple(eval_terms(waves[side][branch], left, right, magnitude)
                                               for side in synthesis.SIDES), expected)

    def test_wrong_directional_speed(self):
        self.mutate("header", "const double speed = velocity[1];", "const double speed = velocity[0];",
                    "Invalid expression")

    def test_wrong_sign(self):
        self.mutate("header", "*minus = fmin(0.0, speed) * jump;", "*minus = fmax(0.0, speed) * jump;",
                    "Generated x minus differs")

    def test_changed_trace_order(self):
        self.mutate("header", "const double jump = right - left;", "const double jump = left - right;",
                    "Generated x minus differs")

    def test_changed_factor_and_reintroduced_division(self):
        self.mutate("header", "*plus = fmax(0.0, speed) * jump;", "*plus = 0.5 * fmax(0.0, speed) * jump;",
                    "Generated x plus differs")
        self.mutate("header", "*plus = fmax(0.0, speed) * jump;", "*plus = (fmax(0.0, speed) * jump) / 1.0;",
                    "Division requires")

    def test_changed_public_divisor_and_clip(self):
        self.mutate("pin", "/ fabs(ax)", "/ ax", "Changed public x division")
        self.mutate("pin", "* fmin(speed_family.speed1, 0.0)", "* fmax(speed_family.speed1, 0.0)",
                    "Generated x minus differs")

    def test_changed_public_velocity_alias(self):
        signature = f"{synthesis.STEM}_lax_friedrichs_z_wave_family("
        prefix, body = self.sources["pin"].split(signature, 1)
        changed = prefix + signature + body.replace("double az = P->az;", "double az = P->ax;", 1)
        with self.assertRaisesRegex(ValueError, "Changed public z velocity binding"):
            synthesis.check(**{**self.sources, "pin": changed})

    def test_changed_active_binding(self):
        self.mutate("runner", "#define AC_Y_WAVES ck_ac_generated_y_waves",
                    "#define AC_Y_WAVES ck_ac_generated_z_waves", "Changed generated stage binding")

    def test_changed_zero_speed_guard(self):
        self.mutate("adapter", "velocity[index] == 0.0", "velocity[index] <= 0.0", "Changed public zero-speed guard")
        self.mutate("adapter", "*plus = 0.0;", "*plus = 1.0;", "Changed public zero-speed guard")
        self.mutate("adapter", "AC_PINNED_AXIS(z, 2)", "AC_PINNED_AXIS(z, 0)", "Changed public z runtime velocity binding")

    def test_wrong_reconstruction_and_flux(self):
        self.mutate("header", "*left = center - offset;", "*left = center + offset;",
                    "Changed generated x left reconstruction")
        self.mutate("header", "return velocity[2] * state;", "return -velocity[2] * state;",
                    "Changed generated z flux")

    def test_json_and_pin_rejection(self):
        cli = [sys.executable, str(synthesis.ROOT / "tools/synthesize_advection_cube.py")]
        with tempfile.TemporaryDirectory() as folder:
            output = Path(folder) / "evidence.json"
            subprocess.run([*cli, "--pin", str(self.pin), "--output", str(output)], check=True)
            evidence = json.loads(output.read_text())
            self.assertEqual(evidence["pin_blob"], synthesis.PIN_BLOB)
            self.assertEqual(evidence["directions"]["z"]["fluctuations"]["plus"]["factor"], "fmax(0.0, speed)")
            mutant = Path(folder) / "modified.c"
            mutant.write_bytes(self.pin.read_bytes() + b"\n")
            attempt = subprocess.run([*cli, "--pin", str(mutant)], capture_output=True, text=True)
            self.assertNotEqual(attempt.returncode, 0)
            self.assertIn("Wrong pinned public C file", attempt.stderr)


if __name__ == "__main__":
    unittest.main()
