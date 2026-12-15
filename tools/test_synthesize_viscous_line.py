"""Check the R31 algebra and reject changes to either pin or the active stencil."""

from fractions import Fraction
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import synthesize_viscous_line as synthesis


def eval_terms(terms, values):
    result = Fraction(0)
    for powers, coefficient in terms:
        term = Fraction(coefficient)
        for value, power in zip(values, powers):
            term *= value ** power
        result += term
    return result


class ViscousLineSynthesisTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        override = os.environ.get("CK_VISCOUS_LINE_SOURCE_DIR")
        relative = Path(f"BurgersEquation/{synthesis.REVISION}/implementations")
        candidates = ([Path(override)] if override else
                      [synthesis.ROOT / root / relative for root in (".lake/public-pde", "../../work/public-pde")])
        cls.directory = next((root for root in candidates if all(
            (root / info[0]).is_file() for info in synthesis.PINS.values())), None)
        if cls.directory is None:
            raise unittest.SkipTest("Set CK_VISCOUS_LINE_SOURCE_DIR to the pinned implementations directory")
        cls.pins = {variant: synthesis.verified_pin((cls.directory / info[0]).read_bytes(), variant)
                    for variant, info in synthesis.PINS.items()}
        cls.sources = {key: (synthesis.ROOT / path).read_text() for key, path in synthesis.FILES.items()}

    def mutate(self, key, old, new, message):
        pins, sources = self.pins.copy(), self.sources.copy()
        target = pins if key.startswith("pin_") else sources
        key = key.removeprefix("pin_")
        self.assertIn(old, target[key])
        target[key] = target[key].replace(old, new, 1)
        with self.assertRaisesRegex(ValueError, message):
            synthesis.check(pins, sources)

    def test_exact_selected_waves_for_general_and_pinned_speeds(self):
        result = synthesis.check(self.pins, self.sources)
        signs = {"minus": -1, "plus": 1}
        traces = ((-7, 1), (7, 1), (-1, -7), (1, 7), (-3, 3), (3, -3), (0, -2), (-1, 0))
        for side, sense in signs.items():
            wave = result[side]
            self.assertEqual(wave["zero_pair"], "0")
            self.assertEqual(len(wave["maximum_branches"]), 4)
            for left, right in ((Fraction(l, 7), Fraction(r, 7)) for l, r in traces):
                alpha = max(abs(left), abs(right))
                jump = right - left
                fj = (right ** 2 - left ** 2) / 2
                for speed in (alpha, alpha + Fraction(7, 13)):
                    with self.subTest(side=side, left=left, right=right, speed=speed):
                        raw = (sense * speed) * (jump + sense * fj / speed) / 2
                        self.assertEqual(eval_terms(wave["general_terms"], (left, right, speed)), raw)
                for label, trace in (("left", left), ("right", right)):
                    if abs(trace) == alpha:
                        branch = ("+" if trace > 0 else "-") + label
                        raw = (fj + sense * alpha * jump) / 2
                        self.assertEqual(eval_terms(wave["maximum_branches"][branch], (left, right)), raw)

    def test_diffusive_flux_with_nonzero_origins_and_cell_widths(self):
        result = synthesis.check(self.pins, self.sources)
        self.assertEqual(result["diffusion"]["selected"], "1.0 * viscosity * (right - left) / dx")
        for left, right, viscosity, dx, x in (
            (1, 4, Fraction(1, 3), Fraction(2, 9), 0),
            (-2, 5, Fraction(2, 5), Fraction(1, 4), Fraction(7, 8)),
            (7, -2, Fraction(3, 13), Fraction(1, 257), -1),
        ):
            with self.subTest(left=left, right=right, viscosity=viscosity, dx=dx, x=x):
                inputs = tuple(map(Fraction, (left, right, viscosity, dx, x)))
                self.assertEqual(eval_terms(result["diffusion"]["terms"], inputs),
                                 viscosity * (right - left) / ((x + dx) - x))

    def test_each_public_diffusion_coefficient(self):
        for variant, (_, coefficient, _, _) in synthesis.PINS.items():
            with self.subTest(variant=variant):
                self.mutate(f"pin_{variant}", f"({coefficient} * f_x)", f"(2.0 * {coefficient} * f_x)",
                            f"Changed {variant} diffusion coefficient")

    def test_public_viscosity_predicate(self):
        self.mutate("pin_full", "return (nu_xx > 0.0);", "return (nu_xx >= 0.0);",
                    "Changed full viscosity predicate")

    def test_public_gradient_orientation_and_interface_state(self):
        self.mutate("pin_full", "(x_Rx - x_Lx)", "(x_Lx - x_Rx)", "Public diffusive fluxes differ")
        self.mutate("pin_iso", "(0.5 * (f_Lx + f_Rx))", "(0.25 * (f_Lx + f_Rx))",
                    "Changed iso centered interface state")

    def test_public_lf_divisor_sign_and_clip(self):
        self.mutate("pin_iso", "/ fmax(fabs(f_L),", "/ fmin(fabs(f_L),", "Changed iso left wave divisor")
        self.mutate("pin_full", "speed_family->speed1 = -(fmax", "speed_family->speed1 = (fmax",
                    "Changed full signed LF speeds")
        self.mutate("pin_full", "* fmax(speed_family.speed2, 0.0)", "* fmin(speed_family.speed2, 0.0)",
                    "Changed full right fluctuation clipping")

    def test_generated_wave_sign_and_speed(self):
        self.mutate("header", "0.5 * (flux_jump - dissipation)", "0.5 * (flux_jump + dissipation)",
                    "Changed generated minus fluctuation polynomial")
        self.mutate("header", "fmax(fabs(left), fabs(right))", "fmin(fabs(left), fabs(right))",
                    "changed speed")

    def test_generated_dx_power_and_reconstruction(self):
        self.mutate("header", "(viscosity * inverse_dx) * (right - left)",
                    "(viscosity * inverse_dx * inverse_dx) * (right - left)", "Changed generated centered diffusive flux")
        self.mutate("header", "*left = center - offset;", "*left = center + offset;",
                    "Changed iso left reconstruction")

    def test_stencil_wrap_and_sign(self):
        self.mutate("spatial", "right[last], left[0]", "right[last], left[last]", "Changed periodic face")
        self.mutate("spatial", "const size_t previous = i == 0 ? last : i - 1;",
                    "const size_t previous = i == 0 ? 0 : i - 1;", "Changed periodic divergence indices")
        self.mutate("spatial", "(diffusive[i] - diffusive[previous])", "(diffusive[previous] - diffusive[i])",
                    "Changed viscous Euler stencil")

    def test_adapter_geometry_raw_routing_and_guard(self):
        self.mutate("adapter", "public_diffusion(viscosity, 0.0, dx, left, right",
                    "public_diffusion(viscosity, dx, 0.0, left, right", "Changed raw stage and unwrapped face geometry")
        self.mutate("adapter", "left == 0.0 && right == 0.0", "left == 0.0 || right == 0.0",
                    "Changed public zero-pair guard")
        self.mutate("adapter", "API(_raw_stage)", "API(_wrong_stage)", "Changed raw stage")
        self.mutate("full", "#define VL_PIN_PREFIX viscous_burgers_full_1d",
                    "#define VL_PIN_PREFIX viscous_burgers_iso_1d", "Changed full adapter binding")

    def test_generator_and_spatial_regeneration(self):
        self.mutate("header", "*plus = 0.5 * (flux_jump + dissipation);",
                    "*plus = (0.5 * (flux_jump + dissipation));", "Generated header regeneration differs")
        self.mutate("spatial", "/* Local frame after unwrapping", "/* Coordinates after unwrapping",
                    "Generated stencil regeneration differs")

    def test_cli_json_and_pin_rejection(self):
        command = [sys.executable, str(synthesis.ROOT / "tools/synthesize_viscous_line.py")]
        with tempfile.TemporaryDirectory() as directory:
            scratch = Path(directory)
            output = scratch / "witness.json"
            subprocess.run([*command, "--source-dir", str(self.directory), "--output", str(output)], check=True)
            data = json.loads(output.read_text())
            self.assertTrue(data["generated_regeneration_checked"])
            self.assertEqual(set(data["pins"]), {"iso", "full"})
            for variant, (path, _, _, _) in synthesis.PINS.items():
                (scratch / path).write_bytes((self.directory / path).read_bytes() + (b"\n" if variant == "full" else b""))
            attempt = subprocess.run([*command, "--source-dir", str(scratch)], capture_output=True, text=True)
            self.assertNotEqual(attempt.returncode, 0)
            self.assertIn("Wrong pinned public C file: viscous_burgers_full_1d.c", attempt.stderr)


if __name__ == "__main__":
    unittest.main()
