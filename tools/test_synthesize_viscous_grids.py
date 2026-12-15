"""Test the R33 exact component selection and active source bindings."""

from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import unittest

import synthesize_viscous_grids as synthesis


def evaluate(terms, values):
    result = Fraction(0)
    for powers, coefficient in terms:
        term = Fraction(coefficient)
        for value, power in zip(values, powers):
            term *= value ** power
        result += term
    return result


class ViscousGridsSynthesisTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        override = os.environ.get("CK_VISCOUS_GRIDS_SOURCE_DIR")
        suffix = Path(f"BurgersEquation/{synthesis.REVISION}/implementations")
        candidates = ([Path(override)] if override else
                      [synthesis.ROOT / root / suffix for root in (".lake/public-pde", "../../work/public-pde")])
        cls.directory = next((root for root in candidates if all(
            (root / synthesis.pin_file(d)).is_file() for d in synthesis.PINS)), None)
        if cls.directory is None:
            raise unittest.SkipTest("Set CK_VISCOUS_GRIDS_SOURCE_DIR to the pinned implementations directory")
        cls.pins = {d: synthesis.verified_pin((cls.directory / synthesis.pin_file(d)).read_bytes(), d)
                    for d in synthesis.PINS}
        cls.sources = {key: (synthesis.ROOT / path).read_text() for key, path in synthesis.FILES.items()}

    def mutate(self, key, old, new, message):
        pins, sources = self.pins.copy(), self.sources.copy()
        target = pins if isinstance(key, int) else sources
        self.assertIn(old, target[key])
        target[key] = target[key].replace(old, new, 1)
        with self.assertRaisesRegex(ValueError, message):
            synthesis.check(pins, sources)

    def test_exact_waves_use_both_signs_and_all_maximum_branches(self):
        report = synthesis.check(self.pins, self.sources)
        self.assertEqual(set(report), {"2d", "3d"})
        traces = ((-7, 1), (7, 1), (-1, -7), (1, 7), (-3, 3), (3, -3), (0, -2), (-1, 0))
        visited = set()
        for dimension, axes in report.items():
            self.assertEqual("".join(axes), "xy" if dimension == "2d" else "xyz")
            for axis, evidence in axes.items():
                for side, sense in (("minus", -1), ("plus", 1)):
                    wave = evidence["selected_forms"][side]
                    self.assertEqual(wave["zero_pair"], "0")
                    for l, r in traces:
                        left, right = Fraction(l, 7), Fraction(r, 7)
                        alpha = max(abs(left), abs(right))
                        jump = right - left
                        flux_jump = (right ** 2 - left ** 2) / 2
                        expected = (sense * alpha) * (jump + sense * flux_jump / alpha) / 2
                        with self.subTest(dimension=dimension, axis=axis, side=side, l=l, r=r):
                            self.assertEqual(evaluate(wave["laurent_terms"], (left, right, alpha)), expected)
                            for label, trace in (("left", left), ("right", right)):
                                if abs(trace) == alpha:
                                    branch = ("+" if trace > 0 else "-") + label
                                    self.assertEqual(evaluate(wave["maximum_branches"][branch], (left, right)),
                                                     expected)
                                    visited.add((axis, side, branch))
        self.assertEqual(len(visited), 24)

    def test_active_diffusion_and_all_centered_gradient_components(self):
        report = synthesis.check(self.pins, self.sources)
        left, right, viscosity, dx = Fraction(-11, 9), Fraction(7, 5), Fraction(4, 9), Fraction(3, 11)
        for dimension, axes in report.items():
            for axis, evidence in axes.items():
                with self.subTest(dimension=dimension, normal=axis):
                    self.assertEqual(evidence["normal_component"], axis)
                    diffusion = evidence["selected_forms"]["diffusion"]
                    self.assertEqual(diffusion["selected"], "1.0 * viscosity * (right - left) / dx")
                    self.assertEqual(evaluate(diffusion["laurent_terms"], (left, right, viscosity, dx, Fraction(0))),
                                     viscosity * (right - left) / dx)
                    gradients = evidence["gradient_coefficients_over_dx"]
                    self.assertEqual(set(gradients), set(axes))
                    self.assertEqual(gradients[axis], {f"f_L{axis}": "-1", f"f_R{axis}": "1"})
                    for tangent in set(axes) - {axis}:
                        self.assertEqual(gradients[tangent], {
                            f"f_L{axis}_L{tangent}": "-1/4", f"f_L{axis}_R{tangent}": "1/4",
                            f"f_R{axis}_L{tangent}": "-1/4", f"f_R{axis}_R{tangent}": "1/4",
                        })

    def test_reject_each_changed_pin_gradient_component(self):
        for dimension, pin in self.pins.items():
            for normal in synthesis.AXES[:dimension]:
                marker = f"{synthesis.pin_stem(dimension)}_centered_diffusion_{normal}_interface_gradient("
                split = pin.index(marker)
                prefix, suffix = pin[:split], pin[split:]
                for tangent in synthesis.AXES[:dimension]:
                    with self.subTest(dimension=dimension, normal=normal, tangent=tangent):
                        assignment = rf"(interface_gradient->interface_f_{tangent} = )([^;]+);"
                        changed_suffix, changes = re.subn(assignment, r"\g<1>2 * (\g<2>);", suffix, count=1)
                        self.assertEqual(changes, 1)
                        pins = {**self.pins, dimension: prefix + changed_suffix}
                        with self.assertRaisesRegex(ValueError, f"Changed {dimension}D {normal} gradient component {tangent}"):
                            synthesis.check(pins, self.sources)

    def test_reject_changed_pin_fluxes_limiter_and_wave_operators(self):
        mutations = (
            (2, "(nu * f_y)", "(2 * nu * f_y)", "Changed 2D y viscosity factor"),
            (3, "(nu * f_z)", "(2 * nu * f_z)", "Changed 3D z viscosity factor"),
            (2, "return (nu > 0.0);", "return (nu >= 0.0);", "Changed 2D viscosity validator"),
            (3, "(0.5 * (f_Lx + f_Rx))", "(0.25 * (f_Lx + f_Rx))", "Changed 3D x centered state"),
            (3, "/ fmax(fabs(f_L),", "/ fmin(fabs(f_L),", "left wave divisor"),
            (2, "speed_family->speed1 = -(fmax", "speed_family->speed1 = (fmax", "signed speeds"),
            (3, "* fmax(speed_family.speed2, 0.0)", "* fmin(speed_family.speed2, 0.0)", "right clipping"),
            ("header", "*right = center + offset;", "*right = center - offset;", "right reconstruction"),
        )
        for key, old, new, message in mutations:
            with self.subTest(key=key, message=message):
                self.mutate(key, old, new, message)

    def test_reject_changed_generated_algebra(self):
        for old, new, message in (
            ("0.5 * (flux_jump - dissipation)", "0.5 * (flux_jump + dissipation)", "minus fluctuation polynomial"),
            ("fmax(fabs(left), fabs(right))", "fmin(fabs(left), fabs(right))", "changed speed"),
            ("viscosity * inverse_dx", "viscosity * inverse_dx * inverse_dx", "centered viscous flux"),
        ):
            with self.subTest(message=message):
                self.mutate("header", old, new, message)

    def test_reject_changed_spatial_flux_index_or_stage_order(self):
        for cap in "XYZ":
            with self.subTest(axis=cap):
                self.mutate("spatial", f"VG_{cap}_DIFFUSION(n, dx, inverse_dx, viscosity, input, i, base + j)",
                            f"VG_{cap}_DIFFUSION(n, dx, inverse_dx, viscosity, input, i, i + stride)",
                            f"{cap.lower()} periodic sweep")
        self.mutate("spatial", "diffusive[i] - diffusive[last + j]", "diffusive[last + j] - diffusive[i]",
                    "2D x periodic sweep")
        self.mutate("spatial", "VG_Z_SWEEP(n, scale, dx, inverse_dx", "VG_X_SWEEP(n, scale, dx, inverse_dx",
                    "unsplit sweep sequence")
        self.mutate("runner", "viscosity, stage1, next,", "viscosity, current, next,", "SSPRK2")
        self.mutate("runner", "const double inverse_dx = 1.0 / dx;", "const double inverse_dx = dx;",
                    "physical scales")

    def test_reject_changed_adapters_guard_axis_or_geometry(self):
        self.mutate("gradients", "position(axis, 0.0, tangent, -dx)", "position(axis, 0.0, tangent, dx)",
                    "transverse coordinates")
        self.mutate("gradients", "jm = ck_vg_neighbor(j, n, stride, 0);",
                    "jm = ck_vg_neighbor(i, n, stride, 0);", "transverse periodic neighbors")
        self.mutate("gradients", "TANGENT(x), TANGENT(y), NORMAL(q)", "TANGENT(y), TANGENT(x), NORMAL(q)",
                    "3D z gradient arguments")
        self.mutate("internal", "axis == 1 ? n : n * n", "axis == 1 ? 1 : n * n",
                    "periodic coordinate neighbor")
        self.mutate("template", "left == 0.0 && right == 0.0", "left == 0.0 || right == 0.0", "zero-pair guard")
        self.mutate("template", "#define VG_Z_WAVES public_z_raw", "#define VG_Z_WAVES public_z_guarded",
                    "public raw stencil bindings")
        self.mutate("public_runner", "SOLVERS(guarded)", "SOLVERS(other)", "raw and guarded solve modes")

    def test_reject_inactive_copy_of_standard_gradient_adapter(self):
        gradient = self.sources["gradients"]
        self.mutate("gradients", gradient, "#if 0\n" + gradient + "#endif\n", "gradient conditional directives")

    def test_require_exact_regeneration(self):
        self.mutate("header", "0.5 * (flux_jump + dissipation);", "(0.5 * (flux_jump + dissipation));",
                    "Generated header regeneration failed")
        self.mutate("spatial", "/* X direction. */", "/* Direction x. */", "Generated spatial regeneration failed")

    def test_cli_evidence_matches_input_bytes_and_rejects_altered_pin(self):
        command = [sys.executable, str(synthesis.ROOT / "tools/synthesize_viscous_grids.py")]
        with tempfile.TemporaryDirectory() as directory:
            scratch = Path(directory)
            output = scratch / "witness.json"
            subprocess.run([*command, "--source-dir", str(self.directory), "--output", str(output)], check=True)
            data = json.loads(output.read_text())
            self.assertTrue(data["regeneration_checked"])
            self.assertEqual(set(data["pins"]), {"2d", "3d"})
            for file, digest in data["source_sha256"].items():
                self.assertEqual(digest, hashlib.sha256((synthesis.ROOT / file).read_bytes()).hexdigest())
            for dimension in self.pins:
                path = synthesis.pin_file(dimension)
                (scratch / path).write_bytes((self.directory / path).read_bytes() + (b"\n" if dimension == 3 else b""))
            attempt = subprocess.run([*command, "--source-dir", str(scratch)], capture_output=True, text=True)
            self.assertNotEqual(attempt.returncode, 0)
            self.assertIn("Wrong pinned public C file: viscous_burgers_isotropic_3d.c", attempt.stderr)


if __name__ == "__main__":
    unittest.main()
