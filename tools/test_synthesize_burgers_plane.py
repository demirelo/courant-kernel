"""Exercise the R26 symbolic checks against actual C and controlled changes.

Set CK_BURGERS_PLANE_PIN to a local copy of the pinned public C file if
it is outside the project's public source cache.
"""

from fractions import Fraction
import hashlib
import os
from pathlib import Path
import unittest

import synthesize_burgers_plane as synthesis


REVISION = "dd9b081228ea598daa1a097726a84246f94c075d"
PIN_PATH = Path(f"BurgersEquation/{REVISION}/implementations/inviscid_burgers_2d.c")


def eval_dag(dag, left, right):
    values = []
    for op, *args in dag["nodes"]:
        if op == "input":
            value = {"left": left, "right": right}[args[0]]
        elif op == "rational":
            value = Fraction(args[0])
        else:
            operands = [values[i] for i in args]
            value = {"abs": abs, "max": max, "mul": Fraction.__mul__,
                     "add": Fraction.__add__}[op](*operands)
        values.append(value)
    return values[dag["result"]]


class PlanarBurgersSynthesisTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        raw = os.environ.get("CK_BURGERS_PLANE_PIN")
        candidates = ([Path(raw)] if raw else [synthesis.ROOT / ".lake/public-pde" / PIN_PATH,
                                                synthesis.ROOT / "../../work/public-pde" / PIN_PATH])
        pin = next((p for p in candidates if p.is_file()), None)
        if pin is None:
            raise unittest.SkipTest("Set CK_BURGERS_PLANE_PIN to the pinned public C file")
        data = pin.read_bytes()
        if hashlib.sha256(data).hexdigest() != synthesis.PIN_SHA256:
            raise ValueError("Wrong pinned public C file")
        cls.sources = dict(pin=data.decode(), **{key: (synthesis.ROOT / path).read_text()
                           for key, path in (("header", synthesis.HEADER), ("runner", synthesis.RUNNER),
                                             ("stage", synthesis.STAGE), ("adapter", synthesis.ADAPTER))})

    def mutate(self, source, before, after, error):
        sources = self.sources.copy()
        self.assertIn(before, sources[source])
        sources[source] = sources[source].replace(before, after, 1)
        with self.assertRaisesRegex(ValueError, error):
            synthesis.check(**sources)

    def test_actual_c_and_emitted_dags(self):
        result = synthesis.check(**self.sources)
        for axis in synthesis.AXES:
            self.assertEqual(result[axis]["both_zero"], {"minus": "0", "plus": "0"})
            for traces in ((0, 0), (5, 0), (0, -2), (-2, 4), (-3, -3), (3, 4), (7, -5)):
                with self.subTest(axis=axis, traces=traces):
                    left, right = (Fraction(trace, 7) for trace in traces)
                    speed = max(abs(left), abs(right))
                    if speed == 0:
                        expected = (0, 0)
                    else:
                        jump = right - left
                        flux_jump = (right ** 2 - left ** 2) / 2
                        expected = (-speed * (jump - flux_jump / speed) / 2,
                                    speed * (jump + flux_jump / speed) / 2)
                    dags = result[axis]["nonzero_speed"]
                    self.assertEqual(tuple(eval_dag(dags[sign], left, right) for sign in ("minus", "plus")),
                                     expected)

    def test_changed_factor(self):
        self.mutate("header", "0.5 * (jump_flux - dissipation)", "0.5000000000000001 * (jump_flux - dissipation)",
                    "Generated x minus polynomial differs")

    def test_missing_factor(self):
        self.mutate("header", "0.5 * (jump_flux + dissipation)", "jump_flux + dissipation",
                    "Generated x plus polynomial differs")

    def test_sign_in_y_only(self):
        self.mutate("header", "    const double jump_flux = ck_bp_generated_y_flux(right) - ck_bp_generated_y_flux(left);",
                    "    const double jump_flux = ck_bp_generated_y_flux(left) - ck_bp_generated_y_flux(right);",
                    "Generated y minus polynomial differs")

    def test_changed_speed(self):
        self.mutate("header", "fmax(fabs(left), fabs(right))", "fmax(left, right)", "changed speed")

    def test_reintroduced_division(self):
        self.mutate("header", "0.5 * (jump_flux - dissipation)", "(jump_flux - dissipation) / 2.0",
                    "Division is only allowed")

    def test_changed_public_zero_guard(self):
        self.mutate("adapter", "left == 0 && right == 0", "left == 0 || right == 0", "Public zero guard changed")

    def test_changed_public_zero_result(self):
        self.mutate("adapter", "*minus = 0;", "*minus = 1;", "Public zero guard changed")

    def test_changed_active_binding(self):
        self.mutate("runner", "#define BP_Y_WAVES ck_bp_generated_y_waves",
                    "#define BP_Y_WAVES ck_bp_generated_x_waves", "Generated stage bindings changed")

    def test_checked_reconstruction(self):
        self.mutate("header", "*left = center - offset;", "*left = center + offset;",
                    "Generated x left reconstruction differs")


if __name__ == "__main__":
    unittest.main()
