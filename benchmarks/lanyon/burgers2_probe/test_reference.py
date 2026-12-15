"""Independent moments and archived component gates."""
import hashlib
import json
from fractions import Fraction as Q
from pathlib import Path
import unittest

from reference import GL3, GL8, exact, exact_table, llf, quadrature, quadrature_table


class ReferenceTest(unittest.TestCase):
    def test_degree_six_alias_changes_sign(self):
        q = (0, 0, 0, 0, 0, 0, 1, 0, 0)
        self.assertEqual(exact(q, exact_table(2))[0][7], Q(4, 35))
        self.assertAlmostEqual(quadrature(q, quadrature_table(2, GL3))[0][7][0], -1 / 25)
        self.assertAlmostEqual(quadrature(q, quadrature_table(2, GL8))[0][7][0], 4 / 35)

    def test_x_and_y_mixed_mode_differ(self):
        q = (1, 1, 0, 0)
        volume = exact(q, exact_table(1))
        self.assertEqual(volume[0][3], 0)
        self.assertEqual(volume[1][3], Q(4, 3))

    def test_llf_signed_fluctuations(self):
        self.assertEqual(llf(0, 0)[0], 0)
        flux, components = llf(-0.25, 0.5)
        self.assertEqual(flux, Q(-7, 64))
        f_left, f_right, left_speed, right_speed, left_wave, right_wave, minus, plus = components
        self.assertEqual(left_speed * left_wave, minus)
        self.assertEqual(right_speed * right_wave, plus)
        self.assertEqual(f_left + minus, f_right - plus)
        self.assertEqual(minus + plus, f_right - f_left)


class ArchiveTest(unittest.TestCase):
    def test_component_gates(self):
        here = Path(__file__).resolve().parent
        ledger = json.loads((here / "results.json").read_text())
        self.assertEqual(ledger["adapter_sha256"],
                         hashlib.sha256((here / "public_adapter.c").read_bytes()).hexdigest())
        self.assertEqual(ledger["adapter_header_sha256"],
                         hashlib.sha256((here / "public_adapter.h").read_bytes()).hexdigest())
        for p, failures in zip(ledger["pins"], (1, 10), strict=True):
            with self.subTest(p=p["degree"]):
                self.assertTrue(p["face_adapter_compatible"])
                self.assertFalse(p["volume_compatible"])
                self.assertFalse(p["riemann_and_face"]["raw_riemann_compatible"])
                self.assertEqual(p["point_and_trace"]["transposed_point"]["status"], "pass")
                self.assertEqual(p["point_and_trace"]["raw_point"]["status"], "mismatch")
                modes = p["volume"]["rows"]
                self.assertEqual(len(modes), 2 * (p["degree"] + 1) ** 2)
                self.assertEqual(sum(row["raw_vs_weak"]["status"] != "pass" for row in modes), failures)
                self.assertTrue(all(row["overintegrated_vs_rational"]["status"] == "pass" for row in modes))
        wrong_node = ledger["pins"][1]["volume"]["y_quadratic_tangent_wrong_node"]
        self.assertEqual(wrong_node["status"], "pass")
        self.assertEqual(wrong_node["tests"], 303)


if __name__ == "__main__":
    unittest.main()
