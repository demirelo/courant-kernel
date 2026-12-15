"""Independent physical witnesses for the two signed projection operators."""

import math
import struct
import unittest
from fractions import Fraction as Q

import dyadic as d


class Dyadic(unittest.TestCase):
    def test_projectors(self):
        q = (1, 2, -3, 4, -5, 6)
        for axis in (0, 1, 2):
            p = d.project(axis, 1, q)
            m = d.project(axis, -1, q)
            self.assertEqual(d.sub(p, m), d.flux(axis, q))
            self.assertEqual(d.add(p, m), tuple(v if i % 3 != axis else 0 for i, v in enumerate(q)))
            for mode, w in ((1, p), (-1, m)):
                self.assertEqual(d.project(axis, mode, w), w)
                self.assertEqual(d.project(axis, -mode, w), d.ZERO)

    def test_mixed_basis_changes_limiter(self):
        # First polarization is rising, the second changes direction.
        # A rotation in the equal-speed space changes the limited slopes.
        a, b = (1, 1), (1, -1)
        direct = [d.limit(x, y) for x, y in zip(a, b, strict=True)]

        def mix(v):
            x, y = v
            return x + y, x - y

        limited = [d.limit(x, y) for x, y in zip(mix(a), mix(b), strict=True)]
        decoded = [Q(x, 2) for x in mix(limited)]
        self.assertEqual(direct, [1, 0])
        self.assertEqual(decoded, [0, 0])

    def test_all_output_slots_and_zero_signs(self):
        for axis in (0, 1):
            states = next(s for name, s in d.windows(axis) if name == "mixed")
            values = list(map(float, d.reference(axis, states)))
            for j in range(42):
                alternate = values.copy()
                alternate[j] = math.nextafter(alternate[j], math.inf)
                with self.subTest(axis=axis, j=j), self.assertRaisesRegex(ValueError, "rational result"):
                    d.check(axis, states, struct.pack("=42d", *alternate))
            for i in range(4):
                for j in (axis, axis + 3):
                    alternate = values.copy()
                    alternate[6 * i + j] = -0.0
                    with self.assertRaisesRegex(ValueError, "longitudinal"):
                        d.check(axis, states, struct.pack("=42d", *alternate))

    def test_generated_and_native(self):
        for item in d.audit()["axes"]:
            self.assertEqual(item["entries"], 38808)
            self.assertGreater(item["negative_zeros"], 0)


if __name__ == "__main__":
    unittest.main()
