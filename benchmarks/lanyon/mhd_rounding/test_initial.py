"""Check strict midpoint bounds, both formulas, and the rounded initial field."""

import hashlib
import json
import math
import sys
import unittest
from unittest.mock import patch

from flint import arb, ctx, fmpq
import numpy as np

import initial


class InitialTests(unittest.TestCase):
    def test_exact_midpoints_reject_ties_and_one_ulp_change(self):
        with ctx.workprec(initial.PRECISION):
            # At one, the widths of the two neighboring gaps differ.
            lower = arb(1) - arb(fmpq(1, 2**54))
            upper = arb(1) + arb(fmpq(1, 2**53))
            for midpoint, neighbor in ((lower, math.nextafter(1.0, -math.inf)),
                                       (upper, math.nextafter(1.0, math.inf))):
                self.assertFalse(initial.in_rounding_cell(midpoint, 1.0))
                self.assertFalse(initial.in_rounding_cell(midpoint, neighbor))
                with self.assertRaisesRegex(ValueError, "No strict binary64 rounding cell"):
                    initial.round_enclosure(midpoint)
            epsilon = arb(fmpq(1, 2**120))
            self.assertTrue(initial.in_rounding_cell(lower + epsilon, 1.0))
            self.assertTrue(initial.in_rounding_cell(upper - epsilon, 1.0))
            pi = arb.pi()
            candidate = initial.round_enclosure(pi)
            for direction in (-math.inf, math.inf):
                self.assertFalse(initial.in_rounding_cell(pi, math.nextafter(candidate, direction)))

    def test_wide_interval_zero_subnormal_and_finite_limit(self):
        with ctx.workprec(initial.PRECISION):
            wide = arb(1.0).union(arb(math.nextafter(1.0, math.inf)))
            with self.assertRaisesRegex(ValueError, "No strict binary64 rounding cell"):
                initial.round_enclosure(wide)
            self.assertEqual(initial.round_enclosure(arb(0)).hex(), "0x0.0p+0")
            self.assertFalse(initial.in_rounding_cell(arb(0), -0.0))
            tiny = math.ulp(0.0)
            self.assertEqual(initial.round_enclosure(arb(tiny)), tiny)
            self.assertEqual(initial.round_enclosure(-arb(tiny)/4).hex(), "-0x0.0p+0")
            self.assertEqual(initial.round_enclosure(arb(sys.float_info.max)), sys.float_info.max)

    def test_independent_frequency_and_all_index_factors(self):
        with ctx.workprec(initial.PRECISION):
            for n in (7, 128):
                for k in (1, 2):
                    primary = initial._center_factors(n, k)
                    independent = initial._endpoint_factors(n, k)
                    initial._check_factors(primary, independent)
                    corrupted_square = independent[1].copy()
                    corrupted_square[-1] += arb(1)
                    with self.assertRaisesRegex(ValueError, f"index {n-1}"):
                        initial._check_factors(primary, (independent[0], corrupted_square))
                with self.assertRaisesRegex(ValueError, "Center and endpoint factors"):
                    initial._check_factors(initial._center_factors(n, 2), initial._endpoint_factors(n, 1))

    def test_every_output_component_and_json_evidence(self):
        for n in (7, 128):
            with self.subTest(n=n):
                q, evidence = initial.initial_state(n)
                self.assertEqual(q.shape, (n, n, 9))
                self.assertEqual(q.dtype, np.float64)
                self.assertTrue(q.flags.c_contiguous)
                self.assertEqual(hashlib.sha256(q.tobytes()).hexdigest(), evidence["state_sha256"])
                self.assertEqual(evidence["enclosure_checks"], 9*n*n)
                self.assertEqual(evidence["strict_midpoint_checks"] + evidence["exact_zero_checks"], 9*n*n)
                self.assertEqual(evidence["factor_checks"], 8*n)
                self.assertEqual(evidence["witness_component_checks"], 9*min(256, n*n))
                self.assertEqual(evidence["exact_zero_checks"], int(np.count_nonzero(q == 0)))
                self.assertFalse(np.signbit(q[:, :, [initial.MZ, initial.BZ, initial.PSI]]).any())
                self.assertGreater(evidence["min_pressure"], 0)
                self.assertGreater(evidence["min_density"], 0)
                self.assertEqual(evidence["half_turn_max"], 0)
                np.testing.assert_array_equal(q, q[::-1, ::-1] * initial.HALF_TURN)
                json.dumps(evidence, allow_nan=False)

    def test_full_cell_alternative_rejects_changed_energy(self):
        original = initial._witness_components

        def wrong_witness(*args):
            fields = list(original(*args))
            q = float(fields[initial.ENERGY].mid())
            fields[initial.ENERGY] = arb(math.nextafter(q, math.inf))
            return fields

        with patch.object(initial, "_witness_components", new=wrong_witness):
            with self.assertRaisesRegex(ValueError, "Full-cell witness disagrees"):
                initial.initial_state(4)


if __name__ == "__main__":
    unittest.main()
