"""Cross-check the C acceptance boundary with unbounded rational arithmetic."""

import ctypes as ct
import math
import random
import struct
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path


class ExactSchedule(unittest.TestCase):
    def test_native_cfl(self):
        # Isolate the predicate to cover grids much larger than available memory.
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / ("predicate.dylib" if sys.platform == "darwin" else "predicate.so")
            header = Path(__file__).resolve().parents[3] / "solver"
            subprocess.run(
                [
                    "clang",
                    "-Isolver",
                    "-I",
                    str(header),
                    "-std=c11",
                    "-O3",
                    "-fno-fast-math",
                    "-ffp-contract=off",
                    "-shared",
                    "-fPIC",
                    "-x",
                    "c",
                    "-",
                    "-o",
                    str(path),
                ],
                input=b'#include "viscous_grids_cfl.h"\nbool allowed(size_t d,size_t n,double dt,double v,double m){return ck_vg_exact_cfl(d,n,dt,v,m);}\n',
                check=True,
            )
            lib = ct.CDLL(str(path))
            allowed = lib.allowed
            allowed.argtypes = [ct.c_size_t] * 2 + [ct.c_double] * 3
            allowed.restype = ct.c_bool
            rng = random.Random(931479)

            def value():
                return struct.unpack("!d", rng.randrange(1, 0x7FF0000000000000).to_bytes(8, "big"))[0]

            tiny, huge = math.ulp(0.0), sys.float_info.max
            sizes = (1, 2, 3, 5, 128, 256, 2**32 - 1, 2**53 + 1, 2**64 - 1)
            for i in range(2400):
                d = 2 + i % 2
                n = rng.choice(sizes)
                v = rng.choice([tiny, 1 / 64, huge, value()])
                m = rng.choice([0, 0.75, tiny, huge, value()])
                rate = d * (2 * Fraction(v) * n * n + 3 * Fraction(m) * n)
                try:
                    near = float(1 / rate)
                except OverflowError:
                    near = huge
                for dt in (0.0, near, math.nextafter(near, 0.0), math.nextafter(near, math.inf), value()):
                    if math.isfinite(dt):
                        self.assertEqual(allowed(d, n, dt, v, m), Fraction(dt) * rate <= 1, (n, dt, v, m))
            # Equality passes. The smallest positive speed must invalidate it,
            # even when a rounded sum would still equal one.
            for n in (1, 2, 128, 256):
                dt = 1 / (4 * n * n)
                self.assertTrue(allowed(2, n, dt, 1.0, 0.0))
                self.assertFalse(allowed(2, n, dt, 1.0, tiny))


if __name__ == "__main__":
    unittest.main()
