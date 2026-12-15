"""Check a limit of the 1D Maxwell theorem on a divergence-free 2D example."""

import ctypes as ct
from fractions import Fraction as Q
from pathlib import Path
import struct
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
N = 4
SCALE = Q(1, 8)


def transport(w, speed):
    """Increment from the scalar upwind flux for a characteristic of speed ±1."""
    def flux(j):
        i = (j if speed == 1 else j + 1) % N
        a, b = w[i] - w[i-1], w[(i+1) % N] - w[i]
        slope = min((a, b), key=abs) if a * b > 0 else Q(0)
        return speed * w[i] + slope / 2
    return [SCALE * (flux(j-1) - flux(j)) for j in range(N)]


def stage(q, x_only=False):
    """Reduce fields depending on (x+y) mod 4 to one cyclic index.

    All three arrays hold physical fields. The x and y increments act
    on the same input, once with (Ez, -By) and once with (Ez, Bx).
    """
    e, bx, by = q
    out = [row.copy() for row in q]
    for field, index, sign in ((by, 2, -1), (bx, 1, 1)):
        if index == 1 and x_only:
            continue
        p = transport([u + sign*b for u, b in zip(e, field)], 1)
        m = transport([u - sign*b for u, b in zip(e, field)], -1)
        for i in range(N):
            out[0][i] += (p[i] + m[i]) / 2
            out[index][i] += sign * (p[i] - m[i]) / 2
    return out


def flatten(q, x_only=False):
    e, bx, by = q
    for y in range(N):
        for x in range(N):
            j = x if x_only else (x + y) % N
            yield from (0., 0., float(e[j]), float(bx[j]), float(by[j]), 0.)


def variation(v):
    return sum(abs(x - v[i-1]) for i, x in enumerate(v))


class Info(ct.Structure):
    _fields_ = [("n", ct.c_size_t), ("steps", ct.c_size_t), ("dt", ct.c_double), ("cfl", ct.c_double)]


class MaxwellLine(unittest.TestCase):
    def test_transverse_evolution(self):
        f = list(map(Q, (0, 1, 0, -1)))
        q = [f, [-x for x in f], f]
        # Centered div B cancels for every (x+y) index. Ex and Ey vanish.
        for i in range(N):
            self.assertEqual(sum(b[(i+1) % N] - b[i-1] for b in q[1:]), 0)
        self.assertEqual(variation([u-b for u, b in zip(q[0], q[2])]), 0)
        two = stage(stage(q))
        final = [[(x+y)/2 for x, y in zip(a, b)] for a, b in zip(q, two)]
        plus = [u-b for u, b in zip(final[0], final[2])]
        self.assertEqual(plus, [Q(k, 512) for k in (75, -29, -75, 29)])
        self.assertEqual(variation(plus), Q(75, 128))
        # A field uniform in y isolates the x sweep. A zero Bx keeps div B zero.
        line = [f, [Q(0)] * N, f]
        line_two = stage(stage(line, True), True)
        line_final = [[(x+y)/2 for x, y in zip(a, b)] for a, b in zip(line, line_two)]
        self.assertEqual(line_final[0], line_final[2])
        with tempfile.TemporaryDirectory() as tmp:
            binary = Path(tmp) / "mx.so"
            subprocess.run(["cc", "-std=c11", "-O3", "-ffp-contract=off", "-fno-fast-math", "-shared",
                            "-fPIC", str(ROOT / "solver/mx2.c"), "-lm", "-o", str(binary)], check=True)
            lib = ct.CDLL(str(binary))
            ptr = ct.c_void_p
            lib.ck_mx2_plan_create.argtypes = [ct.c_size_t, ct.c_double, ct.c_double, ct.POINTER(ptr)]
            lib.ck_mx2_plan_info.argtypes = [ptr]
            lib.ck_mx2_plan_info.restype = Info
            lib.ck_mx2_solve.argtypes = [ptr, ptr, ptr]
            lib.ck_mx2_plan_destroy.argtypes = [ptr]
            lib.ck_mx2_plan_destroy.restype = None
            field = ct.c_double * (6*N*N)
            plan, initial, out = ptr(), field(*flatten(q)), field()
            self.assertEqual(lib.ck_mx2_plan_create(N, 1/32, .4, ct.byref(plan)), 0)
            try:
                info = lib.ck_mx2_plan_info(plan)
                self.assertEqual((info.steps, info.dt, info.cfl), (1, 1/32, 1/4))
                self.assertEqual(lib.ck_mx2_solve(plan, initial, out), 0)
                # Compare exact binary64 words modulo the sign of zero.
                for actual, expected in zip(out, flatten(final), strict=True):
                    if actual != 0 or expected != 0:
                        self.assertEqual(struct.pack("d", actual), struct.pack("d", expected))
                line_input = field(*flatten(line, True))
                self.assertEqual(lib.ck_mx2_solve(plan, line_input, out), 0)
                self.assertEqual(list(out), list(flatten(line_final, True)))
                self.assertEqual(list(out[2::6]), list(out[4::6]))
            finally:
                lib.ck_mx2_plan_destroy(plan)


if __name__ == "__main__":
    unittest.main()
