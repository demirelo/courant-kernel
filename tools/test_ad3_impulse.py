"""Compare arbitrary dense AD3 fields with a numerical impulse-response oracle."""
from tempfile import TemporaryDirectory
import unittest

import numpy as np

if __package__:
    from . import ad3
else:
    import ad3


def response(n, velocity, diffusion, dt):
    """Construct the spatial operator by differencing a unit impulse.

    The signs of the odd terms follow convolution with the output of the
    stencil on a delta input. No precomputed native weights are used.
    """
    impulse = np.zeros((n, n, n))
    impulse[0, 0, 0] = 1

    def first(field, i):
        axis = 2 - i
        return (np.roll(field, -1, axis) - np.roll(field, 1, axis)) * n / 2

    result = np.zeros_like(impulse)
    for i in range(3):
        result -= velocity[i] * first(impulse, i)
        for j in range(3):
            if i == j:
                term = (np.roll(impulse, -1, 2-i) - 2*impulse + np.roll(impulse, 1, 2-i)) * n**2
            else:
                term = first(first(impulse, i), j)
            result += diffusion[i, j] * term
    z = dt * np.fft.fftn(result)
    return 1 + z + z**2 / 2 + z**3 / 6


class ImpulseTest(unittest.TestCase):
    def test_dense_fields(self):
        rng = np.random.default_rng(54033)
        with TemporaryDirectory() as tmp:
            lib = ad3.build(tmp)
            for n in (8, 16, 32, 64):
                for steps in (1, 3, 7, 19, 70, 64):
                    initial = rng.uniform(-1, 1, (n, n, n))
                    if steps == 64:
                        initial.fill(0)
                        initial[-1, 0, n//2] = 1
                    original = initial.copy()
                    D = np.diag(rng.uniform(.01, .1, 3)) + rng.uniform(-.002, .002, (3, 3))
                    a = rng.uniform(-1, 1, 3)
                    dt = .65 / (4*n*n*np.trace(D) + n*np.sum(abs(a)))
                    cfg = ad3.make_config(initial, steps, dt, a, D.ravel())
                    gain = response(n, a, D, dt)
                    ref = np.fft.ifftn(np.fft.fftn(initial) * gain**steps)
                    self.assertLessEqual(np.max(abs(ref.imag)), 1e-11)
                    for policy in ("auto", "direct", "fft"):
                        with self.subTest(n=n, steps=steps, policy=policy):
                            out, info = ad3.solve(lib, initial, cfg, policy)
                            np.testing.assert_array_equal(initial, original)
                            self.assertLessEqual(np.max(abs(ref.real-out)), 1e-9)
                            self.assertLessEqual(info["absolute_mass_drift"], 1e-11)
                            self.assertEqual(info["steps"], steps)


if __name__ == "__main__":
    unittest.main()
