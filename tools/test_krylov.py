"""Independent exact small-grid oracle and evidence mutation tests."""
import contextlib
from fractions import Fraction as F
import io
import json
import unittest

import numpy as np

from benchmarks.krylov import check as trial
from tools.verify_krylov import check, enclose


class ExactRows(unittest.TestCase):
    def test_signed_variable(self):
        rng = np.random.default_rng(2073)
        n = 4
        rows = rng.random((n, n, 5)) * .4
        initial = rng.normal(size=(n, n))
        state = [[F(x) for x in row] for row in initial]
        for steps in range(6):
            if steps:
                state = [[sum(F(w) * state[(y+dy)%n][(x+dx)%n]
                              for w, (dy, dx) in zip(rows[y, x],
                                  [(0,0), (0,1), (0,-1), (1,0), (-1,0)]))
                          for x in range(n)] for y in range(n)]
            out = np.array(state, dtype=float)
            out[1, 2] += .0001
            true_error = max(abs(state[y][x] - F(out[y, x])) for y, x in np.ndindex(out.shape))
            bound = enclose(rows, initial, out, steps)
            self.assertGreaterEqual(bound, true_error)
            self.assertLess(bound - true_error, F(1, 10**20))
            with self.assertRaises(ValueError):
                check(rows, initial, out, steps, ".00001")

    def test_shifts_and_subnormal(self):
        initial = np.arange(9.).reshape(3, 3)
        initial[0, 0] = -np.nextafter(0., 1.)
        for i, shift in enumerate([(0,0), (0,-1), (0,1), (-1,0), (1,0)]):
            rows = np.zeros((3, 3, 5))
            rows[:, :, i] = 1
            goal = np.roll(initial, shift, (0,1))
            self.assertEqual(check(rows, initial, goal, 1, "0"), 0)

    def test_reject_bad_input(self):
        field = np.ones((3, 3))
        rows = np.zeros((3, 3, 5))
        for bad in (-.5, np.nan, np.inf):
            rows[1, 1, 3] = bad
            with self.assertRaises(ValueError):
                enclose(rows, field, field, 1)
        for steps in (-1, .5, True):
            with self.assertRaises(ValueError):
                enclose(np.zeros_like(rows), field, field, steps)
        with self.assertRaises(ValueError):
            enclose(np.zeros_like(rows), field, field.astype('f'), 1)

    def test_trial_mutations(self):
        for key, value in (("fallback",1), ("gap",.002), ("ns",0), ("solve",-1),
                           ("degree",0), ("drift",.01), ("rho",0), ("maximum",np.inf)):
            d = json.loads((trial.run.HERE / "results.json").read_text())
            d["rows"][0]["data"]["fresh"]["ck_krylov"][key] = value
            with self.subTest(key=key), self.assertRaises(ValueError), contextlib.redirect_stdout(io.StringIO()):
                trial.evaluate(d)
