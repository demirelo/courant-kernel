"""Check the generated AD3 build and bitwise equivalence to the frozen solver."""

import ctypes as ct
import json
import platform
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from tools import ad3, fuse_ad3


class Row(ct.Structure):
    _fields_ = [("center", ct.c_double)] + [(key, ct.c_double * 3) for key in ("minus", "plus", "cross")]


CFG = ct.POINTER(ad3.Config)
STATS = ct.POINTER(ad3.Stats)
PTR = ad3.PTR
ROW_BUILDER = ct.CFUNCTYPE(ct.c_int, CFG, ct.POINTER(Row), ct.c_void_p)
RHS = ct.CFUNCTYPE(None, CFG, PTR, PTR, ct.c_void_p)


def pointer(array):
    return array.ctypes.data_as(PTR)


def stats_tuple(stats):
    return tuple(getattr(stats, name) for name, _ in ad3.Stats._fields_)


def make_cfg(field, mask, steps):
    tensor = list(ad3.DEFAULT_D)
    for bit, (i, j) in enumerate(((1, 3), (2, 6), (5, 7))):
        if not (mask & (1 << bit)):
            tensor[i] = tensor[j] = 0
    return ad3.make_config(field, steps, None, ad3.DEFAULT_A, tensor)


class GeneratorTests(unittest.TestCase):
    def test_reproducible_and_fail_closed(self):
        command = [sys.executable, str(ad3.ROOT / "tools" / "fuse_ad3.py")]
        with tempfile.TemporaryDirectory() as scratch:
            output = Path(scratch) / "ck_ad3_fused.c"
            subprocess.run([*command, "--output", output], check=True, capture_output=True)
            self.assertEqual(output.read_text(), fuse_ad3.render())
            subprocess.run([*command, "--check", output], check=True, capture_output=True)
            self.assertNotEqual(subprocess.run([*command, "--output", output], capture_output=True).returncode, 0)
            output.write_text(fuse_ad3.render() + "\n")
            self.assertNotEqual(subprocess.run([*command, "--check", output], capture_output=True).returncode, 0)
            with patch.object(fuse_ad3, "SOURCE", output), self.assertRaisesRegex(ValueError, "digest mismatch"):
                fuse_ad3.render()


class SolverTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        scratch = tempfile.TemporaryDirectory()
        cls.addClassCleanup(scratch.cleanup)
        folder = Path(scratch.name)
        generated = folder / "ck_ad3_fused.c"
        generated.write_text(fuse_ad3.render(), encoding="utf-8")
        cls.libraries = []
        solver = ad3.ROOT / "solver"
        target = ["-mcpu=apple-m4"] if platform.system() == "Darwin" and platform.machine() == "arm64" else []
        for source in (solver / "ck_ad3.c", generated):
            binary = folder / (source.stem + ".so")
            subprocess.run([
                "cc", *ad3.FLAGS, *target, "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-I", str(solver),
                str(source), str(solver / "ck_ad3_fourier.c"), "-lm", "-o", str(binary),
            ], check=True)
            lib = ct.CDLL(str(binary))
            lib.ck_ad3_solve.argtypes = [CFG, ct.c_int, PTR, PTR, STATS]
            lib.ck_ad3_solve.restype = ct.c_int
            lib.ck_ad3_solve_repeated_with.argtypes = [CFG, PTR, PTR, STATS, RHS, ct.c_void_p]
            lib.ck_ad3_solve_repeated_with.restype = ct.c_int
            lib.ck_ad3_solve_repeated_row_with.argtypes = [CFG, PTR, PTR, STATS, ROW_BUILDER, ct.c_void_p]
            lib.ck_ad3_solve_repeated_row_with.restype = ct.c_int
            cls.libraries.append(lib)

    def compare(self, field, cfg, policy, expected_code=0, alias=None):
        outcomes = []
        for lib in self.libraries:
            stats = ad3.Stats()
            work = np.empty(field.size + 1)
            out = np.full_like(field, 637)
            if alias is None:
                q = field.copy()
            elif alias == 0:
                q = out = field.copy()
            elif alias == 1:
                q, out = work[:-1], work[1:]
                q[:] = field.ravel()
            else:
                q, out = work[1:], work[:-1]
                q[:] = field.ravel()
            before = q.tobytes(), out.tobytes()
            status = lib.ck_ad3_solve(ct.byref(cfg), ad3.POLICIES[policy], pointer(q), pointer(out), ct.byref(stats))
            self.assertEqual(status, expected_code)
            if status:
                self.assertEqual((q.tobytes(), out.tobytes()), before)
            elif alias is None:
                self.assertEqual(q.tobytes(), before[0])
            outcomes.append((out.tobytes(), stats_tuple(stats)))
        self.assertEqual(*outcomes)

    def test_direct_masks_and_seams(self):
        rng = np.random.default_rng(92563)
        for n in (4, 5, 8, 16, 32):
            random = rng.uniform(-1, 1, (n, n, n))
            random[0, 0, 0] = -0.0
            impulse = np.zeros_like(random)
            impulse[0, -1, -1] = -0.25
            for mask in range(8):
                for field, steps in ((impulse, 1), (random, 11)):
                    with self.subTest(n=n, mask=mask, steps=steps):
                        self.compare(field, make_cfg(field, mask, steps), "direct")

    def test_other_routes_limits_and_aliases(self):
        field = ad3.demo(8)
        for policy in ("direct", "fft", "auto"):
            for steps in (3, 64):
                for alias in (None, 0, 1, -1):
                    self.compare(field, make_cfg(field, 7, steps), policy, alias=alias)
            large = field.copy()
            large[-1, -1, -1] = np.finfo(np.float64).max
            self.compare(large, make_cfg(large, 7, 3), policy, expected_code=7)
        field = ad3.demo(5)
        cfg = make_cfg(field, 3, 3)
        self.compare(field, cfg, "auto")
        self.compare(field, cfg, "fft", expected_code=5)
        cfg.dt = 100
        self.compare(field, cfg, "direct", expected_code=4)
        cfg.dt = -1
        self.compare(field, cfg, "direct", expected_code=1)

    def test_alternate_callbacks(self):
        for mask in range(8):
            field = ad3.demo(5)
            cfg = make_cfg(field, mask, 5)
            callback_results = []
            for lib in self.libraries:
                counts = [0, 0]

                @ROW_BUILDER
                def row_builder(config, result, _context):
                    counts[0] += 1
                    conf, row = config.contents, result.contents
                    factor = conf.dt * conf.n
                    for i, (j, k) in enumerate(((1, 3), (2, 6), (5, 7))):
                        diff = factor * conf.D[4 * i] * conf.n
                        adv = 0.5 * factor * conf.a[i]
                        row.center -= 2 * diff
                        row.minus[i], row.plus[i] = diff + adv, diff - adv
                        row.cross[i] = 0.25 * factor * conf.n * (conf.D[j] + conf.D[k])
                    return 0

                @RHS
                def apply_delta(config, source, delta, _context):
                    counts[1] += 1
                    shape = (config.contents.n ** 3,)
                    data = np.ctypeslib.as_array(source, shape)
                    np.ctypeslib.as_array(delta, shape)[:] = 0.1 * (np.roll(data, 1) - data)

                outcomes = []
                for fn, callback in ((lib.ck_ad3_solve_repeated_with, apply_delta),
                                      (lib.ck_ad3_solve_repeated_row_with, row_builder)):
                    out, stats = np.empty_like(field), ad3.Stats()
                    self.assertEqual(fn(ct.byref(cfg), pointer(field), pointer(out), ct.byref(stats), callback, None), 0)
                    self.assertEqual(stats.rhs_evaluations, 15)
                    outcomes.append((out.tobytes(), stats_tuple(stats)))
                self.assertEqual(counts, [1, 15])
                callback_results.append(outcomes)
            self.assertEqual(*callback_results)

    def test_cli_opt_in(self):
        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch) / "field.npy"
            result = subprocess.run([
                sys.executable, str(ad3.ROOT / "tools" / "ad3.py"), "--demo", "8", "--steps", "4", "--policy",
                "direct", "--fused", "--verify", "--out", path,
            ], check=True, capture_output=True, text=True)
            self.assertEqual(json.loads(result.stdout)["method"], "direct")
            self.assertTrue(json.loads(result.stdout)["fused_direct_build"])
            field = ad3.demo(8)
            out, _ = ad3.solve(self.libraries[0], field, make_cfg(field, 7, 4), "direct")
            self.assertEqual(out.tobytes(), np.load(path, allow_pickle=False).tobytes())


if __name__ == "__main__":
    unittest.main()
