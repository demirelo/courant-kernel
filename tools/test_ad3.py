"""AD3 command-line regression tests."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from tools import ad3


class SolverTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = tempfile.TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        cls.lib = ad3.build(folder.name)

    def configuration(self, field, steps=4):
        return ad3.make_config(field, steps, None, ad3.DEFAULT_A, ad3.DEFAULT_D)

    def cli(self, folder, *args):
        return subprocess.run(
            [sys.executable, str(ad3.ROOT / "tools" / "ad3.py"), *args], cwd=folder,
            capture_output=True, text=True,
        )

    def test_preflight_before_numpy(self):
        # -S removes site packages: these paths must not start NumPy or a C build.
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            target = folder / "existing.npy"
            target.write_bytes(b"keep")
            broken = folder / "broken.npy"
            broken.symlink_to(folder / "absent")
            command = [sys.executable, "-S", str(ad3.ROOT / "tools" / "ad3.py")]
            help_result = subprocess.run(command + ["--help"], capture_output=True, text=True)
            self.assertEqual(help_result.returncode, 0)
            self.assertIn("usage:", help_result.stdout)
            for out, expected in (
                (target, "output already exists"),
                (broken, "output already exists"),
                (folder / "wrong.txt", "use a .npy output path"),
                (folder / "missing" / "data.npy", "output parent is not an existing directory"),
            ):
                result = subprocess.run(
                    command + ["--demo", "4", "--steps", "1", "--out", str(out)],
                    capture_output=True, text=True,
                )
                self.assertEqual(result.returncode, 2, result.stderr)
                self.assertIn(expected, result.stderr)
            self.assertEqual(target.read_bytes(), b"keep")
            self.assertTrue(broken.is_symlink())

    def test_shape_and_dtype(self):
        field = ad3.demo(8)
        cfg = self.configuration(field)
        for invalid in (field[:, :, :7], field.astype(np.float32), field.astype(np.complex128)):
            with self.assertRaises(ValueError):
                self.configuration(invalid)
            with self.assertRaises(ValueError):
                ad3.solve(self.lib, invalid, cfg, "fft")

    def test_reference_and_counts(self):
        field = np.random.default_rng(31).uniform(-1, 1, (8, 8, 8))
        cfg = self.configuration(field, 4)
        reference = ad3.numpy_reference(field, cfg)
        for policy in ("direct", "fft"):
            out, report = ad3.solve(self.lib, field, cfg, policy)
            np.testing.assert_allclose(out, reference, rtol=0, atol=1e-12)
            self.assertEqual(report["method"], policy)
            self.assertEqual(report["reason"], "forced policy")
            self.assertEqual(report["steps"], 4)
            self.assertEqual(report["rhs_evaluations"], 12 if policy == "direct" else 0)
            self.assertEqual(report["forward_ffts"], int(policy == "fft"))
            self.assertEqual(report["inverse_ffts"], int(policy == "fft"))
            self.assertEqual(report["powered_modes"], 512 if policy == "fft" else 0)
            self.assertLessEqual(report["absolute_mass_drift"], 1e-11)

    def test_cli_demo(self):
        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch)
            proc = self.cli(path, "--demo", "8", "--verify", "--out", "demo.npy")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            report = json.loads(proc.stdout)
            self.assertEqual(report["method"], "fft")
            self.assertEqual(report["shape"], [8, 8, 8])
            self.assertEqual(report["steps"], 64)
            self.assertLess(report["verification"]["max_abs_difference"], 1e-12)
            field = ad3.demo(8)
            expected, _ = ad3.solve(self.lib, field, self.configuration(field, 64), "fft")
            np.testing.assert_array_equal(np.load(path / "demo.npy"), expected)
            before = (path / "demo.npy").read_bytes()
            rejected = self.cli(path, "--demo", "8", "--steps", "1", "--out", "demo.npy")
            self.assertNotEqual(rejected.returncode, 0)
            self.assertEqual((path / "demo.npy").read_bytes(), before)

    def test_cli_input(self):
        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch)
            field = ad3.demo(5)
            np.save(path / "input.npy", field)
            proc = self.cli(path, "--input", "input.npy", "--policy", "auto", "--dt", "0.02",
                            "--steps", "3", "--verify", "--a", "0.20", "-0.1", "0.3",
                            "--D", *(str(x) for x in ad3.DEFAULT_D), "--out", "out.npy")
            self.assertEqual(proc.returncode, 0, proc.stderr)
            report = json.loads(proc.stdout)
            self.assertEqual(report["method"], "direct")
            self.assertEqual(report["dt"], 0.02)
            self.assertEqual(report["reason"], "FFT grid ineligible")
            self.assertEqual(report["rhs_evaluations"], 9)
            np.testing.assert_array_equal(np.load(path / "input.npy"), field)

    def test_verification_fails_closed(self):
        field = ad3.demo(8)
        with patch.object(ad3, "numpy_reference", return_value=field + 1), self.assertRaisesRegex(
            ValueError, "verification failed"
        ):
            ad3.verify(field, field, self.configuration(field))
        with tempfile.TemporaryDirectory() as scratch:
            path = Path(scratch)
            rejected = self.cli(path, "--demo", "32", "--steps", "257", "--verify", "--out", "rejected.npy")
            self.assertNotEqual(rejected.returncode, 0)
            self.assertIn("verification requires at most", rejected.stderr)
            self.assertFalse((path / "rejected.npy").exists())
            rejected = self.cli(path, "--demo", "5", "--policy", "fft", "--out", "rejected.npy")
            self.assertNotEqual(rejected.returncode, 0)
            self.assertIn("FFT requires", rejected.stderr)
            self.assertFalse((path / "rejected.npy").exists())


if __name__ == "__main__":
    unittest.main()
