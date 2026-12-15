"""Check the independent replay protocol and execute the generated C mutations."""

from dataclasses import replace
import json
import math
from pathlib import Path
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import matrix_float as replay


SIGNED_SCALAR = b'{"version":1,"matrices":[[[1]]]}'


class InputProtocol(unittest.TestCase):
    def test_independent_matrix_parse(self):
        spec = b'{"version":1,"matrices":[[[0,"-2/2"],[-1,0]],[[1,0],["0.0","0"]]]}'
        self.assertEqual(replay.read_matrices(spec), (((0, -1), (-1, 0)), ((1, 0), (0, 0))))
        invalid = (
            b'{"version":1,"version":1,"matrices":[[[1]]]}',
            b'{"version":true,"matrices":[[[1]]]}',
            b'{"version":1,"matrices":[[[true]]]}',
            b'{"version":1,"matrices":[[[1.0]]]}',
            b'{"version":1,"matrices":[[[NaN]]]}',
            b'{"version":1,"matrices":[[["1/2"]]]}',
            b'{"version":1,"matrices":[[["  1 "]]]}',
            b'{"version":1,"matrices":[[["01/01"]]]}',
            b'{"version":1,"matrices":[[["1e0"]]]}',
            b'{"version":1,"matrices":[[[0,1],[-1,0]]]}',
            b'{"version":1,"matrices":[[[1,1],[1,0]]]}',
            b'{"version":1,"matrices":[[[1]],[[1,0],[0,1]]]}',
            SIGNED_SCALAR + b" " * 16_384,
        )
        for source in invalid:
            with self.subTest(source=source), self.assertRaises(ValueError):
                replay.read_matrices(source)

    def test_binary_protocol_uses_stored_scale_and_state_bits(self):
        case = replay.Case("probe", SIGNED_SCALAR, 2, 1, 1, 0.25, 0.0, (-0.0, 0.5))
        data = case.lean_input()
        self.assertEqual(struct.unpack("<10Q", data), (1, 2, 1, 1, 1, replay.bits(0.25), 0, 1,
                                                         1 << 63, replay.bits(0.5)))
        self.assertEqual(struct.unpack_from("<Q", replace(case, sy=-0.0).lean_input(), 48)[0], 1 << 63)
        for bad in (replace(case, sy=0.125), replace(case, initial=(float("nan"), 0.0)),
                    replace(case, steps=2**24)):
            with self.assertRaises(ValueError):
                bad.lean_input()

    def test_exact_scale_cap_detects_binary64_rounded_sum(self):
        case = next(case for case in replay.synthetic_cases() if case.label == "full-mantissa-unequal")
        self.assertTrue(all(replay.bits(v) & 1 for v in case.initial))
        self.assertNotEqual(case.sx, case.sy)
        self.assertEqual(case.sx.hex(), "0x1.ae147ae147ae1p-3")
        self.assertEqual(case.sy.hex(), "0x1.5c28f5c28f5c3p-3")
        for sx, sy in ((0.5, math.ulp(0.0)), (math.nextafter(0.25, math.inf), 0.25)):
            with self.subTest(sx=sx, sy=sy):
                self.assertEqual(sx + sy, 0.5)
                with self.assertRaisesRegex(ValueError, "scales with sum"):
                    replace(case, sx=sx, sy=sy).lean_input()

    def test_bit_comparison_detects_zero_sign_after_initial_state(self):
        case = replay.Case("probe", SIGNED_SCALAR, 1, 1, 1, 0.25, 0.0, (-0.0,))
        expected = [replay.words((-0.0,)), replay.words((-0.0,)), replay.words((-0.0,)), replay.words((-0.0,))]
        got = [*expected[:3], replay.words((0.0,))]
        result = replay.compare(case, got, expected)
        self.assertEqual(result["initial"]["mismatches"], 0)
        self.assertEqual(result["euler2"]["negative_zero_words"], 1)
        self.assertEqual(result["ssprk2"]["mismatches"], 1)
        self.assertEqual(result["ssprk2"]["first"],
                         {"step": 1, "index": 0, "native_bits": "0000000000000000", "lean_bits": "8000000000000000"})


class LeanInterpreter(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        scratch = TemporaryDirectory(prefix="ck-test-matrix-lean-")
        cls.addClassCleanup(scratch.cleanup)
        cls.scratch = Path(scratch.name)
        cls.binary, _ = replay.build_lean(cls.scratch)

    def test_exact_periodic_pulse_one_step(self):
        case = replay.Case("one-step", SIGNED_SCALAR, 4, 1, 1, 0.25, 0.0, (0.0, 1.0, 0.0, 0.0))
        expected = list(map(replay.words, (
            case.initial,
            (0.0, 0.75, 0.25, 0.0),
            (0.0, 0.5625, 0.40625, 0.03125),
            (0.0, 0.78125, 0.203125, 0.015625),
        )))
        frames, _ = replay.run_lean(self.binary, self.scratch, case)
        self.assertEqual(frames, expected)
        y_case = replace(case, specification=b'{"version":1,"matrices":[[[0]],[[1]]]}',
                         nx=1, ny=4, sx=0.125, sy=0.25)
        frames, _ = replay.run_lean(self.binary, self.scratch, y_case)
        self.assertEqual(frames, expected)

    def test_rejects_unsupported_matrix_trailing_bytes_and_nonfinite_state(self):
        case = replay.Case("reject", SIGNED_SCALAR, 1, 1, 1, 0.25, 0.0, (0.0,))
        valid = case.lean_input()
        invalid_inputs = (
            (valid[:56] + struct.pack("<Q", 2) + valid[64:], "invalid signed matrix entry"),
            (valid + b"\x00", "invalid replay input length"),
            (valid[:-8] + replay.words((float("inf"),)), "nonfinite initial state"),
        )
        for i, (data, message) in enumerate(invalid_inputs):
            with self.subTest(message=message):
                initial = self.scratch / f"bad-{i}.bin"
                trace = self.scratch / f"bad-trace-{i}.bin"
                initial.write_bytes(data)
                run = subprocess.run([self.binary, initial, trace], text=True, capture_output=True, check=False)
                self.assertNotEqual(run.returncode, 0)
                self.assertIn(message, run.stderr)
                self.assertFalse(trace.exists())


class MatrixFloatCLI(unittest.TestCase):
    def run_cli(self, *args):
        return subprocess.run([sys.executable, "-B", replay.ROOT / "tools/matrix_float.py", *args],
                              text=True, capture_output=True, check=False, cwd=replay.ROOT)

    def test_real_suite_runs_each_c_mutation_and_checks_every_phase(self):
        with TemporaryDirectory(prefix="ck-test-matrix-suite-") as temporary:
            report = Path(temporary) / "result.json"
            result = self.run_cli("--suite", "--output", report)
            self.assertEqual(result.returncode, 0, result.stderr)
            data = json.loads(report.read_bytes())
            self.assertTrue(data["passed"])
            self.assertEqual([row["case"] for row in data["cases"]], [case.label for case in replay.synthetic_cases()])
            self.assertEqual({row["mutation"] for row in data["mutations"]}, set(replay.MUTATIONS))
            self.assertGreater(data["stationary_nonzero_words"], 0)
            checks = data["scale_gate"]["checks"]
            self.assertEqual([row["accepted"] for row in checks], [True, True, True, False, False])
            self.assertTrue(all(row["passed"] and row["rounded_sum"] == 0.5 for row in checks))
            for row in data["cases"]:
                self.assertTrue(row["passed"])
                self.assertEqual(row["mismatched_words"], 0)
                self.assertEqual(row["native_trace_sha256"], row["lean_trace_sha256"])
                for phase in replay.PHASES:
                    self.assertEqual(row["phases"][phase]["frames"], 1 if phase == "initial" else row["steps"])
            zero = next(row for row in data["cases"] if row["case"] == "signed-zeros")
            self.assertGreater(zero["phases"]["initial"]["negative_zero_words"], 0)
            self.assertGreater(sum(zero["phases"][phase]["negative_zero_words"] for phase in replay.PHASES[1:]), 0)
            for row in data["mutations"]:
                self.assertTrue(row["passed"])
                self.assertEqual(row["phases"]["euler1"]["first"]["step"], 1)
                self.assertNotEqual(row["native_trace_sha256"], row["lean_trace_sha256"])
            swapped = next(row for row in data["mutations"] if row["mutation"] == "scale_swap")
            self.assertEqual(swapped["native_scale_bits"], swapped["scale_bits"][::-1])

    def test_custom_spec_reads_input_bits_and_rejects_existing_output(self):
        with TemporaryDirectory(prefix="ck-test-matrix-case-") as temporary:
            directory = Path(temporary)
            spec, initial, report = (directory / part for part in ("case.json", "field.bin", "result.json"))
            spec.write_bytes(SIGNED_SCALAR)
            initial.write_bytes(replay.words((-0.0, 0.5)))
            args = ("--spec", spec, "--nx", "2", "--steps", "1", "--initial", initial, "--output", report)
            inexact = self.run_cli(*args, "--scale-x", "1/5")
            self.assertEqual(inexact.returncode, 2)
            self.assertIn("not exactly representable as binary64", inexact.stderr)
            self.assertFalse(report.exists())
            completed = self.run_cli(*args, "--scale-x", "3/16", "--scale-y", "-0")
            self.assertEqual(completed.returncode, 0, completed.stderr)
            row = json.loads(report.read_bytes())["cases"][0]
            self.assertEqual(row["initial_sha256"], replay.sha(initial.read_bytes()))
            self.assertEqual(row["scale_bits"], ["3fc8000000000000", "8000000000000000"])
            before = report.read_bytes()
            self.assertEqual(self.run_cli(*args).returncode, 2)
            self.assertEqual(before, report.read_bytes())


if __name__ == "__main__":
    unittest.main()
