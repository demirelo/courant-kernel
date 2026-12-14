"""Behavior, layout and end-to-end proof checks for the certificate tool."""

import json
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

from examples.fit import fit
from tools import certify as c

EXAMPLES = c.ROOT / "examples"


def example(name):
    return (EXAMPLES / (name + ".json")).read_bytes()


def simple(weight=1):
    return {"shape": [1], "input": [7], "layers": [
        {"activation": "identity", "taps": [{"weight": weight, "offset": [0]}]}]}


class CertificateTests(unittest.TestCase):
    def test_invalid_weight(self):
        for x in (-1, True, 1.0, "1/0", "1.0", "1/3", "9007199254740993/9007199254740992",
                  "9007199254740991/9007199254740992", "1; #eval 1", "NaN"):
            with self.subTest(weight=x), self.assertRaises(ValueError):
                c.read_spec(json.dumps(simple(x)))
        bad = simple(2)
        bad["layers"][0]["taps"].append({"weight": -1, "offset": [0]})
        with self.assertRaisesRegex(ValueError, "negative"):
            c.read_spec(json.dumps(bad))

    def test_invalid_structure(self):
        for edit in ({"shape": []}, {"shape": [False]}, {"shape": [0]},
                     {"shape": [1, 1]}, {"input": []}, {"layers": []}, {"typo": 1}):
            with self.subTest(edit=edit), self.assertRaises(ValueError):
                c.read_spec(json.dumps({**simple(), **edit}))
        with self.assertRaisesRegex(ValueError, "duplicate"):
            c.read_spec('{"shape":[1],"shape":[2]}')

    def test_cfl_and_physical_direction(self):
        for shape in ([3, 5], [3, 4, 5]):
            spec = {"shape": shape, "courant": [0] * len(shape)}
            spec["courant"][0] = -1
            _, layers, _ = c.read_spec(json.dumps(spec))
            self.assertEqual(layers[0][0][1][1][0], 1)
            spec["courant"][1] = "1/9007199254740992"
            with self.assertRaisesRegex(ValueError, "CFL"):
                c.read_spec(json.dumps(spec))

    def test_no_implicit_quantization(self):
        with self.assertRaisesRegex(ValueError, "exactly representable"):
            c.bits(Fraction(1, 3))
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            c.fraction(0x7ff0000000000000)
        with self.assertRaisesRegex(ValueError, "requires an input"):
            c.run_c(*c.read_spec('{"shape":[2],"layers":[{"activation":"identity","taps":'
                                 '[{"weight":1,"offset":[0]}]}]}'))

    def test_fit_and_relu_mass_boundary(self):
        raw = example("learned")
        self.assertEqual(c.parse(raw), fit())
        args = c.read_spec(raw)
        result = c.simulate(*args)
        self.assertEqual(list(map(str, result)), ["65/32", "33/32", "21/16", "37/16"])
        self.assertNotEqual(sum(result), sum(args[-1]))
        self.assertEqual(json.loads(c.artifacts(raw)["report.json"])["mass"], "nonnegative inputs")

    def test_periodic_direction_and_duplicate_neighbors(self):
        s = c.parse(example("transport"))
        before = c.simulate(*c.read_spec(json.dumps(s)))
        s["courant"][0] = "-1/4"
        after = c.simulate(*c.read_spec(json.dumps(s)))
        self.assertNotEqual(before[0], after[0])
        self.assertEqual(sum(before), sum(after))
        diff = c.simulate(*c.read_spec(example("diffusion")))
        self.assertEqual((diff[0], diff[12], sum(diff)), (2, 2, 8))

    def test_c_layout_and_error(self):
        for name in ("transport", "transport3d", "diffusion"):
            with self.subTest(name=name):
                args = c.read_spec(example(name))
                rows = c.traces(c.run_c(*args), *args)[0][0]
                exact = c.simulate(*args)
                actual = [c.fraction(row[-1][3]) for row in rows]
                if name == "transport":
                    self.assertGreater(max(abs(x-y) for x, y in zip(actual, exact)), 0)
                else:
                    self.assertEqual(exact, actual)

    def test_tamper(self):
        raw = example("transport")
        args = c.read_spec(raw)
        trace = c.run_c(*args)
        with self.assertRaisesRegex(ValueError, "length"):
            c.traces(trace[:-70], *args)
        with self.assertRaisesRegex(ValueError, "operand"):
            c.traces(trace.replace(b"3fe0000000000000", b"3fd0000000000000", 1), *args)
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            files = c.artifacts(raw, trace, build=b"{}")
            for name, data in files.items():
                (folder / name).write_bytes(data)
            for name in files:
                with self.subTest(name=name), self.assertRaises(ValueError):
                    (folder / name).write_bytes(files[name] + b" ")
                    c.verify(folder)
                (folder / name).write_bytes(files[name])

    def test_lean_rejects_changed_product_bit(self):
        raw = json.dumps(simple()).encode()
        fields = c.run_c(*c.read_spec(raw)).decode().split()
        fields[2] = f"{int(fields[2], 16) ^ 1:016x}"
        # Rebuild every digest. The Lean proof must still fail.
        bad = c.artifacts(raw, (" ".join(fields) + "\n").encode())
        with tempfile.TemporaryDirectory() as tmp:
            file = Path(tmp) / "Bad.lean"
            file.write_bytes(bad["Certificate.lean"])
            p = subprocess.run(["lake", "env", "lean", "-E", "warning", str(file)],
                               cwd=c.ROOT, capture_output=True, text=True)
            self.assertNotEqual(p.returncode, 0)
            self.assertIn("check 0 row0_0 = true", p.stdout + p.stderr)

    def test_end_to_end(self):
        with tempfile.TemporaryDirectory() as tmp:
            for name in ("transport", "transport3d", "learned", "diffusion"):
                with self.subTest(name=name):
                    folder = Path(tmp) / name
                    args = [sys.executable, "tools/certify.py", str(EXAMPLES / (name + ".json")),
                            "--out", str(folder)]
                    if name != "diffusion":
                        args.append("--binary64")
                    subprocess.run(args, check=True, cwd=c.ROOT)
                    if name in ("transport", "learned"):
                        c.verify(folder)


if __name__ == "__main__":
    unittest.main()
