"""Test the bounded wave compiler without any withheld specification."""

from fractions import Fraction as Q
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

import compile_waves as cli
import linear_wave as wave
import linear_wave_c as emit
import linear_wave_contract as contract


# Two artificial, noncommuting axes with a signed pair, singleton and stationary mode.
X = ((0, -1, 0, 0), (-1, 0, 0, 0), (0, 0, 1, 0), (0, 0, 0, 0))
Y = ((0, 0, 1, 0), (0, -1, 0, 0), (1, 0, 0, 0), (0, 0, 0, 0))
MATRIX = json.dumps({"version": 1, "matrices": [X, Y]})
ONE = '{"version":1,"matrices":[[["-2/2"]]]}'
MIX = '{"version":1,"matrices":[[[1,0],[0,1]]]}'
WORK = wave.ROOT.parents[1] / "work"


def temporary():
    return tempfile.TemporaryDirectory(dir=WORK if WORK.is_dir() else None)


def matrix_vector(rows, vector):
    return tuple(sum(a*b for a, b in zip(row, vector, strict=True)) for row in rows)


def evaluated(stage, *fields):
    inputs = {f"{name}_{i}": q for name, field in fields for i, q in enumerate(field)}
    return wave.evaluate(stage, inputs)


class Matrices(unittest.TestCase):
    def test_parse_exact_and_reject_outside_contract(self):
        spec = wave.parse_spec(ONE)
        self.assertEqual((spec.dimensions, spec.components, spec.matrices), (1, 1, (((Q(-1),),),)))
        for invalid in (
            '{"version":1,"version":1,"matrices":[[[1]]]}',
            '{"version":true,"matrices":[[[1]]]}',
            '{"version":1,"equation":"special_case","matrices":[[[1]]]}',
            '{"version":1,"matrices":[]}',
            '{"version":1,"matrices":[[[1]],[[1]],[[1]]]}',
            '{"version":1,"matrices":[[[1,0],[0]]]}',
            '{"version":1,"matrices":[[[1]],[[1,0],[0,1]]]}',
            '{"version":1,"matrices":[[[1.0]]]}',
            '{"version":1,"matrices":[[[NaN]]]}',
            '{"version":1,"matrices":[[[false]]]}',
            '{"version":1,"matrices":[[["1/2"]]]}',
            '{"version":1,"matrices":[[["+1/0"]]]}',
            '{"version":1,"matrices":[[[0,1],[0,0]]]}',
            '{"version":1,"matrices":[[[1,1],[1,0]]]}',
            json.dumps({"version": 1, "matrices": [[[0] * 7] * 7]}),
        ):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                wave.parse_spec(invalid)

    def test_basis_signed_waves_and_signed_sum(self):
        graph = wave.synthesize(wave.parse_spec(MATRIX))
        axis = graph.axes[0]
        self.assertEqual(axis.blocks, (wave.Block(0, 1, -1), wave.Block(2, None, 1), wave.Block(3, None, 0)))
        self.assertEqual(axis.representation.encode[:2], ((Q(1,2), -Q(1,2), 0, 0), (Q(1,2), Q(1,2), 0, 0)))
        self.assertEqual(axis.representation.eigenvalues, (1, -1, 1, 0))
        left, right = (Q(3,4), Q(-1,2), Q(5,8), Q(-1,16)), (Q(-2,3), Q(5,12), Q(11,8), Q(7,8))
        delta = tuple(b-a for a, b in zip(left,right,strict=True))
        for axis in graph.axes:
            rep = axis.representation
            got = evaluated(axis.stage("waves"), ("left", left), ("right", right))
            minus, plus = matrix_vector(rep.negative, delta), matrix_vector(rep.positive, delta)
            internal = evaluated(axis.stage("internal"), ("lo", left), ("hi", right))
            for i, flow in enumerate(matrix_vector(axis.matrix, delta)):
                self.assertEqual(got[f"minus_{i}"], -minus[i])
                self.assertEqual(got[f"plus_{i}"], plus[i])
                self.assertEqual(got[f"minus_{i}"] + got[f"plus_{i}"], flow)
                self.assertEqual(internal[f"internal_{i}"], flow)

    def test_sharing_and_executed_order_mutations(self):
        g = wave.synthesize(wave.parse_spec(MATRIX))
        self.assertEqual(g.canonical_bytes(), wave.synthesize(wave.parse_spec(MATRIX)).canonical_bytes())
        self.assertEqual(g.selected, "ordered_sharing")
        self.assertLess(g.candidates[1].cost, g.candidates[0].cost)
        for mutation in ("sign", "direction", "internal", "left_right", "order"):
            m = wave.mutate_graph(g, mutation)
            with self.subTest(mutation=mutation), self.assertRaisesRegex(ValueError, "operation order"):
                emit.render(m)
            with self.assertRaisesRegex(ValueError, "operation order"):
                m.canonical_bytes()
            self.assertNotEqual(emit.render(m, allow_mutation=True), emit.render(g))

        diagonal = wave.synthesize(wave.parse_spec(MIX))
        rotated = wave.mutate_graph(diagonal, "mixed")
        sample = (("before", (0, 0)), ("center", (1, 1)), ("after", (2, 0)))
        a = evaluated(diagonal.axes[0].stage("reconstruct"), *sample)
        b = evaluated(rotated.axes[0].stage("reconstruct"), *sample)
        self.assertEqual((a["lo_0"], a["lo_1"], a["hi_0"], a["hi_1"]), (Q(1,2), 1, Q(3,2), 1))
        self.assertEqual((b["lo_0"], b["lo_1"], b["hi_0"], b["hi_1"]), (1, 1, 1, 1))
        self.assertEqual(rotated.axes[0].stage("waves"), diagonal.axes[0].stage("waves"))
        with self.assertRaisesRegex(ValueError, "operation order"):
            rotated.canonical_bytes()

    def test_order_control_changes_a_rounded_directional_sum(self):
        # The right-associated sum loses the unit at the magnitude of 2**54.
        a, b, c = 2.0**54, -2.0**54, 1.0
        self.assertEqual((a + b) + c, 1.0)
        self.assertEqual(a + (b + c), 0.0)
        graph = wave.synthesize(wave.parse_spec(ONE))
        correct = graph.stage("directional")
        altered = wave.mutate_graph(graph, "order").stage("directional")
        self.assertNotEqual(wave._trees(correct), wave._trees(altered))
        data = dict(incoming_0=a, internal_0=b, outgoing_0=c)
        self.assertEqual(wave.evaluate(correct, data), wave.evaluate(altered, data))


class CompilerCLI(unittest.TestCase):
    def call(self, *args, status=0):
        result = subprocess.run([sys.executable, "-B", str(wave.ROOT / "tools/compile_waves.py"), *map(str, args)],
                                capture_output=True, text=True, timeout=90)
        self.assertEqual(result.returncode, status, result.stderr)

    def test_all_four_archival_presets(self):
        with temporary() as folder:
            for kind in cli.PRESETS:
                out = Path(folder) / kind
                self.call("--preset", kind, "--output", out)
                manifest = json.loads((out / "manifest.json").read_bytes())
                self.assertFalse(manifest["generalization"])
                self.assertEqual(manifest["preset"], kind)
                records = manifest["archived_byte_checks"]
                self.assertEqual(len(records), 2)
                for name, record in records.items():
                    self.assertEqual((out / name).read_bytes(), (wave.ROOT / record["path"]).read_bytes())

    def test_matrix_reproducibility_invalid_specs_and_existing_output(self):
        with temporary() as folder:
            src = Path(folder) / "matrix.json"
            src.write_text(MATRIX)
            a, b = Path(folder) / "a", Path(folder) / "b"
            self.call("--spec", src, "--output", a, "--emit-only")
            self.call("--spec", src, "--output", b, "--emit-only")
            manifest = json.loads((a / "manifest.json").read_bytes())
            self.assertFalse(manifest["proof"]["checked"])
            self.assertEqual(manifest["backend"], "signed-partial-permutation-waves")
            self.assertTrue(manifest["native"]["dispatch"]["checked"])
            self.assertEqual(set(manifest["native"]["dispatch"]["axis_calls"]), {"x", "y"})
            for path in ("CourantKernel/Minmod.lean", "CourantKernel/BurgersLine.lean",
                         "CourantKernel/Lanyon/LinearAdvection1D.lean", "Tests/R40Signatures.lean",
                         "tools/check_axiom_manifest.py"):
                self.assertIn(path, manifest["source_sha256"])
            self.assertEqual(manifest["source_sha256"]["tools/linear_wave.py"],
                             hashlib.sha256((wave.ROOT / "tools/linear_wave.py").read_bytes()).hexdigest())
            for name, digest in manifest["artifacts_sha256"].items():
                self.assertEqual((a / name).read_bytes(), (b / name).read_bytes())
                self.assertEqual(hashlib.sha256((a / name).read_bytes()).hexdigest(), digest)
            self.assertEqual((a / "manifest.json").read_bytes(), (b / "manifest.json").read_bytes())
            self.call("--spec", src, "--output", a, status=2)
            src.write_text('{"version":1,"matrices":[[[1.1]]]}')
            destination = Path(folder) / "bad"
            self.call("--spec", src, "--output", destination, status=1)
            self.assertFalse(destination.exists())

    @unittest.skipUnless(shutil.which("lake"), "Lake is required for the live per-instance proof")
    def test_live_proof_when_dependencies_are_built(self):
        if not (wave.ROOT / ".lake/build/lib/lean/CourantKernel/MatrixWave.olean").is_file():
            self.skipTest("Build CourantKernel.MatrixWave and CourantKernel.AxiomAudit first")
        with temporary() as folder:
            path = Path(folder) / "matrix.json"
            path.write_text(ONE)
            out = Path(folder) / "singleton"
            self.call("--spec", path, "--output", out)
            proof = json.loads((out / "manifest.json").read_bytes())["proof"]
            self.assertTrue(proof["checked"])
            self.assertEqual(proof["ascriptions_checked"], 19)
            self.assertEqual(len(proof["axioms"]), 19)
            self.assertFalse((out / "CheckedInstance.lean").exists())


_C_CHECK = r"""
#include <assert.h>

static int observer(size_t step, unsigned phase, const double *field, size_t n, void *ctx)
{
    unsigned *calls = ctx;
    assert(n == 24);
    assert(isfinite(field[0]));
    assert(phase == *calls);
    assert(step == (phase == 0 ? 0 : 1));
    ++*calls;
    return phase == 2;
}

int main(void)
{
    double initial[24], output[24], temp[24], second[24];
    for (size_t i = 0; i < 24; ++i) {
        initial[i] = (double)((int)(i % 11) - 5) / 8.0;
        output[i] = 101.0;
    }
    unsigned calls = 0;
    assert(ck_linear_wave_solve(3, 2, 1, 0.125, 0.25, initial, output, observer, &calls) ==
           CK_LINEAR_WAVE_ABORT);
    assert(calls == 3);
    for (size_t i = 0; i < 24; ++i) {
        assert(output[i] == 101.0);
    }
    assert(ck_linear_wave_euler(3, 2, 0.5, 0x1p-1074, initial, output) == CK_LINEAR_WAVE_INVALID);
    assert(ck_linear_wave_euler(3, 2, 0x1.0000000000001p-2, 0.25, initial, output) ==
           CK_LINEAR_WAVE_INVALID);
    assert(ck_linear_wave_euler(SIZE_MAX, 2, 0.0, 0.0, initial, output) == CK_LINEAR_WAVE_INVALID);
    assert(ck_linear_wave_euler(3, 2, 0.125, 0.25, initial, temp) == CK_LINEAR_WAVE_OK);
    assert(ck_linear_wave_euler(3, 2, 0.125, 0.25, temp, second) == CK_LINEAR_WAVE_OK);
    assert(ck_linear_wave_solve(3, 2, 1, 0.125, 0.25, initial, output, NULL, NULL) == CK_LINEAR_WAVE_OK);
    for (size_t i = 0; i < 24; ++i) {
        assert(output[i] == 0.5 * (initial[i] + second[i]));
        if (i % 4 == 3) {
            assert(initial[i] == output[i]);
        }
    }
    for (size_t component = 0; component < 4; ++component) {
        double a = 0.0, b = 0.0;
        for (size_t cell = 0; cell < 24; cell += 4) {
            a += initial[cell + component];
            b += output[cell + component];
        }
        assert(a == b);
    }
    memcpy(temp, initial, sizeof(initial));
    assert(ck_linear_wave_solve(3, 2, 1, 0.125, 0.25, temp, temp, NULL, NULL) == CK_LINEAR_WAVE_OK);
    assert(memcmp(temp, output, sizeof(temp)) == 0);
    assert(ck_linear_wave_solve(1, 1, 3, 0.25, 0.25, initial, output, NULL, NULL) == CK_LINEAR_WAVE_OK);
    assert(memcmp(initial, output, 4 * sizeof(double)) == 0);
    return 0;
}
"""


_C_CAPTURE = r"""
#include <stdio.h>

int main(void)
{
    double initial[24], output[24];
    for (size_t i = 0; i < 24; ++i) {
        initial[i] = (double)((int)((i * i + i * 3 + 7) % 31) - 15) / 16.0;
    }
    if (ck_linear_wave_solve(3, 2, 2, 0.125, 0.25, initial, output, NULL, NULL) != CK_LINEAR_WAVE_OK) {
        return 1;
    }
    for (size_t i = 0; i < 24; ++i) {
        printf("%a\n", output[i]);
    }
    return 0;
}
"""


@unittest.skipUnless(shutil.which("clang"), "Clang required for native source tests")
class Native(unittest.TestCase):
    def test_strict_build_and_run(self):
        g = wave.synthesize(wave.parse_spec(MATRIX))
        with temporary() as folder:
            src, exe = Path(folder) / "main.c", Path(folder) / "test"
            src.write_text(emit.render(g) + _C_CHECK)
            sanitize = ("-fsanitize=address,undefined",) if os.environ.get("CK_WAVE_SANITIZERS") == "1" else ()
            subprocess.run(["clang", *emit.FLAGS, "-Wall", "-Wextra", "-Wpedantic", "-Werror", *sanitize,
                            str(src), "-lm", "-o", str(exe)], check=True)
            subprocess.run([str(exe)], check=True)

    def test_executed_dispatch_mutations(self):
        graph = wave.synthesize(wave.parse_spec(MATRIX))
        source = emit.render(graph)
        self.assertTrue(contract.check_dispatch(source, 2)["checked"])
        mutations = (
            ("lw_waves_x(hi + cell, lo + after, minus + cell, plus + cell);",
             "lw_waves_x(hi + cell, lo + after, plus + cell, minus + cell);"),
            ("lw_axis_y(nx, ny, in, change_y, lo, hi, minus, plus);",
             "lw_axis_x(nx, ny, in, change_y, lo, hi, minus, plus);"),
            ("status = lw_run_euler(nx, ny, values, sx, sy, first, second, space);",
             "status = lw_run_euler(nx, ny, values, sx, sy, state, second, space);"),
        )
        with temporary() as folder:
            src, exe = Path(folder) / "main.c", Path(folder) / "test"

            def capture(text):
                src.write_text(text + _C_CAPTURE)
                subprocess.run(["clang", *emit.FLAGS, str(src), "-lm", "-o", str(exe)], check=True)
                return subprocess.check_output([str(exe)])

            expected = capture(source)
            self.assertEqual(len(expected.splitlines()), 24)
            for old, new in mutations:
                self.assertEqual(source.count(old), 1)
                mutated = source.replace(old, new)
                with self.subTest(old=old):
                    with self.assertRaises(ValueError):
                        contract.check_dispatch(mutated, 2)
                    self.assertNotEqual(capture(mutated), expected)


if __name__ == "__main__":
    unittest.main()
