"""Check exact search, typed graph validation, generation and native bit order."""

import ctypes as ct
from dataclasses import replace
from fractions import Fraction
import itertools
import json
from pathlib import Path
import random
import struct
import subprocess
import tempfile
import unittest
from unittest.mock import patch

import mx_emit_c
import mx_synthesis as mx


ROOT = Path(__file__).resolve().parents[1]
LONGITUDINAL = ((0, 3), (1, 4))


class State(ct.Structure):
    _fields_ = [("v", ct.c_double * 6)]


def load(values):
    return State((ct.c_double * 6)(*values))


def bits(x):
    return struct.pack("<d", x)


def graph_values(stage, values):
    return mx.evaluate(stage, {arg.name: values[arg.field][mx.COMPONENTS.index(arg.component)]
                               for arg in stage.inputs})


class Search(unittest.TestCase):
    def test_basis_and_rank(self):
        graph = mx.synthesize()
        for axis in (*graph.axes, mx.heldout_z()[0]):
            with self.subTest(axis=axis.name):
                self.assertEqual(tuple(c.permutation for c in axis.candidates),
                                 tuple(itertools.permutations(range(6))))
                eligible = [c for c in axis.candidates if c.operation_order]
                rejected = [c for c in axis.candidates if not c.operation_order]
                self.assertEqual(len(eligible), 180)
                self.assertEqual(len(rejected), 540)
                self.assertTrue(all(c.cost == (68, 32, 9) and c.unshared_cost == (336, 48, 10) for c in eligible))
                self.assertTrue(all(c.cost is None and c.unshared_cost is None for c in rejected))
                reverse_first_pair = (4, 1, 2, 3, 0, 5)
                self.assertFalse(next(c for c in axis.candidates if c.permutation == reverse_first_pair).operation_order)
                self.assertEqual(axis.chosen, (0, 1, 2, 3, 4, 5))
                self.assertEqual(axis.sharing, "ordered_cse")
                self.assertEqual(axis.inverse, mx.validate_basis(axis.matrix, axis.basis))
                self.assertEqual(sorted(speed for speed, _ in axis.basis), [-1, -1, 0, 0, 1, 1])
        self.assertEqual(mx.heldout_z()[1], 13)

    def test_projected_wave_controls_and_z_oracles(self):
        for axis in mx.synthesize().axes:
            self.assertEqual(mx.check_projected_waves(axis), 13)
            pm, pz, _ = axis.projectors
            with self.assertRaisesRegex(ValueError, "Signed projectors"):
                mx.check_projected_waves(replace(axis, projectors=(pm, pz, pm)))
        z, _ = mx.heldout_z()
        for name, label in (("reconstruct", "reconstruction"), ("volume", "volume")):
            with self.subTest(partition=name):
                stage = z.stage(name)
                changed = replace(stage, outputs=tuple(replace(out, node="zero") for out in stage.outputs))
                corrupted = replace(z, stages=tuple(changed if item is stage else item for item in z.stages))
                with patch.object(mx, "_synthesize_axis", return_value=corrupted):
                    with self.assertRaisesRegex(ValueError, f"Held-out {label}"):
                        mx.heldout_z()

    def test_wrong_physics_and_mixed_basis_fail(self):
        matrices = mx.physical_matrices()
        with self.assertRaisesRegex(ValueError, "signed Maxwell"):
            mx.synthesize({"x": matrices["y"], "y": matrices["x"]})
        x = matrices["x"]
        wrong = tuple(tuple(-v for v in row) for row in x)
        with self.assertRaisesRegex(ValueError, "signed Maxwell"):
            mx.synthesize({**matrices, "x": wrong})
        with self.assertRaisesRegex(ValueError, "6 by 6"):
            mx.synthesize({**matrices, "x": x[:-1]})
        wrong = tuple((True, *row[1:]) if i == 0 else row for i, row in enumerate(x))
        with self.assertRaisesRegex(ValueError, "Unsupported flux coefficient"):
            mx.synthesize({**matrices, "x": wrong})
        axis = mx.synthesize().axis("x")
        basis = list(axis.basis)
        speed, a = basis[0]
        b = basis[1][1]
        basis[0] = speed, tuple(i + j for i, j in zip(a, b, strict=True))
        with self.assertRaisesRegex(ValueError, "minimum-support"):
            mx.validate_basis(axis.matrix, tuple(basis))

    def test_typed_graph_and_mutations(self):
        graph = mx.synthesize()
        axis, = (a for a in graph.axes if a.name == "x")
        stage = axis.stage("volume")
        node = stage.nodes[-1]
        wrong = tuple(
            replace(stage, nodes=(*stage.nodes[:-1], mutated))
            for mutated in (replace(node, args=(node.name, node.args[1])), replace(node, type="bool"),
                            replace(node, args=("missing", node.args[1])), replace(node, name=stage.nodes[0].name))
        )
        for bad in wrong:
            changed = replace(graph, axes=(replace(axis, stages=(*axis.stages[:-1], bad)), graph.axis("y")))
            with self.assertRaises(ValueError):
                mx_emit_c.render(changed)
        origin = mx_emit_c.render(graph)
        for kind in ("axis", "sign", "pair", "speed", "volume", "projection", "neighbor"):
            with self.subTest(kind=kind):
                mutation = mx.mutate_graph(graph, kind)
                self.assertNotEqual(mutation.canonical_bytes(), graph.canonical_bytes())
                self.assertNotEqual(mx_emit_c.render(mutation), origin)

    def test_archive(self):
        expected = mx.manifest_bytes()
        self.assertEqual(mx.MANIFEST.read_bytes(), expected)
        record = json.loads(expected)
        self.assertEqual(set(record["generated_sha256"]), {"solver/mx_generated.h", "CourantKernel/GeneratedMaxwell.lean"})
        self.assertEqual([axis["axis"] for axis in record["axes"]], ["x", "y"])
        self.assertFalse(record["heldout_z"]["spatial_emission"])
        self.assertEqual(record["heldout_z"]["checked_operators"], ["flux", "reconstruct", "waves", "volume"])
        self.assertTrue({"lean-toolchain", "CourantKernel/MaxwellLine.lean", "CourantKernel/MaxwellPlane.lean",
                         "Tests/R35Signatures.lean", "Tests/MaxwellDeployment.lean", "tools/test_mx_emit_lean.py"}
                        <= record["sources_sha256"].keys())


HARNESS = r"""
#include "mx_generated.h"
#include "mx2.c"

#define RECONSTRUCT(name, routine)                                                           \
    void name(int axis, const ck_mx2_state *q, ck_mx2_state *out)                            \
    { routine((enum mx2_axis)axis, q[0], q[1], q[2], &out[0], &out[1]); }
#define WAVES(name, routine)                                                                 \
    void name(int axis, const ck_mx2_state *q, ck_mx2_state *out)                            \
    { routine((enum mx2_axis)axis, q[0], q[1], &out[0], &out[1]); }
#define VOLUME(name, routine)                                                                \
    void name(int axis, const ck_mx2_state *q, ck_mx2_state *out)                            \
    { out[0] = routine((enum mx2_axis)axis, q[0], q[1]); }

RECONSTRUCT(native_reconstruct, mx2_reconstruct)
RECONSTRUCT(generated_reconstruct, mx_gen_reconstruct)
WAVES(native_waves, mx2_waves)
WAVES(generated_waves, mx_gen_waves)
VOLUME(native_volume, mx2_volume)
VOLUME(generated_volume, mx_gen_volume)
"""


class Native(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = tempfile.TemporaryDirectory(prefix="ck-mx-synthesis-test-")
        cls.addClassCleanup(folder.cleanup)
        temp = Path(folder.name)
        source, library = temp / "probe.c", temp / "probe.so"
        source.write_text(HARNESS, encoding="ascii")
        subprocess.run(["clang", "-std=c11", "-O3", "-ffp-contract=off", "-fno-fast-math",
                        "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-shared", "-fPIC",
                        "-I", str(ROOT / "solver"), str(source), "-lm", "-o", str(library)], check=True)
        cls.lib = ct.CDLL(str(library))
        for name in mx.PARTITIONS:
            for side in ("native", "generated"):
                public = getattr(cls.lib, f"{side}_{name}")
                public.argtypes = [ct.c_int, ct.POINTER(State), ct.POINTER(State)]
                public.restype = None

    def _pair(self, axis, name, fields):
        values = (State * len(fields))(*(load(row) for row in fields))
        old, new = (State * len(mx.OUTPUTS[name]))(), (State * len(mx.OUTPUTS[name]))()
        self.lib.__getattr__(f"native_{name}")(axis, values, old)
        self.lib.__getattr__(f"generated_{name}")(axis, values, new)
        self.assertEqual(bytes(old), bytes(new), (axis, name, fields))
        return new

    def _exact(self, i, axis, name, fields):
        stage = axis.stage(name)
        values = dict(zip((field for field, _ in mx.PARTITIONS[name]), fields, strict=True))
        expected = graph_values(stage, values)
        original = self._pair(i, name, fields)
        for j, component in enumerate(mx.COMPONENTS):
            for k, row in enumerate(mx.OUTPUTS[name]):
                value = original[k].v[j]
                self.assertEqual(Fraction(value), expected[f"{row}_{component}"], (i, name, fields, row, component))

    def test_dyadic_operators(self):
        rng = random.Random(713)
        for i, axis in enumerate(mx.synthesize().axes):
            zero = (0,) * 6
            moving = [tuple(s * q for q in vector) for speed, vector in axis.basis if speed for s in (1, -1)]
            triples = [(zero, basis, zero) for basis in mx.IDENTITY] + [(zero, mode, mode) for mode in moving]
            for _ in range(300):
                triples.append(tuple(tuple(Fraction(rng.randrange(-32, 33), 16) for _ in mx.COMPONENTS)
                                     for k in range(3)))
            for a, b, c in triples:
                self._exact(i, axis, "reconstruct", (a, b, c))
                projected = tuple(tuple(0 if k in LONGITUDINAL[i] else q for k, q in enumerate(row)) for row in (a, b))
                self._exact(i, axis, "waves", projected)
                self._exact(i, axis, "volume", projected)

    def test_all_longitudinal_zero_signs(self):
        for axis, stationary in enumerate(LONGITUDINAL):
            for signs in itertools.product((0.0, -0.0), repeat=4):
                left, right = [0.25, -0.0, -0.25, 0.5, -0.5, 0.75], [0.75, 0.0, 0.5, 0.0, 0.25, -0.25]
                for j, component in enumerate(stationary):
                    left[component], right[component] = signs[j], signs[2 + j]
                reconstruct = self._pair(axis, "reconstruct", (left, right, left))
                for row in reconstruct:
                    for k in stationary:
                        self.assertEqual(bits(row.v[k]), bits(0.0))
                self._pair(axis, "waves", (left, right))
                self._pair(axis, "volume", (left, right))


if __name__ == "__main__":
    unittest.main()
