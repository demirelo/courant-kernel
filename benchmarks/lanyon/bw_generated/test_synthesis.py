"""Check explicit-wave selection, native binary64 parity and live mutations."""

import ctypes as ct
from dataclasses import replace
from fractions import Fraction
import itertools
import json
import math
from pathlib import Path
import random
import struct
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools"))
import bg_synthesis as bg
import bw_emit_c
import bw_synthesis as bw


HARNESS = r"""
#include "burgers_internal.h"

double bw_generated_euler(ck_burgers_plan *, const double *, double *);
double burgers_native_euler(ck_burgers_plan *, const double *, double *);

int bw_probe(int generated, int periodic, size_t n, const double *q,
             double *first, double *second, double *complete, double *transfer)
{
    const ck_burgers_config config = {n, (double)n, 2.0, 0.0625, 0.25, periodic};
    ck_burgers_plan *p;
    const burgers_euler euler = generated ? bw_generated_euler : burgers_native_euler;
    int status = burgers_create(&config, &p, euler);
    if (status != CK_BURGERS_OK) {
        return status;
    }
    if (p->euler != euler || p->scale != 0.0625 || p->info.steps != 1) {
        ck_burgers_plan_destroy(p);
        return CK_BURGERS_INVALID;
    }
    transfer[0] = p->euler(p, q, first);
    transfer[1] = p->euler(p, first, second);
    status = ck_burgers_step(p, q, complete);
    transfer[2] = ck_burgers_boundary_mass(p);
    ck_burgers_plan_destroy(p);
    return status;
}
"""


def _load(folder, graph):
    source, harness, library = (folder / name for name in ("generated.c", "probe.c", "probe.so"))
    source.write_text(bw_emit_c.render(graph), encoding="ascii")
    harness.write_text(HARNESS, encoding="ascii")
    subprocess.run(["clang", "-std=c11", "-O3", "-ffp-contract=off", "-fno-fast-math",
                    "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-shared", "-fPIC", "-I", str(ROOT / "solver"),
                    str(source), str(harness), str(ROOT / "solver/burgers.c"), "-lm", "-o", str(library)], check=True)
    lib = ct.CDLL(str(library))
    probe = lib.bw_probe
    probe.argtypes = [ct.c_int, ct.c_int, ct.c_size_t, *([ct.POINTER(ct.c_double)] * 5)]
    probe.restype = ct.c_int
    return probe


def _probe(probe, generated, periodic, values):
    n = len(values)
    initial = (ct.c_double * n)(*values)
    fields = tuple((ct.c_double * n)() for _ in range(3))
    transfer = (ct.c_double * 3)()
    status = probe(generated, periodic, n, initial, *fields, transfer)
    return status, bytes(initial), tuple(bytes(field) for field in fields), bytes(transfer)


class Selection(unittest.TestCase):
    def test_modes_and_schedule_rejection(self):
        direct = bw.synthesize("direct", schedule="native_fluctuations")
        optimized = bw.synthesize("optimized", schedule="shared_factored")
        self.assertEqual(direct.schedule, "direct_waves")
        self.assertEqual(optimized.canonical_bytes(), bg.synthesize().canonical_bytes())
        self.assertEqual(bw_emit_c.render(optimized).encode("ascii"), (ROOT / bg.C_SOURCE).read_bytes())
        for mode, schedule in (("direct", "shared_factored"), ("direct", "shared_expanded"),
                               ("optimized", "native_fluctuations"), ("unknown", None)):
            with self.subTest(mode=mode, schedule=schedule), self.assertRaises(ValueError):
                bw.synthesize(mode, schedule=schedule)

    def test_graph_rejects_bad_types(self):
        graph = bw.synthesize()
        stage = graph.stage("direct_update")
        node = stage.node("next")
        for invalid in (replace(node, op="unknown"), replace(node, args=("next", "delta")),
                        replace(node, name="delta"), replace(node, type="bool")):
            changed = replace(stage, nodes=(*stage.nodes[:-1], invalid))
            mutant = replace(graph, stages=(*graph.stages[:-1], changed))
            with self.subTest(node=invalid), self.assertRaises(ValueError):
                bw_emit_c.render(mutant)

    def test_manifest(self):
        expected = bw.manifest_bytes()
        self.assertEqual(expected, bw.MANIFEST.read_bytes())
        record = json.loads(expected)
        self.assertEqual(record["selection"]["chosen"], "native_fluctuations")
        self.assertEqual(set(record["graph_sha256"]), {"direct", "optimized"})
        self.assertEqual(set(record["generated_sha256"]), {bw.C_SOURCE, bw.LEAN_SOURCE, bg.C_SOURCE, bg.LEAN_SOURCE})


class Native(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = tempfile.TemporaryDirectory(prefix="ck-bw-synthesis-test-")
        cls.addClassCleanup(temp.cleanup)
        cls.root = Path(temp.name)
        cls.graph = bw.synthesize()
        directory = cls.root / "verified"
        directory.mkdir()
        cls.probe = _load(directory, cls.graph)

    def test_word_parity(self):
        rng = random.Random(29879)
        signed_zeros = tuple(itertools.product((0.0, -0.0), repeat=3))
        for periodic in (False, True):
            for n in (3, 5, 17):
                fields = [tuple(zeros[j % 3] for j in range(n)) for zeros in signed_zeros]
                fields += [tuple((-0.0 if j % 4 == 0 else math.ldexp(1.0, -511) * ((j % 3) - 1))
                                 for j in range(n))]
                for _ in range(100):
                    fields.append(tuple(Fraction(rng.randrange(-32, 33), 16) for _ in range(n)))
                for values in fields:
                    with self.subTest(periodic=periodic, values=values):
                        generated = _probe(self.probe, True, periodic, values)
                        native = _probe(self.probe, False, periodic, values)
                        self.assertEqual(generated[0], 0)
                        self.assertEqual(native, generated)
                        self.assertEqual(generated[1], struct.pack(f"={n}d", *values))

    def test_live_wave_mutations(self):
        values = (-0.875, 0.3125, -0.1875, 0.75, 0.625)
        for kind in ("sign", "neighbor", "volume", "seam", "limiter", "cut"):
            with self.subTest(kind=kind):
                graph = bw.mutate_graph(self.graph, kind)
                self.assertNotEqual(graph.canonical_bytes(), self.graph.canonical_bytes())
                folder = self.root / kind
                folder.mkdir()
                mutant = _load(folder, graph)
                periodic = kind != "cut"
                expected = _probe(self.probe, True, periodic, values)
                observed = _probe(mutant, True, periodic, values)
                self.assertEqual(observed[0], 0)
                self.assertNotEqual(expected[2][0], observed[2][0])
                if kind in ("seam", "cut"):
                    self.assertEqual(_probe(mutant, True, not periodic, values),
                                     _probe(self.probe, True, not periodic, values))


if __name__ == "__main__":
    unittest.main()
