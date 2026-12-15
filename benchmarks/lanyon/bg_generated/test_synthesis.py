"""Check exact Burgers synthesis, ABI use, and executable graph mutations."""

import ctypes as ct
from dataclasses import replace
from fractions import Fraction
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools"))
import bg_emit_c
import bg_synthesis as bg


HARNESS = r"""
#include "burgers_internal.h"

#include <math.h>

double bg_generated_euler(ck_burgers_plan *, const double *, double *);

int bg_probe_euler(size_t n, int periodic, const double *q, double *result, double *transfer)
{
    const ck_burgers_config config = {n, (double)n, 2.0, 0.0625, 0.25, periodic};
    ck_burgers_plan *p;
    int status = burgers_create(&config, &p, bg_generated_euler);
    if (status != CK_BURGERS_OK) {
        return status;
    }
    if (p->euler != bg_generated_euler || p->scale != 0.0625 || p->info.steps != 1) {
        ck_burgers_plan_destroy(p);
        return CK_BURGERS_INVALID;
    }
    *transfer = p->euler(p, q, result);
    ck_burgers_plan_destroy(p);
    return CK_BURGERS_OK;
}

int bg_probe_step(size_t n, int periodic, const double *q, double *result, double *transfer)
{
    const ck_burgers_config config = {n, (double)n, 2.0, 0.0625, 0.25, periodic};
    ck_burgers_plan *p;
    int status = burgers_create(&config, &p, bg_generated_euler);
    if (status == CK_BURGERS_OK) {
        status = ck_burgers_step(p, q, result);
        *transfer = ck_burgers_boundary_mass(p);
        ck_burgers_plan_destroy(p);
    }
    return status;
}
"""


def _build(folder, graph):
    source, harness, library = (folder / name for name in ("generated.c", "probe.c", "probe.so"))
    source.write_text(bg_emit_c.render(graph), encoding="ascii")
    harness.write_text(HARNESS, encoding="ascii")
    subprocess.run(["clang", "-std=c11", "-O3", "-ffp-contract=off", "-fno-fast-math",
                    "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-shared", "-fPIC",
                    "-I", str(ROOT / "solver"), str(source), str(harness), str(ROOT / "solver/burgers.c"),
                    "-lm", "-o", str(library)], check=True)
    lib = ct.CDLL(str(library))
    for function in (lib.bg_probe_euler, lib.bg_probe_step):
        function.argtypes = [ct.c_size_t, ct.c_int, *([ct.POINTER(ct.c_double)] * 3)]
        function.restype = ct.c_int
    return lib


def _probe(function, state, periodic):
    n = len(state)
    initial = (ct.c_double * n)(*state)
    out = (ct.c_double * n)()
    transfer = ct.c_double()
    status = function(n, periodic, initial, out, ct.byref(transfer))
    return status, tuple(Fraction(x) for x in out), Fraction(transfer.value)


def _oracle(state, periodic):
    n = len(state)

    def get(i):
        return state[i % n] if periodic else state[max(0, min(i, n - 1))]

    def limited(i):
        forward, backward = get(i + 1) - get(i), get(i) - get(i - 1)
        if forward * backward <= 0:
            return Fraction(0)
        return forward if abs(forward) <= abs(backward) else backward

    def face(l, r):
        return (l**2 + r**2) / 4 + max(abs(l), abs(r)) * (l - r) / 2

    def interface(i):
        return face(get(i) + limited(i) / 2, get(i + 1) - limited(i + 1) / 2)

    out = tuple(q - (interface(i) - interface(i - 1)) / 16 for i, q in enumerate(state))
    transfer = 0 if periodic else (state[0]**2 - state[-1]**2) / 2
    return out, transfer


class ExactSearch(unittest.TestCase):
    def test_solve_and_select(self):
        result = bg.search()
        self.assertEqual(result.selected, "shared_factored")
        self.assertEqual(len(result.coefficients), 10)
        expected = {("l", "l"): Fraction(1, 4), ("r", "r"): Fraction(1, 4),
                    ("l", "s"): Fraction(1, 2), ("r", "s"): Fraction(-1, 2)}
        self.assertEqual({term: value for term, value in result.coefficients if value}, expected)
        self.assertEqual({c.name: c.total for c in result.candidates},
                         {"native_fluctuations": 47, "shared_factored": 35, "shared_expanded": 38,
                          "recompute_factored": 45, "wrong_dissipation": None, "wrong_constant": None})
        wrong = {c.name: c for c in result.candidates if c.total is None}
        self.assertEqual((wrong["wrong_dissipation"].coefficients_match,
                          wrong["wrong_dissipation"].diagonal_consistency), (False, True))
        self.assertTrue(wrong["wrong_constant"].conservative_identity)
        self.assertFalse(wrong["wrong_constant"].diagonal_consistency)
        k, heldout = bg.heldout_algebra()
        self.assertEqual(k, Fraction(7, 13))
        self.assertEqual(dict(heldout)[("r", "r")], Fraction(7, 26))
        self.assertEqual(dict(bg.solve_coefficients(0))[("r", "r")], 0)

    def test_fail_closed(self):
        graph = bg.synthesize()
        spec = bg.Specification()
        cases = (replace(spec, flux_coefficient=Fraction(7, 13)), replace(spec, flux_coefficient=0.5),
                 replace(spec, speed="fixed"), replace(spec, boundaries=("periodic",)), {})
        for invalid in cases:
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                bg.synthesize(invalid)
        stage = graph.stage("face")
        root = stage.node("flux")
        for invalid in (replace(root, args=("flux", "loss")), replace(root, args=("missing", "loss")),
                        replace(root, name=stage.nodes[0].name), replace(root, type="bool")):
            changed = replace(stage, nodes=(*stage.nodes[:-1], invalid))
            corrupted = replace(graph, stages=tuple(changed if item is stage else item for item in graph.stages))
            with self.subTest(node=invalid), self.assertRaises(ValueError):
                bg_emit_c.render(corrupted)

    def test_manifest(self):
        raw = bg.manifest_bytes()
        self.assertEqual(bg.MANIFEST.read_bytes(), raw)
        record = json.loads(raw)
        self.assertEqual(set(record["generated_sha256"]), {bg.C_SOURCE, bg.LEAN_SOURCE})
        self.assertEqual(record["search"]["selected"], "shared_factored")
        self.assertEqual(record["heldout"]["flux_coefficient"], "7/13")


class Native(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = tempfile.TemporaryDirectory(prefix="ck-bg-synthesis-test-")
        cls.addClassCleanup(folder.cleanup)
        cls.root = Path(folder.name)
        cls.graph = bg.synthesize()
        core = cls.root / "canonical"
        core.mkdir()
        cls.lib = _build(core, cls.graph)

    def test_dyadic_fields(self):
        rng = random.Random(65623)
        for periodic in (False, True):
            for n in (3, 5, 17):
                fields = [tuple(Fraction(0) for _ in range(n)), tuple(Fraction(-5, 16) for _ in range(n)),
                          tuple(Fraction(j - (n // 2), 16) for j in range(n))]
                fields += [tuple(Fraction(rng.randrange(-32, 33), 16) for _ in range(n)) for _ in range(64)]
                for q in fields:
                    with self.subTest(periodic=periodic, n=n, q=q):
                        first, flux1 = _oracle(q, periodic)
                        second, flux2 = _oracle(first, periodic)
                        complete = tuple((a + b) / 2 for a, b in zip(q, second, strict=True))
                        self.assertEqual(_probe(self.lib.bg_probe_euler, q, periodic), (0, first, flux1))
                        # The second Euler stage can exceed 53 significant
                        # bits. Use an independently computed rational value.
                        status, actual, mass = _probe(self.lib.bg_probe_step, q, periodic)
                        self.assertEqual(status, 0)
                        self.assertLessEqual(max(abs(a - b) for a, b in zip(actual, complete, strict=True)),
                                             Fraction(1, 2**50))
                        self.assertLessEqual(abs(mass - (flux1 + flux2) / 32), Fraction(1, 2**52))

    def test_executable_mutations(self):
        q = tuple(map(Fraction, ("-7/8", "5/16", "-3/16", "3/4", "5/8")))
        for kind in ("sign", "dissipation", "limiter", "open_face", "seam", "update"):
            with self.subTest(kind=kind):
                model = bg.mutate_graph(self.graph, kind)
                self.assertNotEqual(model.canonical_bytes(), self.graph.canonical_bytes())
                directory = self.root / kind
                directory.mkdir()
                mutant = _build(directory, model)
                periodic = kind != "open_face"
                baseline = _probe(self.lib.bg_probe_euler, q, periodic)
                changed = _probe(mutant.bg_probe_euler, q, periodic)
                self.assertEqual(changed[0], 0)
                self.assertNotEqual(changed[1:], baseline[1:])
                if kind == "seam":
                    self.assertEqual(_probe(mutant.bg_probe_euler, q, False),
                                     _probe(self.lib.bg_probe_euler, q, False))
                if kind == "open_face":
                    self.assertEqual(_probe(mutant.bg_probe_euler, q, True),
                                     _probe(self.lib.bg_probe_euler, q, True))


if __name__ == "__main__":
    unittest.main()
