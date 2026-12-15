"""Check exact Euler search, source range authentication and C components."""

import ctypes as ct
from dataclasses import replace
from fractions import Fraction
import itertools
import json
from pathlib import Path
import random
import struct
import subprocess
import sys
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools"))
import eu_emit_c as c
import eu_synthesis as eu


class State(ct.Structure):
    _fields_ = [("q", ct.c_double * 4)]


class Face(ct.Structure):
    _fields_ = [("conserved", State), ("flux", State), ("speed", ct.c_double)]


HARNESS = r"""
double eu_probe_pressure(const ck_euler_state *q)
{
    return pressure(q);
}

int eu_probe_valid(const ck_euler_state *q, double p)
{
    return valid(q, p);
}

void eu_probe_physical(const ck_euler_state *q, int y, double p, face_state *out)
{
    *out = physical(*q, y != 0, p);
}

void eu_probe_reconstruct(const ck_euler_state *q, int y, ck_euler_state *raw)
{
    raw_traces(&q[0], &q[1], &q[2], y != 0, &raw[0], &raw[1]);
}

size_t eu_probe_traces(const ck_euler_state *q, int y, face_state *out)
{
    size_t count = 0;
    traces(&q[0], &q[1], &q[2], y != 0, &out[0], &out[1], &count);
    return count;
}

void eu_probe_face(const face_state *tr, double *running, ck_euler_state *out)
{
    *out = lax_face(tr[0], tr[1], running);
}

void eu_probe_fminmax(double a, double b, double *out)
{
    out[0] = fmin(a, b);
    out[1] = fmax(a, b);
}
"""


def _state(values):
    return State((ct.c_double * 4)(*values))


def _build(folder, graph=None):
    driver = c.DRIVER.read_bytes()
    if graph is not None:
        driver = c.splice(driver, c.render(graph).encode("ascii"))
    source, library = folder / "solver.c", folder / "probe.so"
    source.write_bytes(driver + b"\n" + HARNESS.encode("ascii"))
    subprocess.run(["clang", "-std=c11", "-O3", "-ffp-contract=off", "-fno-fast-math",
                    "-Wall", "-Wextra", "-Wpedantic", "-Werror", "-shared", "-fPIC", "-I", str(ROOT / "solver"),
                    str(source), "-lm", "-o", str(library)], check=True)
    lib = ct.CDLL(str(library))
    state, face, dbl = ct.POINTER(State), ct.POINTER(Face), ct.POINTER(ct.c_double)
    specs = {"pressure": ([state], ct.c_double), "valid": ([state, ct.c_double], ct.c_int),
             "physical": ([state, ct.c_int, ct.c_double, face], None),
             "reconstruct": ([state, ct.c_int, state], None), "traces": ([state, ct.c_int, face], ct.c_size_t),
             "face": ([face, dbl, state], None), "fminmax": ([ct.c_double, ct.c_double, dbl], None)}
    for part, (args, result) in specs.items():
        function = getattr(lib, "eu_probe_" + part)
        function.argtypes = args
        function.restype = result
    return lib


def _triple(library, raw, axis):
    q = (State * 3)(*(_state(row) for row in raw))
    reconstructed, physical, waves = (State * 2)(), (Face * 3)(), (Face * 2)()
    pressure = tuple(library.eu_probe_pressure(ct.byref(q[i])) for i in range(3))
    valid = tuple(library.eu_probe_valid(ct.byref(q[i]), pressure[i]) for i in range(3))
    for i in range(3):
        library.eu_probe_physical(ct.byref(q[i]), axis, 0.5 + i / 8, ct.byref(physical[i]))
    library.eu_probe_reconstruct(q, axis, reconstructed)
    flattened = library.eu_probe_traces(q, axis, waves)
    # Independent face input isolates LF from changes in reconstruction.
    left_right = (Face * 2)()
    for j in range(2):
        library.eu_probe_physical(ct.byref(q[j]), axis, 0.5, ct.byref(left_right[j]))
    running = ct.c_double(-0.0)
    flux = State()
    library.eu_probe_face(left_right, ct.byref(running), ct.byref(flux))
    return {"pressure": struct.pack("=3d", *pressure), "valid": valid, "raw": bytes(reconstructed),
            "physical": bytes(physical), "traces": bytes(waves), "flattened": flattened,
            "face": bytes(flux), "running": struct.pack("=d", running.value)}


FALLBACK = ((2.0, 0.25, 0.25, 3 / 64), (2.0, 0.5, 1.5, 41 / 64), (0.5, 2.0, 0.25, 261 / 64))


class Search(unittest.TestCase):
    def test_coefficients_routes_and_costs(self):
        result = eu.search()
        self.assertEqual(dict(result.coefficients),
                         {"left_flux": Fraction(1, 2), "right_flux": Fraction(1, 2), "speed_jump": Fraction(-1, 2)})
        self.assertEqual(len(result.candidates), 133)
        eligible = [candidate for candidate in result.candidates if candidate.exact and candidate.bit_order]
        self.assertEqual(len(eligible), 8)
        self.assertEqual(len({candidate.total for candidate in eligible}), 8)
        self.assertEqual((result.unconstrained.total, result.selected.total), (253, 258))
        self.assertFalse(result.unconstrained.bit_order)
        self.assertEqual(result.unconstrained.pressure_delta, "folded")
        self.assertEqual((result.selected.sharing, result.selected.flatten_pressure), ("shared", "reuse"))
        self.assertEqual((result.selected.ordinary_cost, result.selected.flattened_cost), (125, 133))
        heldout = eu.heldout_routing()
        self.assertFalse(heldout["compiled"])
        self.assertEqual([case["normal_index"] for case in heldout["cases"]], [3, 0])

    def test_typed_edits_and_splice(self):
        graph = eu.synthesize()
        self.assertRaises(ValueError, eu.synthesize, replace(eu.Specification(), gamma=Fraction(5, 3)))
        stage = graph.stage("lax_face")
        original = stage.nodes[-1]
        for bad in (replace(original, args=("flux", "half")), replace(original, args=("half", "missing")),
                    replace(original, name=stage.nodes[0].name), replace(original, type="bool")):
            stage2 = replace(stage, nodes=(*stage.nodes[:-1], bad))
            with self.assertRaises(ValueError):
                c.render(replace(graph, stages=(*graph.stages[:-1], stage2)))
        source, generated = c.DRIVER.read_bytes(), c.render(graph).encode("ascii")
        first, last = c.splice_bounds(source)
        result = c.splice(source, generated)
        self.assertEqual(result[:first], source[:first])
        self.assertEqual(result[first:first + len(generated)], generated)
        self.assertEqual(result[first + len(generated):], source[last:])
        for bad_source in (source + b"\n", source + c.START, source.replace(c.STOP, b"wrong sweep\n")):
            with self.subTest(tail=bad_source[-32:]), self.assertRaises(ValueError):
                c.splice(bad_source, generated)
        with self.assertRaises(ValueError):
            c.splice(source, c.STOP + generated)
        cli = ["clang", "-std=c11", "-O3", "-ffp-contract=off", "-fno-fast-math", "-Isolver",
               "-DCK_EULER_PINNED_COMPONENTS", "-x", "c", "-fsyntax-only", "-"]
        proc = subprocess.run(cli, cwd=ROOT, input=result, capture_output=True)
        self.assertNotEqual(proc.returncode, 0)
        self.assertIn(b"Generated Euler components cannot be combined", proc.stderr)

    def test_manifest(self):
        manifest = eu.manifest_bytes()
        self.assertEqual(eu.MANIFEST.read_bytes(), manifest)
        data = json.loads(manifest)
        self.assertEqual(set(data["generated_sha256"]), {eu.LEAN_SOURCE, eu.C_SOURCE})
        self.assertEqual(data["splice"]["driver_sha256"], c.DRIVER_SHA256)
        self.assertEqual(data["search"]["eligible_count"], 8)


class Native(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temporary = tempfile.TemporaryDirectory(prefix="ck-eu-synthesis-test-")
        cls.addClassCleanup(temporary.cleanup)
        cls.root = Path(temporary.name)
        cls.graph = eu.synthesize()
        for mode in ("native", "generated"):
            folder = cls.root / mode
            folder.mkdir()
            setattr(cls, mode, _build(folder, cls.graph if mode == "generated" else None))

    def test_binary64_components(self):
        generator = random.Random(78036)
        triples = [FALLBACK]
        for signed in itertools.product((0.0, -0.0), repeat=4):
            triples.append(((1.0, signed[0], signed[1], 2.0), (1.0, signed[2], signed[3], 2.0),
                            (1.0, signed[0], signed[2], 2.0)))
        for _ in range(256):
            triples.append(tuple((generator.randrange(2, 32) / 16, generator.randrange(-16, 17) / 16,
                                  generator.randrange(-16, 17) / 16, 10 + generator.randrange(0, 80) / 16)
                                 for _ in range(3)))
        for axis in (0, 1):
            for triple in triples:
                with self.subTest(axis=axis, state=triple):
                    expected = _triple(self.native, triple, axis)
                    self.assertEqual(expected["valid"], (1, 1, 1))
                    self.assertEqual(_triple(self.generated, triple, axis), expected)
            self.assertEqual(_triple(self.generated, FALLBACK, axis)["flattened"], 1)
        for a, b in ((0.0, -0.0), (-0.0, 0.0)):
            native, emitted = (ct.c_double * 2)(), (ct.c_double * 2)()
            self.native.eu_probe_fminmax(a, b, native)
            self.generated.eu_probe_fminmax(a, b, emitted)
            self.assertEqual(bytes(native), bytes(emitted))

    def test_component_mutations_execute(self):
        expected_field = {"pressure_axis": "physical", "transverse_flux": "physical", "speed": "physical",
                          "dissipation": "face", "limiter": "raw", "guard": "flattened"}
        for kind, member in expected_field.items():
            with self.subTest(kind=kind):
                folder = self.root / kind
                folder.mkdir()
                graph = eu.mutate_graph(self.graph, kind)
                self.assertNotEqual(graph.canonical_bytes(), self.graph.canonical_bytes())
                mutant = _build(folder, graph)
                left = _triple(self.generated, FALLBACK, 1)
                right = _triple(mutant, FALLBACK, 1)
                self.assertNotEqual(left[member], right[member])


if __name__ == "__main__":
    unittest.main()
