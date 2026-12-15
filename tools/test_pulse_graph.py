"""Test pulse resolution and replay independently of the generated Lean model."""

from dataclasses import astuple, replace
from fractions import Fraction
import ctypes as ct
import json
import math
from pathlib import Path
import random
import struct
import subprocess
import sys
import tempfile
import unittest

import pulse_c
import pulse_graph as graph


ROOT = Path(__file__).resolve().parents[1]
FLAGS = ["-std=c11", "-ffp-contract=off", "-fno-fast-math", "-Wall", "-Wextra", "-Wpedantic", "-Werror"]
PDouble = ct.POINTER(ct.c_double)


class Config(ct.Structure):
    _fields_ = [("cells", ct.c_size_t), ("length", ct.c_double), ("velocity", ct.c_double),
                ("final_time", ct.c_double), ("cfl", ct.c_double)]


class Info(ct.Structure):
    _fields_ = [("steps", ct.c_size_t), ("dx", ct.c_double), ("dt", ct.c_double)]


class Plan(ct.Structure):
    _fields_ = Info._fields_ + [(name, ct.c_double)
                              for name in ("scale", "c", "predictor", "positive_speed", "negative_speed")]

    def tuple(self):
        return tuple(getattr(self, name) for name, _ in self._fields_)


def config(problem):
    return Config(*problem.config())


def problem(**options):
    base = graph.load_spec(ROOT / "examples/pulse-short.json")
    return replace(base, **options)


def build(output, source, *, executable=False, sanitize=False):
    opts = ["-O1", "-g", "-fsanitize=address,undefined"] if sanitize else ["-O3"]
    mode = ["-DCK_PULSE_MAIN"] if executable else ["-fPIC", "-shared"]
    subprocess.run(["clang", *FLAGS, *opts, *mode, "-I", str(ROOT / "solver"), str(source),
                    str(ROOT / "solver/wave1.c"), "-lm", "-o", str(output)], check=True)


def connect(path):
    lib = ct.CDLL(str(path))
    lib.ck_pulse_plan_eval.argtypes = [ct.POINTER(Config), ct.POINTER(Plan)]
    lib.ck_pulse_plan_eval.restype = ct.c_int
    for symbol in ("ck_pulse_plan_create", "ck_wave1_plan_create"):
        fn = getattr(lib, symbol)
        fn.argtypes = [ct.POINTER(Config), ct.POINTER(ct.c_void_p)]
        fn.restype = ct.c_int
    lib.ck_wave1_plan_info.argtypes = [ct.c_void_p]
    lib.ck_wave1_plan_info.restype = Info
    lib.ck_wave1_plan_destroy.argtypes = [ct.c_void_p]
    lib.ck_wave1_plan_destroy.restype = None
    for symbol in ("ck_wave1_solve", "ck_wave1_step"):
        fn = getattr(lib, symbol)
        fn.argtypes = [ct.c_void_p, PDouble, PDouble]
        fn.restype = ct.c_int
    return lib


def packed(values):
    return struct.pack(f"<{len(values)}d", *values)


class Resolution(unittest.TestCase):
    def test_resolution(self):
        short, explicit = (graph.load_spec(ROOT / f"examples/pulse-{name}.json") for name in ("short", "explicit"))
        self.assertEqual(short, explicit)
        self.assertEqual(short.canonical_bytes(), explicit.canonical_bytes())
        self.assertEqual(graph.default_graph().canonical_bytes(), graph.default_graph().canonical_bytes())
        self.assertEqual(graph.parse_spec(short.canonical_bytes()), short)
        self.assertEqual(graph.evaluate_plan(short).steps, 143)
        self.assertEqual(short.initial_values(), (0.0,) * 16 + (1.0,) * 16 + (0.0,) * 32)

    def test_seam_cell_averages(self):
        spec = json.loads(problem().canonical_bytes())
        spec.update(cells=3, velocity=0)
        spec["initial"].update(left="7/8", right="1/8", height="2")
        p = graph.parse_spec(json.dumps(spec))
        self.assertEqual(p.initial_values(), (0.75, 0.0, 0.75))
        spec["initial"].update(left="15/32", right="17/32")
        p = graph.parse_spec(json.dumps(spec))
        self.assertEqual(p.initial_values(), (0.0, 0.375, 0.0))
        self.assertEqual(graph.evaluate_plan(p).steps, 1)

    def test_json_types_and_domain(self):
        spec = problem().canonical_bytes()
        self.assertEqual(graph.parse_spec(spec.replace(b'"9/10"', b'0.900')).target_cfl, Fraction(9, 10))
        self.assertEqual(graph.parse_spec(spec.replace(b'"9/10"', b'9e-1')).target_cfl, Fraction(9, 10))
        invalid = [
            spec.replace(b'"cells":64', b'"cells":true'), spec.replace(b'"cells":64', b'"cells":64.0'),
            spec.replace(b'"cells":64', b'"cells":2'), spec.replace(b'"cells":64', b'"cells":9007199254740993'),
            spec.replace(b'"cells":64', b'"cells":64,"cells":64'), spec.replace(b'"cells":64', b'"cells":64,"extra":0'),
            spec.replace(b'"linear_advection"', b'"burgers"'), spec.replace(b'"minmod_predictor"', b'"upwind"'),
            spec.replace(b'"periodic"', b'"open"'), spec.replace(b'["0","1"]', b'["0","2"]'),
            spec.replace(b'"square_pulse"', b'"point_pulse"'), spec.replace(b'"right":"1/2"', b'"right":"1/4"'),
            spec.replace(b'"right":"1/2"', b'"right":"-1"'), spec.replace(b'"final_time":"2"', b'"final_time":"0"'),
            spec.replace(b'"velocity":"1"', b'"velocity":"1e1000"'), spec.replace(b'"velocity":"1"', b'"velocity":"1e-1000"'),
            spec.replace(b'"velocity":"1"', b'"velocity":"1e2048%"'), spec.replace(b'"velocity":"1"', b'"velocity":NaN'),
            spec.replace(b'"9/10"', b'"1"'), spec.replace(b'"9/10"', b'"0"'),
            spec.replace(b'"9/10"', b'"0.9999999999999999999"'), spec.replace(b'"height":"1"', b'"height":"1/0"'),
            spec.replace(b'"final_time":"2"', b'"final_time":"1e20"'),
            spec.replace(b'"left":"1/4","right":"1/2"', b'"left":"0","right":"1e-1000"'),
        ]
        for source in invalid:
            with self.subTest(spec=source), self.assertRaises(ValueError):
                graph.parse_spec(source)

    def test_node_validation_and_emission(self):
        g = graph.default_graph()
        s = g.stage("reconstruct")
        slope = s.node("slope")
        s_bad = replace(s, nodes=tuple(replace(node, args=("nonnegative", "lo_pos"))
                                      if node is slope else node for node in s.nodes))
        with self.assertRaisesRegex(ValueError, "Bad operand"):
            pulse_c.render(replace(g, stages=tuple(s_bad if stage is s else stage for stage in g.stages)))
        s_mutated = replace(s, inputs=tuple(replace(arg, read=replace(arg.read, offset=1))
                                          if arg.name == "q_prev" else arg for arg in s.inputs))
        mutated = replace(g, stages=tuple(s_mutated if stage is s else stage for stage in g.stages))
        self.assertNotEqual(g.canonical_bytes(), mutated.canonical_bytes())
        self.assertNotEqual(pulse_c.render(g), pulse_c.render(mutated))
        self.assertNotIn("143", pulse_c.render(g))


class Native(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = tempfile.TemporaryDirectory(prefix="ck-pulse-test-")
        cls.addClassCleanup(folder.cleanup)
        cls.root = Path(folder.name)
        cls.source = cls.root / "pulse.c"
        cls.source.write_text(pulse_c.render(graph.default_graph()), encoding="ascii")
        library = cls.root / ("pulse.dylib" if sys.platform == "darwin" else "pulse.so")
        cls.executable = cls.root / "pulse"
        build(library, cls.source)
        build(cls.executable, cls.source, executable=True)
        cls.lib = connect(library)

    def _plan_pair(self, cfg):
        values = Plan()
        a, b = ct.c_void_p(), ct.c_void_p()
        self.assertEqual(self.lib.ck_pulse_plan_eval(ct.byref(cfg), ct.byref(values)), 0)
        self.assertEqual(self.lib.ck_pulse_plan_create(ct.byref(cfg), ct.byref(a)), 0)
        self.addCleanup(self.lib.ck_wave1_plan_destroy, a)
        self.assertEqual(self.lib.ck_wave1_plan_create(ct.byref(cfg), ct.byref(b)), 0)
        self.addCleanup(self.lib.ck_wave1_plan_destroy, b)
        native = self.lib.ck_wave1_plan_info(b)
        self.assertEqual((values.steps, packed([values.dx, values.dt])), (native.steps, packed([native.dx, native.dt])))
        return values, a, b

    def test_matching_each_step(self):
        for n, velocity, time, analytic in [(64, 1.0, 2.0, True), (64, -1.0, 2.0, True),
                                            (3, 0.0, .37, False), (5, -0.0, .37, False),
                                            (5, .73, .37, False), (17, -.73, .37, False)]:
            with self.subTest(n=n, velocity=velocity, time=time):
                p = problem(cells=n, velocity=Fraction(velocity), final_time=Fraction(time))
                cfg = config(p)
                cfg.velocity = velocity   # Includes a direct runtime negative zero.
                values, a, b = self._plan_pair(cfg)
                expected = astuple(graph.evaluate_plan(p))
                self.assertEqual(values.steps, expected[0])
                if velocity != 0.0:
                    self.assertEqual(packed(values.tuple()[1:]), packed(expected[1:]))
                field = p.initial_values() if analytic else tuple([0.0, -0.0, 0.25, -0.5, 0.75][i % 5] for i in range(n))
                x = (ct.c_double * n)(*field)
                y = (ct.c_double * n)(*field)
                xo, yo = (ct.c_double * n)(), (ct.c_double * n)()
                for step in range(values.steps):
                    self.assertEqual(self.lib.ck_wave1_step(a, x, xo), 0, step)
                    self.assertEqual(self.lib.ck_wave1_step(b, y, yo), 0, step)
                    self.assertEqual(bytes(xo), bytes(yo), step)
                    x, xo, y, yo = xo, x, yo, y

    def test_exact_cfl_boundaries(self):
        evaluate = self.lib.ck_pulse_plan_eval
        target = math.nextafter(1.0, 0.0)
        rounded_above = Config(321, 1, float.fromhex("0x1.f7b80b134d20ap+14"),
                               float.fromhex("0x1.657b9c8b66bbfp-15"), target)
        exactly_above = Config(9, 1, float.fromhex("0x1.c49e1b0f3afb2p+19"),
                               float.fromhex("0x1.ebc1bceb22074p-10"), target)
        values, _, _ = self._plan_pair(rounded_above)
        self.assertEqual(values.steps, 442)
        self.assertEqual(evaluate(ct.byref(exactly_above), ct.byref(Plan())), 1)

        rng = random.Random(88231)
        near_one = target
        for _ in range(1800):
            n = rng.randrange(3, 8192)
            dx = 1.0 / n
            speed = math.ldexp(rng.uniform(1, 2), rng.randrange(-1050, 950))
            time = rng.randrange(1, 4000) * dx / speed
            target = rng.choice([near_one, 0.9, 0.5, 1e-8])
            cfg = Config(n, 1, speed, time, target)
            if not math.isfinite(time):
                self.assertEqual(evaluate(ct.byref(cfg), ct.byref(Plan())), 3)
                continue
            requested = ((speed / dx) * time) / target
            if not math.isfinite(requested) or requested > graph.MAX_COUNT:
                self.assertEqual(evaluate(ct.byref(cfg), ct.byref(Plan())), 1)
                continue
            steps = max(1, math.ceil(requested))
            dt = time / steps
            scale = dt / dx
            c = speed * scale
            if c > 1.0:
                steps += 1
                dt = time / steps
                scale = dt / dx
                c = speed * scale
            good = (math.isfinite(scale) and 0 < c <= 1 and
                    Fraction(speed) * Fraction(dt) <= Fraction(dx) and Fraction(speed) * Fraction(scale) <= 1)
            result = Plan()
            self.assertEqual(evaluate(ct.byref(cfg), ct.byref(result)), 0 if good else 1, (n, speed, time, target))
            if good:
                self.assertEqual((result.steps, result.dx, result.dt, result.scale, result.c), (steps, dx, dt, scale, c))

        for cfg in (Config(3, 1, 1, 1e20, .1), Config(2, 1, 1, 1, .9), Config(3, 1, 0, 1, 1),
                    Config(3, 2, 1, 1, .9), Config(2 ** 53 + 1, 1, 0, 1, .9)):
            out = ct.c_void_p(1)
            self.assertEqual(self.lib.ck_pulse_plan_create(ct.byref(cfg), ct.byref(out)), 1)
            self.assertIsNone(out.value)

    def test_standalone_trace_and_rollback(self):
        n = 5
        p = problem(cells=n, velocity=Fraction(-73, 100), final_time=Fraction(37, 100))
        q = p.initial_values()
        initial = self.root / "initial.bin"
        trace = self.root / "trace.bin"
        initial.write_bytes(packed(q))
        config_args = [str(n), *[value.hex() for value in p.config()[2:]]]
        cmd = [str(self.executable), *config_args, str(initial), str(trace)]
        completed = subprocess.run(cmd, capture_output=True, text=True, check=True)
        count, *binary64 = completed.stdout.split()
        values, scheduled, _ = self._plan_pair(config(p))
        self.assertEqual(int(count), values.steps)
        self.assertEqual(packed([float.fromhex(x) for x in binary64]), packed(values.tuple()[1:]))
        out = (ct.c_double * n)()
        self.assertEqual(self.lib.ck_wave1_solve(scheduled, (ct.c_double * n)(*q), out), 0)
        evidence = trace.read_bytes()
        self.assertEqual(len(evidence), 8 * n * (1 + values.steps))
        self.assertEqual(evidence[:8*n], initial.read_bytes())
        self.assertEqual(evidence[-8*n:], bytes(out))
        self.assertNotEqual(subprocess.run(cmd, capture_output=True).returncode, 0)
        self.assertEqual(trace.read_bytes(), evidence)
        trace.unlink()
        initial.write_bytes(initial.read_bytes()[:-1])
        self.assertNotEqual(subprocess.run(cmd, capture_output=True).returncode, 0)
        self.assertFalse(trace.exists())


if __name__ == "__main__":
    unittest.main()
