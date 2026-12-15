"""Check the live generated Lean real proof and compiled Float replay."""

import ctypes as ct
from dataclasses import replace
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

import pulse_c
import pulse_graph
import pulse_lean
from test_pulse_graph import Config, Plan, build, connect


def change_stage(graph, name, change):
    return replace(graph, stages=tuple(change(stage) if stage.name == name else stage for stage in graph.stages))


def change_node(graph, stage_name, node_name, **changes):
    def stage_mutation(stage):
        return replace(stage, nodes=tuple(
            replace(node, **changes) if node.name == node_name else node for node in stage.nodes
        ))
    return change_stage(graph, stage_name, stage_mutation)


def case(velocity, initial, time=0.37, target=0.9):
    return dict(n=len(initial), velocity=velocity, final_time=time, target_cfl=target, initial=initial)


class PulseLeanTests(unittest.TestCase):
    def setUp(self):
        scratch = TemporaryDirectory(prefix="ck-pulse-lean-")
        self.addCleanup(scratch.cleanup)
        self.folder = Path(scratch.name)
        self.graph = pulse_graph.default_graph()

    def test_regenerated_source_and_warning_fatal_axiom_check(self):
        real = pulse_lean.render_real(self.graph)
        self.assertEqual(real, (pulse_lean.ROOT / "CourantKernel/Pulse.lean").read_text())
        evidence = pulse_lean.check_real(self.graph, self.folder)
        self.assertEqual(len(evidence["axioms"]), 4)
        self.assertEqual(set(evidence["axioms"]), {f"CourantKernel.Pulse.{name}" for name in pulse_lean.THEOREMS})
        self.assertTrue(all(set(axioms) <= pulse_lean.CK_AXIOMS for axioms in evidence["axioms"].values()))
        self.assertEqual(real, (self.folder / "Pulse.lean").read_text())

    def test_live_graph_mutations_fail_the_independent_real_identity(self):
        def move_read(stage):
            return replace(stage, inputs=tuple(
                replace(item, read=replace(item.read, offset=0)) if item.name == "right_wave_previous" else item
                for item in stage.inputs
            ))

        g = self.graph
        mutants = {
            "sign": change_node(g, "update", "next", op="add"),
            "offset": change_stage(g, "update", move_read),
            "slope": change_node(g, "reconstruct", "slope", op="sub"),
            "predictor": change_node(g, "finish_plan", "predictor", op="add"),
            "within_cell": change_node(g, "update", "trace_jump", args=("left_here", "right_here")),
        }
        for label, mutant in mutants.items():
            with self.subTest(mutation=label):
                self.assertNotEqual(pulse_lean.render_real(g), pulse_lean.render_real(mutant))
                self.assertNotEqual(pulse_lean.render_float(g), pulse_lean.render_float(mutant))
                with self.assertRaisesRegex(ValueError, "unsolved goals|tactic.*failed"):
                    pulse_lean.check_real(mutant, self.folder)

    def test_broken_proof_and_proof_escapes_fail(self):
        original = pulse_lean.render_real(self.graph)
        source = self.folder / "Broken.lean"
        self.assertIn("  ring\n", original)
        source.write_text(original.replace("  ring\n", "  exact (le_rfl : (0 : ℝ) ≤ 0)\n", 1))
        with self.assertRaisesRegex(ValueError, "(?i)type mismatch"):
            pulse_lean.check_real_file(source)
        for escape in ("sorry", "admit", "native_decide"):
            source.write_text(original.replace("  ring\n", f"  {escape}\n", 1))
            with self.subTest(escape=escape), self.assertRaisesRegex(ValueError, "Forbidden proof"):
                pulse_lean.check_real_file(source)

    def test_strict_native_float_matches_both_c_paths_each_step(self):
        initial = (0.0,) * 16 + (1.0,) * 16 + (0.0,) * 32
        cases = [case(1, initial, time=2), case(-1, initial, time=2),
                 case(+0.0, (0.0, -0.0, 0.25)), case(-0.0, (0.0, -0.0, -0.25, 0.5, 0.75)),
                 case(0.73, (-0.75, -0.25, 0.25, 0.75, 0.25)), case(-0.73, (1.0, 0.8, 0.0, 0.1, 0.5)),
                 case(math.ulp(0.0), (0.0, math.ulp(0.0), -math.ulp(0.0))),
                 case(float.fromhex("0x1.f7b80b134d20ap+14"), (0.25,) * 321,
                      time=float.fromhex("0x1.657b9c8b66bbfp-15"), target=math.nextafter(1.0, 0.0))]
        source = self.folder / "pulse.c"
        library = self.folder / ("pulse.dylib" if sys.platform == "darwin" else "pulse.so")
        source.write_text(pulse_c.render(self.graph), encoding="ascii")
        build(library, source)
        lib = connect(library)
        results, metadata = pulse_lean.replay_float_batch(self.graph, self.folder, cases)
        self.assertIn("-ffp-contract=off", metadata["cc1"]["fp_flags"])
        self.assertEqual(results[0][0]["steps"], 143)
        self.assertEqual(results[1][0]["steps"], 143)
        self.assertEqual(results[-1][0]["steps"], 442)
        for (plan, frames), item in zip(results, cases, strict=True):
            n, velocity, time, target = (item[key] for key in ("n", "velocity", "final_time", "target_cfl"))
            with self.subTest(n=n, velocity=velocity):
                cfg = Config(n, 1.0, velocity, time, target)
                values = Plan()
                self.assertEqual(lib.ck_pulse_plan_eval(ct.byref(cfg), ct.byref(values)), 0)
                expected = dict(zip(pulse_lean.PLAN_FIELDS, (values.steps, *map(pulse_lean.float_bits, values.tuple()[1:]))))
                self.assertEqual(plan, expected)
                self.assertEqual(len(frames), plan["steps"] + 1)
                for name in ("ck_pulse_plan_create", "ck_wave1_plan_create"):
                    handle = ct.c_void_p()
                    self.assertEqual(getattr(lib, name)(ct.byref(cfg), ct.byref(handle)), 0)
                    self.addCleanup(lib.ck_wave1_plan_destroy, handle)
                    q = (ct.c_double * n)(*item["initial"])
                    new = (ct.c_double * n)()
                    self.assertEqual(tuple(map(pulse_lean.float_bits, q)), frames[0])
                    for k, frame in enumerate(frames[1:], 1):
                        self.assertEqual(lib.ck_wave1_step(handle, q, new), 0, k)
                        self.assertEqual(tuple(map(pulse_lean.float_bits, new)), frame, (name, k))
                        q, new = new, q

    def test_float_rejects_exact_cfl_overshoot_after_inexact_product(self):
        velocity = float.fromhex("0x1.c49e1b0f3afb2p+19")
        time = float.fromhex("0x1.ebc1bceb22074p-10")
        item = case(velocity, (0.0,) * 9, time=time, target=math.nextafter(1.0, 0.0))
        with self.assertRaisesRegex(ValueError, "Exact dyadic CFL bound exceeded"):
            pulse_lean.replay_float_batch(self.graph, self.folder, [item])


if __name__ == "__main__":
    unittest.main()
