"""Exercise rejection paths without a machine-specific campaign."""

import unittest

import analysis
import machine
import traversal


def example():
    blocks = []
    pc = 0
    for method in machine.METHODS:
        base = machine.PREFIX + method + "_"
        sweeps = [base + axis + "_sweep" for axis in "xyz"]
        for symbol in [base + "stage", *sweeps]:
            blocks.append(symbol + ":")
            instructions = ["bl " + target for target in sweeps] if symbol.endswith("_stage") else ["nop"] * 41
            for instruction in instructions + ["ret"]:
                blocks.append(f"{pc:016x} {instruction}")
                pc += 4
    return "\n".join(blocks) + "\n"


class HarnessTests(unittest.TestCase):
    def test_no_skipped_or_specialized_sweep(self):
        body = example()
        self.assertEqual(len(machine.inspect_text(body, include_driver=False)[1]), 12)
        for bad in (
            body.replace("bl _ck_advection_cube_generated_y_sweep", "nop"),
            body.replace("bl _ck_advection_cube_public_raw_z_sweep", "bl _ck_advection_cube_generated_z_sweep"),
            body.replace("nop", "blr x4", 1),
            body + "_ck_advection_cube_generated_x_sweep.constprop.0:\n000000000000aaa0 ret\n",
        ):
            with self.assertRaises(ValueError):
                machine.inspect_text(bad, include_driver=False)

    def test_bulk_fill_only_in_excluded_method(self):
        body = example()
        fill = "bl 0x53e0 ; symbol stub for: _bzero"
        with self.assertRaises(ValueError):
            machine.inspect_text(body.replace("nop", fill, 1), include_driver=False)
        with self.assertRaises(ValueError):
            machine.inspect_text(body.replace("nop", "fmov x9, d2", 1), include_driver=False)
        before, after = body.split("_ck_advection_cube_public_guarded_x_sweep:\n")
        changed = before + "_ck_advection_cube_public_guarded_x_sweep:\n" + after.replace("nop", fill, 1)
        info = machine.inspect_text(changed, include_driver=False)[1]
        self.assertEqual(info["ck_advection_cube_public_guarded_x_sweep"]["bulk_zero_calls"], 1)
        self.assertEqual(len(analysis.WITHHELD), 4)
        self.assertTrue(all(x["velocity"] == "partial" for x in analysis.WITHHELD))
        self.assertTrue(all(x[-1] == "raw" for x in analysis.CONDITIONS))

    def test_only_plain_entry_points(self):
        import native

        machine.check_providers(native.PROVIDERS)
        for symbol in ("ck_advection_cube_generated_solve", "ck_advection_cube_solve_observed"):
            with self.assertRaises(ValueError):
                machine.check_providers({**native.PROVIDERS, "generated": symbol})
        with self.assertRaises(ValueError):
            machine.check_providers(native.OBSERVED_PROVIDERS)

    def test_primary_branch_gates(self):
        for op in (
            "fcmp d0, d1",
            "fccmp d0, d1, #0, eq",
            "mov.d x0, v0[1]",
            "umov x8, v2.d[1]",
            "umov.b w0, v2[1]",
            "smov.s x8, v0[1]",
        ):
            with self.subTest(op=op), self.assertRaisesRegex(ValueError, "floating bits"):
                machine.inspect_text(example().replace("nop", op, 1), include_driver=False)
        with self.assertRaisesRegex(ValueError, "loop structures"):
            traversal.check_loops({"loop_back_edges": 9}, {"loop_back_edges": 8})

    def test_balanced_order_and_distinct_seeds(self):
        seen = set(analysis.SEEDS)
        for run in (1, 2):
            warm, pairs = analysis.schedule(run)
            self.assertEqual(len(warm), 8)
            self.assertEqual(len(pairs), 192)
            self.assertEqual(len({analysis.case_id(r) for r in warm + pairs}), 200)
            self.assertTrue(all(r["variant"] == 25 for r in warm))
            for i, key in enumerate(analysis.CONDITIONS):
                trials = [r for r in pairs if tuple(r[k] for k in ("name", "n", "velocity", "path")) == key]
                self.assertEqual(sorted(r["variant"] for r in trials), list(range(24)))
                self.assertEqual(sum(r["first"] == "ck" for r in trials), 12)
                self.assertEqual(key[-1], "raw" if all(analysis.SPEEDS[key[2]]) else "guarded")
                seen.add(analysis.interval_seed(run, i))
        self.assertEqual(len(seen), 18)

    def test_eligible_work(self):
        spec = {"name": "patch", "n": 32, "velocity": "reverse", "path": "raw", "variant": 3}
        proof = {
            **spec,
            "provider": "raw",
            "velocity_xyz": [-1, 0.5, -0.25],
            "shift_xyz": [3, 9, 15],
            "steps": 32,
            "observed_frames": 97,
            "rhs_evaluations": 64,
            "max_gap": 1e-16,
            "initial_sha256": "a" * 64,
            "ck_sha256": "b" * 64,
            "public_sha256": "c" * 64,
        }
        for key in ("generated", "public"):
            proof.update(
                {f"max_{key}_translation_gap": 0, f"{key}_max_mean_drift": 0, f"{key}_max_range_excess": 0}
            )
        evidence = {"preflight": proof, "input_sha256": "a" * 64}
        analysis.check_evidence(evidence, spec)
        for key, bad in (
            ("velocity", "forward"),
            ("velocity_xyz", [1, -0.5, 0.25]),
            ("steps", 31),
            ("provider", "guarded"),
            ("shift_xyz", [3, 15, 9]),
            ("rhs_evaluations", 66),
            ("observed_frames", 96),
            ("max_gap", 2e-11),
            ("public_max_mean_drift", 1.01e-12),
            ("generated_max_range_excess", 2e-12),
            ("max_generated_translation_gap", 1e-8),
        ):
            with self.subTest(key=key), self.assertRaises(ValueError):
                analysis.check_evidence({**evidence, "preflight": {**proof, key: bad}}, spec)
