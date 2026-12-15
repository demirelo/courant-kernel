"""Replay the frozen untimed evidence and challenge the release gates."""

import json
import unittest
from pathlib import Path

import analysis
import audit
import machine
import protocol

FOLDER = Path(__file__).resolve().parent / "m4-max"


def read(name):
    return json.loads((FOLDER / (name + ".json")).read_bytes())


class Protocol(unittest.TestCase):
    def test_freeze(self):
        manifest = read("freeze")
        analysis.check_freeze(FOLDER, manifest)
        for k in ("native.py", "clock.c", "analysis.py", "timing.py"):
            self.assertIn("benchmarks/lanyon/viscous_grids/" + k, manifest["sources"])
        self.assertEqual(
            {(p["d"], p["n"]): p["steps"] for p in manifest["inputs"].values()},
            {(2, 64): 38, (2, 128): 112, (3, 32): 22, (3, 64): 57},
        )

    def test_schedule(self):
        seeds = set(protocol.SEEDS)
        for run in (1, 2):
            warm, pairs = protocol.schedule(run)
            self.assertEqual((len(warm), len(pairs)), (8, 192))
            self.assertEqual({w["variant"] for w in warm}, {25})
            for i, key in enumerate(protocol.CONDITIONS):
                trials = [r for r in pairs if tuple(r[k] for k in ("name", "d", "n", "path")) == key]
                self.assertEqual(sorted(r["variant"] for r in trials), list(range(24)))
                self.assertEqual(sum(r["first"] == "ck" for r in trials), 12)
                seeds.add(protocol.interval_seed(run, i))
        self.assertEqual(len(seeds), 18)

    def test_shifted_witnesses(self):
        inputs = read("freeze")["inputs"]
        spec = protocol.schedule(1)[1][0]
        proof = inputs[protocol.case_id(spec)]
        for key, value in [
            ("steps", 222),
            ("provider", "guarded"),
            ("time", 0),
            ("shift", 25),
            ("public_min_signed_cell", 0),
            ("generated_min_signed_cell", 0),
            ("generated_max_reference_field_gap", 1.2e-11),
            ("public_max_range_excess", 1.2e-11),
            ("public_min_signed_trace", 0),
            ("generated_max_signed_cell", 0.751),
            ("d", 1),
            ("generated_max_mean_drift", 1.2e-12),
            ("max_public_translation_gap", 1.2e-11),
        ]:
            with self.subTest(key=key), self.assertRaises(ValueError):
                analysis.check_evidence({**proof, key: value}, spec)

    def test_counts(self):
        build = read("freeze")["build"]
        for key in read("counts")["columns"]:
            counts = read("counts")
            counts["rows"][0]["observed"]["x"][key] -= 1
            with self.subTest(key=key), self.assertRaises(ValueError):
                machine.check_counts(counts, build)
        altered = read("freeze")
        altered["scratch"][0]["max_gaps"][4] = 1
        with self.assertRaises(ValueError):
            machine.check_machine(FOLDER, altered)

    def test_assembly(self):
        text = (FOLDER / "stages.s").read_text()
        normal = (FOLDER / "normal.s").read_text()
        for a, b, reason in [
            ("fdiv.2d", "fmul.2d", "sweep differs"),
            ("fmul.2d", "fmla.2d", "fused arithmetic"),
            ("fmul.2d", "fcmeq.2d", "inner call or guard"),
            ("blr\tx24", "blr\tx23", "timer must bracket"),
            ("clock_gettime", "clock_other", "timer must bracket"),
            ("add\tx9, x9, #0x25c", "add\tx9, x9, #0x258", "wrong stage address"),
        ]:
            wrong = b.join(text.rsplit(a, 1)) if a.startswith("blr") else text.replace(a, b, 1)
            self.assertNotEqual(text, wrong)
            with self.subTest(op=a), self.assertRaisesRegex(ValueError, reason):
                machine.inspect_text(wrong, normal)

        with self.assertRaisesRegex(ValueError, "transverse diagnostic changed compiled code"):
            machine.inspect_text(text, normal.replace("blr\tx24", "blr\tx23"))
        with self.assertRaisesRegex(ValueError, "sweep order"):
            machine.inspect_text(
                text.replace("bl\t_ck_viscous_grids_2d_raw_x_sweep", "bl\t_ck_viscous_grids_2d_raw_y_sweep"),
                normal,
            )

    def test_accuracy(self):
        for path, value in [
            (("cases", 0, "providers", "generated", "phase_checks", "2", "count"), 0),
            (("cases", 5, "providers", "raw", "min_signed_cell"), 0),
            (("cases", 9, "providers", "raw", "max_reference_field_gap"), 1),
            (("cases", 3, "final_analytic", "rounding_certified"), False),
            (("cases", 18, "initial_analytic", "fourier_tail_bound"), 1e-26),
            (("cases", 62, "final_analytic", "quadrature", 1, "gap"), 1e-12),
            (("continuous_pde_checks", 0, "samples", 1, "abs_residual_bound"), 0.5),
            (("rollback", 0, "output_unchanged"), False),
            (("convergence", 0, "orders", 1), 1.3),
            (("public_probes", "cases", 16, "raw_zero_pair_nan"), False),
            (("public_probes", "cases", 0, "providers", "raw", "gradient", 1), 92),
            (("rational_cases", 32, "mutations", "axis_z"), 0),
            (("rational_cases", 3, "oracle_sha256", 1), "f" * 64),
            (("rational_cases", 4, "step_bound", 0), 2),
        ]:
            data = read("validation")
            row = data
            for key in path[:-1]:
                row = row[key]
            row[path[-1]] = value
            with self.subTest(path=path), self.assertRaises(ValueError):
                audit.check_validation(data)


if __name__ == "__main__":
    unittest.main()
