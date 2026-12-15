"""Verify saved-output checks with small synthetic data and no solver calls."""

from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

import audit
import initial
import study


SMALL_GRIDS = (4, 8, 16, 32)


def synthetic_solver(_library, q, path):
    """Write a complete observer record and return independently shaped test fields."""
    n = len(q)
    path.write_text("".join(json.dumps({"step": i, "time": t}) + "\n" for i, t in enumerate((0., 0.25, 0.5))))
    out = q.copy()
    core = np.abs(np.arange(n) + 0.5 - n / 2) < n / 4
    out[..., audit.RHO] += np.where(core, 0.2 / n, -0.2 / n)
    if max(audit.half_turn(q)) > 0.0:
        out[0, 0, audit.ENERGY] += 2e-7
        out[-1, -1, audit.ENERGY] -= 2e-7
    observed = {"last_step": 2, "last_time": 0.5}
    report = study.mhd2.Report(2, 0, 0, 8, 0.01, 0.01, 0.35)
    return 0, out, report, (0.25, np.ascontiguousarray(q[..., (audit.BX, audit.BY, audit.PSI)])), observed


def save_build(path):
    evidence = {"sources": {name: audit.digest(audit.ROOT / name) for name in sorted(audit.BUILD_SOURCES)},
                "compiler_flags": list(study.mhd2.FLAGS), "link_flags": ["-dynamiclib", "-lm"],
                "byteorder": audit.sys.byteorder, "library_sha256": "a" * 64, "compiler_command": "clang",
                "target": "synthetic", "system": "synthetic", "machine": "synthetic", "python_version": "synthetic",
                "numpy_version": "synthetic", "compiler_version": ["synthetic"]}
    study.write_json(path, evidence)


def save_study(root, solver):
    save_build(root / "build.json")
    with patch.object(study, "solve", new=solver), redirect_stdout(StringIO()):
        result = study.run_study(None, root, initial.initial_state, SMALL_GRIDS, audit.SEEDS)
    summary = study.summarize(*result, root) | {"grids": list(SMALL_GRIDS)}
    study.write_json(root / "summary.json", summary)
    return summary


def cli_audit(root, filename="audit.json"):
    out = root / filename
    with redirect_stdout(StringIO()), redirect_stderr(StringIO()):
        status = audit.main([str(root), "--out", str(out)])
    return status, audit.read_json(out)


class RoundingAudit(unittest.TestCase):
    def test_ulp_and_frequency_controls(self):
        q, ledger = initial.initial_state(8)
        checks = audit.check_initial(q)
        p = ((5 / 3 - 1) * audit.energies(q)[-1]).min()
        self.assertTrue(all(audit.verify_enclosure_record(ledger, q, checks, float(p)).values()))
        corrupted = q.copy()
        corrupted[0, 0, audit.RHO] = np.nextafter(corrupted[0, 0, audit.RHO], np.inf)
        with self.assertRaisesRegex(ValueError, "cell mean bits differ"):
            audit.check_initial(corrupted)
        corrupted = q.copy()
        corrupted[..., audit.BY] = -q[..., audit.BX].T
        with self.assertRaisesRegex(ValueError, "cell mean bits differ"):
            audit.check_initial(corrupted)

    def test_seed_and_non_energy_controls(self):
        original = audit.analytic_initial(8)
        seed = audit.SEEDS[0]
        altered, _ = study.perturb(original, seed)
        self.assertEqual(audit.check_perturbation(altered, original, seed)["one_ulp_cells"], 64)
        with self.assertRaisesRegex(ValueError, "Wrong seed"):
            audit.check_perturbation(altered, original, audit.SEEDS[1])
        altered[0, 0, audit.PSI] = -0.0
        with self.assertRaisesRegex(ValueError, "non-energy component"):
            audit.check_perturbation(altered, original, seed)

    def test_audit_replays_summary_and_preserves_physical_failure(self):
        grids = (4, 8, 16, 32)
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            save_build(root / "build.json")
            with patch.object(study, "solve", new=synthetic_solver), redirect_stdout(StringIO()):
                result = study.run_study(None, root, initial.initial_state, grids, audit.SEEDS)
            summary = study.summarize(*result, root) | {"grids": list(grids)}
            study.write_json(root / "summary.json", summary)
            with patch.object(audit, "GRIDS", new=grids):
                replay = audit.audit(root)
                self.assertTrue(replay["audit_pass"])
                self.assertTrue(replay["recomputed_summary"]["designate_rounded_reference_input"])
                self.assertFalse(replay["recomputed_summary"]["both_tested_perturbations_pass"])
                self.assertEqual(replay["cases"][-1]["gate_failures"], ["half-turn symmetry"])
                self.assertGreater(max(replay["cases"][-1]["sensitivity_input_vs_direct"]["max_abs_by_component"]), 0)
                self.assertTrue(math.isclose(replay["density_refinement_orders"][0]["observed_density_order"], 1.0))
                self.assertEqual(len(replay["cases"]), 6)

                case_file = root / "rounded-4/record.json"
                pristine = audit.read_json(case_file)
                for label, gates in (("unknown", pristine["gates"] | {"new positivity": True}),
                                     ("omitted", {k: v for k, v in pristine["gates"].items()
                                                  if k != "half-turn symmetry"})):
                    with self.subTest(label=label):
                        case_file.write_text(json.dumps(pristine | {"gates": gates}))
                        summary["rounded"][0]["sha256"] = audit.digest(case_file)
                        (root / "summary.json").write_text(json.dumps(summary))
                        with self.assertRaisesRegex(ValueError, "Wrong keys in gates"):
                            audit.audit(root)

    def test_report_retains_failed_native_attempt(self):
        def stopped(_library, q, path):
            path.write_text('{"step":0,"time":0.0}\n{"step":1,"time":0.1}\n')
            return 5, None, None, None, {"last_step": 1, "last_time": 0.1}

        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            q, evidence = initial.initial_state(8)
            with patch.object(study, "solve", new=stopped), redirect_stdout(StringIO()):
                directory, _ = study.run_case(None, root, q, evidence)
            case, _, result = audit.load_case(directory, 8, None)
            self.assertEqual(case["native_status"], 5)
            self.assertFalse(case["gates_pass"])
            self.assertEqual(case["observed"], {"last_step": 1, "last_time": 0.1})
            self.assertIn("native solve", case["gate_failures"])
            self.assertIsNone(result)

    def test_full_replay_retains_drift_restriction_and_failed_sensitivity(self):
        def archive_solver(library, q, path):
            if path.parent.name == f"sensitivity-{audit.SEEDS[0]}":
                path.write_text('{"step":0,"time":0.0}\n{"step":1,"time":0.1}\n')
                return 5, None, None, None, {"last_step": 1, "last_time": 0.1}
            result = synthetic_solver(library, q, path)
            final = result[1]
            if path.parent.name.startswith("rounded-"):
                final[..., audit.RHO] = q[..., audit.RHO]
            if path.parent.name == "rounded-8":
                final[..., audit.ENERGY] += 2e-9
            return result

        with TemporaryDirectory() as tmp, patch.object(audit, "GRIDS", new=SMALL_GRIDS):
            root = Path(tmp)
            save_study(root, archive_solver)
            replay = audit.audit(root)
            status, stored = cli_audit(root)
            self.assertEqual(status, 0)
            self.assertEqual(replay, stored)
            self.assertTrue(replay["audit_pass"])
            self.assertEqual(replay["cases"][1]["gate_failures"], ["conserved integral"])
            decisions = replay["recomputed_summary"]
            self.assertEqual([gap["density_l1"] for gap in decisions["density_restriction"]], [0., 0., 0.])
            self.assertFalse(decisions["density_restriction_decreases"])
            self.assertFalse(decisions["designate_rounded_reference_input"])
            self.assertFalse(decisions["both_tested_perturbations_pass"])
            self.assertEqual(replay["cases"][-2]["native_status"], 5)
            self.assertIn("native solve", replay["cases"][-2]["gate_failures"])
            self.assertIsNone(replay["cases"][-2]["comparison"]["output_vs_rounded"])

    def test_divergence_gate_applies_at_frozen_finest_grid_only(self):
        q = audit.analytic_initial(16)
        output = q.copy()
        output[..., audit.BX] = 0.125 * np.sin(2 * math.pi * np.arange(16) / 16)
        output[..., audit.BY] = 0.0
        previous = np.ascontiguousarray(q[..., (audit.BX, audit.BY, audit.PSI)])
        values, extra = audit.final_metrics(q, output, previous, 0.25)
        values.update(min_density=0.1, min_pressure=0.1)
        self.assertGreater(values["normalized_div_b"], 0.1)
        key = "normalized divergence at 1024²"
        self.assertTrue(audit.original_gates(512, values, extra)[key])
        self.assertFalse(audit.original_gates(1024, values, extra)[key])
        values["normalized_div_b"] = 0.1
        self.assertFalse(audit.original_gates(1024, values, extra)[key])
        values["normalized_div_b"] = math.nextafter(0.1, 0.0)
        self.assertTrue(audit.original_gates(1024, values, extra)[key])

    def test_drift_disagreement_retains_competing_gate_values(self):
        start = [0.0] * 9
        original = {"conserved_abs_drift": start[:8] + [1.1e-9]}
        stable = {"stable_integral_abs_drift": start[:8] + [0.9e-9]}
        with self.assertRaisesRegex(audit.Contradiction, "integral gate disagree") as caught:
            audit.original_gates(1024, original, stable)
        self.assertFalse(caught.exception.observed["original_gate"])
        self.assertTrue(caught.exception.observed["stable_gate"])
        self.assertEqual(caught.exception.observed["original_integral_abs_drift"][-1], 1.1e-9)

    def test_invalid_archives_exit_two_and_retain_all_case_evidence(self):
        for contradiction in ("density", "cfl", "drift"):
            with self.subTest(contradiction=contradiction), TemporaryDirectory() as tmp, patch.object(audit, "GRIDS", new=SMALL_GRIDS):
                root = Path(tmp)
                summary = save_study(root, synthetic_solver)
                directory = root / "rounded-4"
                record_path = directory / "record.json"
                record = audit.read_json(record_path)
                if contradiction == "density":
                    raw = directory / "final.npy"
                    out = np.load(raw, allow_pickle=False)
                    out[0, 0, audit.RHO] = -1.0
                    np.save(raw, out, allow_pickle=False)
                    record["files"][raw.name] = audit.digest(raw)
                    record["final_sha256"] = audit.array_digest(out)
                    key, text = "minimum_density", "nonpositive density"
                elif contradiction == "cfl":
                    record["metrics"]["max_stage_cfl"] = 0.451
                    key, text = "recorded_max_stage_cfl", "Courant sum exceeds"
                else:
                    record["metrics"]["conserved_abs_drift"][-1] = 2e-9
                    key, text = "claimed_conserved_abs_drift", "conserved_abs_drift"
                record_path.write_text(json.dumps(record))
                summary["rounded"][0]["sha256"] = audit.digest(record_path)
                (root / "summary.json").write_text(json.dumps(summary))
                status, report = cli_audit(root)
                self.assertEqual(status, 2)
                self.assertFalse(report["audit_pass"])
                self.assertNotIn("recomputed_summary", report)
                self.assertEqual(report["error_case"], "rounded-4/record.json")
                self.assertIn(text, report["error"])
                observed = report["observed_error_values"]
                self.assertIn(key, observed)
                if contradiction == "drift":
                    self.assertEqual(observed[key], record["metrics"]["conserved_abs_drift"])
                    q = np.load(directory / "initial.npy", allow_pickle=False)
                    out = np.load(directory / "final.npy", allow_pickle=False)
                    drift = np.abs(out.mean(axis=(0, 1)) - q.mean(axis=(0, 1))).tolist()
                    self.assertEqual(observed["recomputed_conserved_abs_drift"], drift)
                    self.assertNotEqual(drift, observed[key])
                self.assertNotIn("cases", report)
                self.assertEqual(len(report["unverified_cases"]), 6)
                failed = report["unverified_cases"][0]
                self.assertEqual(failed["sha256"], audit.digest(record_path))
                self.assertEqual(failed["recorded"]["gate_failures"], record["gate_failures"])
                self.assertEqual(failed["raw_files"]["final.npy"]["sha256"], audit.digest(directory / "final.npy"))

    def test_cli_retains_raw_drift_disagreement_at_the_threshold(self):
        def near_limit(library, q, path):
            result = synthetic_solver(library, q, path)
            if path.parent.name != "rounded-8":
                return result
            out = result[1]
            raw = q[..., audit.ENERGY]
            original_before = q.mean(axis=(0, 1))[audit.ENERGY]
            stable_before = math.fsum(raw.flat) / raw.size
            for offset in range(-512, 513):
                out[..., audit.ENERGY] = raw + (1e-9 + offset * 1e-18)
                original_after = out.mean(axis=(0, 1))[audit.ENERGY]
                stable_after = math.fsum(out[..., audit.ENERGY].flat) / raw.size
                if (abs(original_before - original_after) <= 1e-9) != (abs(stable_before - stable_after) <= 1e-9):
                    return result
            self.fail("Synthetic archive did not bracket the drift threshold")

        with TemporaryDirectory() as tmp, patch.object(audit, "GRIDS", new=SMALL_GRIDS):
            root = Path(tmp)
            save_study(root, near_limit)
            status, report = cli_audit(root)
            self.assertEqual(status, 2)
            self.assertFalse(report["audit_pass"])
            self.assertEqual(report["error_case"], "rounded-8/record.json")
            self.assertEqual(len(report["unverified_cases"]), 6)
            evidence = report["observed_error_values"]
            self.assertNotEqual(evidence["original_gate"], evidence["stable_gate"])
            self.assertIn("original_integral_abs_drift", evidence)
            self.assertIn("stable_integral_abs_drift", evidence)

    def test_accepted_step_log_rejects_skip_and_wrong_final_time(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp) / "steps.jsonl"
            p.write_text('{"step":0,"time":0.0}\n{"step":2,"time":0.5}\n')
            with self.assertRaisesRegex(ValueError, "reordered"):
                audit.schedule(p, complete=True)
            p.write_text('{"step":0,"time":0.0}\n{"step":1,"time":0.2}\n')
            with self.assertRaisesRegex(ValueError, "final time"):
                audit.schedule(p, complete=True)
            self.assertEqual(audit.schedule(p, complete=False)["last_time"], 0.2)

    def test_archive_array_and_json_controls(self):
        with TemporaryDirectory() as tmp:
            p = Path(tmp) / "state.npy"
            np.save(p, np.zeros((4, 4, 9)))
            with p.open("ab") as stream:
                stream.write(b"extra bytes")
            with self.assertRaisesRegex(ValueError, "Trailing bytes"):
                audit.load_array(p, (4, 4, 9))
        for text in ('{"step":0,"step":1}', '{"step":0,"time":1e999}', '{"step":0,"time":NaN}'):
            with self.subTest(text=text), self.assertRaises(ValueError):
                audit.json_parse(text)


if __name__ == "__main__":
    unittest.main()
