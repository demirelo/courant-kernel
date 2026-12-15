"""Replay and tamper with the archived advection cube accuracy evidence."""

from copy import deepcopy
import json
import math
import os
from pathlib import Path
import unittest

from audit import check_validation


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


class AuditReplay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        explicit = os.environ.get("CK_ADVECTION_VALIDATION")
        paths = ([Path(explicit)] if explicit else [HERE / "m4-max/validation.json",
                 ROOT.parents[1] / "work/advection-cube-sol-accuracy.json"])
        ledger = next((path for path in paths if path.is_file()), None)
        if ledger is None:
            if explicit:
                raise FileNotFoundError(explicit)
            raise unittest.SkipTest("No archived advection validation ledger available")
        cls.archive = json.loads(ledger.read_bytes())

    def mutated(self, change, error):
        changed = deepcopy(self.archive)
        change(changed)
        with self.assertRaisesRegex(ValueError, error):
            check_validation(changed)

    def test_original_and_in_memory_phase_keys(self):
        check_validation(self.archive)
        in_memory = deepcopy(self.archive)
        for row in in_memory["cases"] + in_memory["rational_cases"]:
            for provider in row["providers"].values():
                provider["phase_checks"] = {int(k): v for k, v in provider["phase_checks"].items()}
        for row in in_memory["rational_cases"]:
            for key in ("nonzero_slopes_xyz", "active_seams_xyz"):
                row[key] = tuple(row[key])
        check_validation(in_memory)

    def test_coverage_provider_selection_and_work(self):
        self.mutated(lambda a: a["cases"].pop(), "accuracy case count")
        self.mutated(lambda a: a["cases"].__setitem__(1, a["cases"][0]), "repeated accuracy case")
        self.mutated(lambda a: a["cases"][0]["providers"].pop("raw"), "provider coverage")
        self.mutated(lambda a: a["cases"][0]["providers"]["generated"].update(rhs_evaluations=31), "provider RHS count")
        self.mutated(lambda a: a.update(observed_frame_count=0), "total observed frame count")
        self.mutated(lambda a: a["cases"][0]["courant_sum"].__setitem__(1, 31), "exact Courant sum")

    def test_phase_bounds_and_aggregate_gates(self):
        for key, value, error in (("max_reference_gap", 1.1e-11, "phase reference error"),
                                  ("max_mean_drift", 1.1e-12, "phase mean drift"),
                                  ("max_range_excess", -1e-16, "phase range excess"),
                                  ("max_range_excess", math.nan, "finite number")):
            with self.subTest(key=key, value=value):
                self.mutated(lambda a: a["cases"][0]["providers"]["raw"]["phase_checks"]["2"].update({key: value}), error)
        self.mutated(lambda a: a["cases"][0]["providers"]["generated"]["phase_checks"].pop("2"), "phase coverage")
        self.mutated(lambda a: a["cases"][0]["providers"]["guarded"].update(max_mean_drift=1e-15), "Aggregate max_mean_drift")
        self.mutated(lambda a: a["cases"][0]["providers"]["raw"].update(plain_sha256="1" * 64), "output digests differ")

    def test_convergence_recomputed_with_portable_logarithm_tolerance(self):
        close = deepcopy(self.archive)
        result = close["convergence"]["forward"]["mixed"]["generated"]
        result["orders"][-1] = math.nextafter(result["orders"][-1], math.inf)
        result["last_refinement_order"] = result["orders"][-1]
        check_validation(close)
        self.mutated(lambda a: a["convergence"]["forward"]["patch"]["generated"]["orders"].__setitem__(-1, 2.5),
                     "refinement orders differ")

        def below_order(a):
            for method, values in a["convergence"]["forward"]["mixed"].items():
                values["errors"][-1] = 0.8 * values["errors"][1]
                rate = math.log2(values["errors"][1] / values["errors"][2])
                values["orders"][-1] = values["last_refinement_order"] = rate
                for row in a["cases"]:
                    if (row["n"], row["velocity"], row["name"]) == (64, "forward", "mixed"):
                        row["mean_absolute_errors"][method] = values["errors"][-1]

        self.mutated(below_order, "final refinement order misses")

    def test_rational_oracle_seams_and_mutations_are_replayed(self):
        self.mutated(lambda a: a["rational_cases"][0]["oracle_sha256"].__setitem__(2, "0" * 64), "oracle digest differs")
        self.mutated(lambda a: a["rational_cases"][-1]["active_seams_xyz"][0].__setitem__(2, 0), "rational witness active_seams")
        self.mutated(lambda a: a["rational_cases"][-2]["mutation_gaps"].update(seam=0.12), "mutation seam")

    def test_zero_identity_probe_bits_and_rollback(self):
        def change_identity(a):
            next(r for r in a["cases"] if r["velocity"] == "zero")["analytic_sha256"] = "1" * 64

        self.mutated(change_identity, "Zero velocity")
        self.mutated(lambda a: next(r for r in a["public_probes"] if r["case"] == "positive_zero").update(raw=[0.0, 0.0]),
                     "Incorrect zero-speed")

        def change_sign_bit(a):
            row = next(r for r in a["public_probes"] if r["case"] == "tiny_positive" and r["raw_bits"][0] == "0" * 16)
            row["raw"][0] = -0.0
            row["raw_bits"][0] = "8" + "0" * 15

        self.mutated(change_sign_bit, "nonzero-speed fluctuation bits")
        self.mutated(lambda a: a["isolated_zero"][1].update(raw_status=0), "zero-axis failure")
        self.mutated(lambda a: a["rollback"][0].update(output_unchanged=False), "overwrote caller data")


if __name__ == "__main__":
    unittest.main()
