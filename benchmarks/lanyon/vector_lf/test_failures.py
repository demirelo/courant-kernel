"""Exercise failure retention and explicit audit gates without native calls."""
from contextlib import redirect_stdout
from dataclasses import replace
from fractions import Fraction
from io import StringIO
import math
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import vector_run as run
from checks import LINE_CONTROLS, check_line_controls


def synthetic(model, axis, left, right):
    module = run.field if model.kind == "vlasov" else run.gas
    speed = Fraction(run.endpoint_bound(model, axis, module, left, right))
    lf, rf = (run.faces.physical(model, axis, q) for q in (left, right))
    minus, plus = {}, {}
    for key in model.state:
        jump = rf[key][0] - lf[key][0]
        dissipation = speed * (right[key] - left[key])
        minus[key] = float((jump - dissipation) / 2) if speed else math.nan
        plus[key] = float((jump + dissipation) / 2) if speed else math.nan
    return run.native_lf.Result(0, -float(speed), float(speed), minus, plus,
                                {key: float(lf[key][0]) for key in model.state},
                                {key: float(rf[key][0]) for key in model.state}, False)


class DirectionFailures(unittest.TestCase):
    def setUp(self):
        self.model = run.native_lf.model_for("ElectrostaticVlasov", "es_vlasov_1x1v")
        self.calls = []

    def call(self, axis, left, right):
        self.calls.append((axis, left, right))
        return synthetic(self.model, axis, left, right)

    def check_coverage(self, record):
        self.assertEqual(len(self.calls), 64)
        self.assertEqual(len(record["pairs"]), 40)
        self.assertEqual(set(record["lines"]), {"positive_speed", "negative_speed", "zero_speed"})
        for line in record["lines"].values():
            self.assertEqual([(r["left"], r["right"]) for r in line["raw"]["faces"]],
                             [(i, (i + 1) % 8) for i in range(8)])

    def test_status_or_guard_failure_retains_original_fields(self):
        def broken(axis, left, right):
            result = self.call(axis, left, right)
            if len(self.calls) == 1:
                return replace(result, status=1)
            if len(self.calls) == 57:
                return replace(result, speed1=-1.0, speed2=1.0)
            return result

        record = run.direction(self.model, "x", broken)
        self.check_coverage(record)
        first = next(iter(record["pairs"].values()))["raw"]["output"]
        self.assertEqual(first["status"], 1)
        last = record["lines"]["zero_speed"]["raw"]["faces"]
        self.assertEqual(last[0]["speed2"], 1)
        self.assertTrue(math.isnan(last[-1]["plus"]["f"]))
        self.assertTrue(any("invalid predicate" in row["message"] for row in record["failures"]))
        self.assertTrue(any("raw stationary" in row["message"] for row in record["failures"]))
        self.assertEqual(set(record["controls"]), LINE_CONTROLS)
        with self.assertRaisesRegex(ValueError, "direction execution failures"):
            run.summary(self.model, "x", record)

    def test_native_call_exception_does_not_consume_future_faces(self):
        def broken(axis, left, right):
            result = self.call(axis, left, right)
            if len(self.calls) == 45:
                raise ArithmeticError("native interface failure")
            return result

        record = run.direction(self.model, "x", broken)
        self.check_coverage(record)
        faces = record["lines"]["positive_speed"]["raw"]["faces"]
        self.assertEqual(faces[4], {"left": 4, "right": 5})
        self.assertEqual(faces[5]["status"], 0)
        self.assertIsNone(record["controls"])
        self.assertIn(dict(stage="native_face", label="positive_speed/face4", type="ArithmeticError",
                           message="native interface failure"), record["failures"])

    def test_flux_mismatch_and_synthesis_exception_retain_raw_data(self):
        def broken(axis, left, right):
            result = self.call(axis, left, right)
            if len(self.calls) == 1:
                return replace(result, flux_left=result.flux_left | {"f": 81.0})
            return result

        with patch.object(run.synthesis, "synthesize", side_effect=OverflowError("no finite speed")):
            record = run.direction(self.model, "x", broken)
        self.check_coverage(record)
        self.assertEqual(next(iter(record["pairs"].values()))["raw"]["output"]["flux_left"]["f"], 81)
        self.assertTrue(any("physical flux failed" in row["message"] for row in record["failures"]))
        self.assertTrue(any(row["type"] == "OverflowError" for row in record["failures"]))
        self.assertTrue(all(outcome["detected"] for outcome in record["controls"].values()))

    def test_failed_control_is_kept_and_never_retried(self):
        outcomes = {label: {"detected": label != "step"} for label in LINE_CONTROLS}
        with patch.object(run.vector_step, "step_controls", return_value=outcomes) as controls:
            record = run.direction(self.model, "x", self.call)
        self.check_coverage(record)
        controls.assert_called_once()
        self.assertEqual(record["control_line"], "positive_speed")
        self.assertEqual(controls.call_args.args[2], record["lines"]["positive_speed"]["points"])
        self.assertEqual(record["controls"], outcomes)
        with self.assertRaisesRegex(ValueError, "line control missed: step"):
            run.summary(self.model, "x", record)

    def test_missing_extra_or_nonboolean_control_fails_closed(self):
        good = {label: {"detected": True} for label in LINE_CONTROLS}
        for evidence in (None, {}, good | {"extra": {"detected": True}}, good | {"step": {"detected": 1}}):
            with self.subTest(evidence=evidence), self.assertRaises(ValueError):
                check_line_controls(evidence)

    def test_gas_candidate_positivity_must_be_true(self):
        self.model = run.native_lf.model_for("CompressibleEuler", "isothermal_euler_1d")
        record = run.direction(self.model, "x", self.call)
        self.assertEqual(run.summary(self.model, "x", record)["ck_step_pass"], 1)
        record["lines"]["ordinary"]["ck"]["positivity"] = None
        with self.assertRaisesRegex(ValueError, "candidate step failure"):
            run.summary(self.model, "x", record)


class CollectionFailures(unittest.TestCase):
    def test_runner_continues_and_gate_records_bad_face_controls(self):
        entries, _ = run.native_lf.read_manifest()
        pins = []
        for entry in entries:
            if entry.kind != "C" or entry.repository not in run.COUNTS:
                continue
            model = run.native_lf.model_for(entry.repository, entry.variant)
            excluded = entry.variant == "compressible_euler_2d"
            pins.append(SimpleNamespace(entry=entry, model=model, axes=model.axes,
                                        classification="wave_propagation" if excluded else "standard_lf",
                                        record=lambda: dict(variant="compressible_euler_2d", axes=["x", "y"])))
        compiler = SimpleNamespace(provenance={}, compile=lambda pin: SimpleNamespace(metadata={}))
        direction_calls = []

        def capture_direction(model, axis, _call):
            key = (model.prefix, axis)
            direction_calls.append(key)
            if len(direction_calls) == 1:
                raise OverflowError("direction setup failed")
            return {"axis": axis, "pairs": {"synthetic": {"raw": {"output": 7}}}, "lines": {}}

        def summary(model, axis, evidence):
            run.require(not evidence.get("failures"), str(evidence.get("failures")))
            return dict(variant=model.prefix, axis=axis)

        bad_controls = {"baseline": []}
        with (patch.object(run, "sources", return_value={}),
              patch.object(run.native_lf, "inventory", return_value=pins),
              patch.object(run.native_lf, "Compiler", return_value=compiler),
              patch.object(run, "direction", side_effect=capture_direction),
              patch.object(run, "summary", side_effect=summary),
              patch.object(run.controls, "face_controls", return_value=bad_controls), redirect_stdout(StringIO())):
            result, details = run.run(None, None, None)
        self.assertEqual(len(direction_calls), 70)
        self.assertEqual(len(result["rows"]), 69)
        self.assertEqual(result["face_controls"], bad_controls)
        self.assertEqual(len(result["mismatches"]), 2)
        self.assertIn("direction setup failed", result["mismatches"][0][2])
        self.assertEqual(result["mismatches"][1][:2], ["face_controls", "all"])
        variant, axis = direction_calls[-1]
        self.assertEqual(details[variant]["axes"][axis]["pairs"]["synthetic"]["raw"]["output"], 7)


if __name__ == "__main__":
    unittest.main()
