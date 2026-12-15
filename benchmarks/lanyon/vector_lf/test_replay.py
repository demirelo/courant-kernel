"""Tamper checks for offline archived-output replay."""

from copy import deepcopy
from fractions import Fraction
import gzip
import math
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import replay
from replay import native_lf, run


def synthetic_vlasov(model, axis, left, right):
    """Supply exact fixture outputs without a shared library."""
    speed = Fraction(max(run.field.speed(model, axis, q) for q in (left, right)))
    lf, rf = (run.faces.physical(model, axis, q) for q in (left, right))
    left_flux = {key: float(lf[key][0]) for key in model.state}
    right_flux = {key: float(rf[key][0]) for key in model.state}
    minus, plus = {}, {}
    for key in model.state:
        jump = rf[key][0] - lf[key][0]
        difference = speed * (right[key] - left[key])
        minus[key] = float((jump - difference) / 2) if speed else math.nan
        plus[key] = float((jump + difference) / 2) if speed else math.nan
    return native_lf.Result(0, -float(speed), float(speed), minus, plus, left_flux, right_flux, False)


class ReplayDirectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model = native_lf.model_for("ElectrostaticVlasov", "es_vlasov_1x1v")
        generated = run.direction(cls.model, "x", lambda *args: synthetic_vlasov(cls.model, *args))
        cls.archived = replay.parse(replay.encode(generated))

    def test_replays_in_fixture_order_and_checks_branches(self):
        self.assertNotEqual(list(self.archived["pairs"]), list(run.field.pairs(self.model, "x")))
        with patch.object(native_lf, "Compiler", side_effect=AssertionError("Native call during replay")):
            generated = replay.direction_replay(self.model, "x", self.archived)
        self.assertEqual(run.summary(self.model, "x", generated)["raw_nonfinite"], 3)
        self.assertEqual(generated["lines"]["zero_speed"]["raw"]["nonfinite_faces"], list(range(8)))
        self.assertTrue(generated["lines"]["zero_speed"]["guarded"]["step"])

    def test_missing_probe_rejected(self):
        changed = deepcopy(self.archived)
        changed["pairs"].pop("zero_speed_equal")
        with self.assertRaisesRegex(ValueError, "probe identities"):
            replay.direction_replay(self.model, "x", changed)

    def test_wrong_recorded_fixture_rejected(self):
        changed = deepcopy(self.archived)
        changed["pairs"]["equal_positive"]["left"]["f"] = "1/8"
        with self.assertRaisesRegex(ValueError, "pair inputs"):
            replay.direction_replay(self.model, "x", changed)

    def test_conditional_guard_rejected_if_forged(self):
        changed = deepcopy(self.archived)
        changed["pairs"]["zero_speed_unequal"].pop("guarded")
        with self.assertRaisesRegex(ValueError, "regenerated direction"):
            replay.direction_replay(self.model, "x", changed)
        changed = deepcopy(self.archived)
        changed["pairs"]["positive_speed"]["raw"]["output"]["guarded"] = True
        with self.assertRaisesRegex(ValueError, "raw result status, shape or guard"):
            replay.direction_replay(self.model, "x", changed)

    def test_wrong_periodic_face_rejected(self):
        changed = deepcopy(self.archived)
        changed["lines"]["positive_speed"]["raw"]["faces"][7]["right"] = 7
        with self.assertRaisesRegex(ValueError, "raw face order"):
            replay.direction_replay(self.model, "x", changed)
        changed = deepcopy(self.archived)
        faces = changed["lines"]["positive_speed"]["raw"]["faces"]
        faces.append(deepcopy(faces[0]))
        with self.assertRaisesRegex(ValueError, "incomplete faces"):
            replay.direction_replay(self.model, "x", changed)

    def test_raw_line_output_perturbation_rejected(self):
        changed = deepcopy(self.archived)
        changed["lines"]["positive_speed"]["raw"]["faces"][0]["minus"]["f"] += 0.001
        with self.assertRaisesRegex(ValueError, "regenerated direction"):
            replay.direction_replay(self.model, "x", changed)

    def test_derived_signed_zero_change_rejected(self):
        changed = deepcopy(self.archived)
        output = changed["pairs"]["zero_speed_equal"]["ck"]["output"]
        output["speed1"] = -output["speed1"]
        with self.assertRaisesRegex(ValueError, "regenerated direction"):
            replay.direction_replay(self.model, "x", changed)


class ArchiveTrustTests(unittest.TestCase):
    def test_duplicate_keys_and_bare_nan_rejected(self):
        with self.assertRaisesRegex(ValueError, "Duplicate JSON"):
            replay.parse(b'{"x":1,"x":2}')
        with self.assertRaisesRegex(ValueError, "bare JSON"):
            replay.parse(b'{"x":NaN}')

    def test_gzip_content_binding(self):
        with TemporaryDirectory() as folder:
            folder = Path(folder)
            content = b'{"variant":{"axes":{}}}'
            meta = {"detail_sha256": run.digest(content)}
            (folder / "results.json").write_bytes(replay.encode(meta))
            (folder / "samples.json.gz").write_bytes(gzip.compress(content, mtime=0))
            self.assertEqual(replay.read_archive(folder), (meta, {"variant": {"axes": {}}}))
            (folder / "samples.json.gz").write_bytes(gzip.compress(content + b" ", mtime=0))
            with self.assertRaisesRegex(ValueError, "SHA-256 differs"):
                replay.read_archive(folder)

    def test_pin_source_and_adapter_digest_bound(self):
        pins = replay.pin_expectations()
        self.assertEqual(len(pins), 30)
        pin = next(p for p in pins if p.entry.variant == "maxwell_1d")
        link = ["-dynamiclib", "-lm"]
        build = pin.record() | {"adapter_sha256": run.digest(native_lf.adapter(pin).encode()),
                               "compile_flags": list(native_lf.FLAGS), "link_flags": link}
        replay.check_build(build, pin, link)
        for key in ("source_sha256", "git_blob_sha1", "adapter_sha256"):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "build and pin metadata"):
                replay.check_build({**build, key: "0" * len(build[key])}, pin, link)


if __name__ == "__main__":
    unittest.main()
