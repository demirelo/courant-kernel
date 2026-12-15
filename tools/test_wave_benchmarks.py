"""Exercise the wave archive replay CLI against temporary copies of the evidence."""

from contextlib import ExitStack, contextmanager
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


ROOT = Path(__file__).resolve().parents[1]
CHECKER = Path("tools/check_wave_benchmarks.py")
INVENTORY = Path("benchmarks/lanyon/wave-index.json")
ARCHIVES = {
    "pulse": Path("benchmarks/lanyon/pulse/m4-max"),
    "maxwell": Path("benchmarks/lanyon/mx_generated/m4-max"),
    "burgers": Path("benchmarks/lanyon/bw_generated/m4-max"),
    "euler": Path("benchmarks/lanyon/ew_generated/m4-max"),
}
PUBLIC_ROWS = {
    "pulse-positive": ("pulse", "velocity", 1, "CK-adapted public components"),
    "pulse-negative": ("pulse", "velocity", -1, "CK-adapted public components"),
    "maxwell-diagonal": ("maxwell", "n", 100, "projected"),
    "maxwell-mixed": ("maxwell", "n", 64, "projected"),
    "burgers-sine-pre-shock": ("burgers", "case", "sine_pre_shock", "adapted"),
    "burgers-sine-shocked": ("burgers", "case", "sine_shocked", "adapted"),
    "burgers-pulse-before-fan": ("burgers", "case", "pulse_shock_before_fan", "adapted"),
    "burgers-pulse-after-fan": ("burgers", "case", "pulse_shock_after_fan", "adapted"),
    "euler-quadrant": ("euler", None, None, None),
}
ADAPTERS = {
    "pulse": "ck-adapted-public-pulse",
    "maxwell": "ck-characteristic-projected-public-maxwell",
    "burgers": "ck-zero-speed-guarded-public-burgers",
    "euler": "ck-explicit-sweep-public-euler",
}


def read_json(path):
    return json.loads(path.read_bytes())


def encoded(data):
    return (json.dumps(data, indent=2, allow_nan=False) + "\n").encode()


class WaveBenchmarksCLI(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temporary = TemporaryDirectory(prefix="ck-test-wave-replay-")
        cls.addClassCleanup(temporary.cleanup)
        cls.scratch = Path(temporary.name).resolve()
        cls.checkout = cls.scratch / "checkout"
        index = read_json(ROOT / INVENTORY)
        files = {CHECKER, INVENTORY}
        files.update(Path(name) for family in index["families"].values() for name in family["files"])
        for path in sorted(files):
            target = cls.checkout / path
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(ROOT / path, target)

    def command(self, *args):
        return subprocess.run([sys.executable, "-B", str(self.checkout / CHECKER), *map(str, args)],
                              cwd=self.scratch, text=True, capture_output=True, timeout=90, check=False)

    def assert_status(self, args, status):
        run = self.command(*args)
        self.assertEqual(run.returncode, status, f"stdout:\n{run.stdout}\nstderr:\n{run.stderr}")
        return run

    def assert_rejected(self, label):
        output = self.scratch / label
        self.assertFalse(output.exists())
        result = self.assert_status(["--output", output], 1)
        self.assertFalse(output.exists(), "Failed replay left output at the requested location")
        reasons = {
            "one-ulp-euler-order-median": "euler replay differs from archived statistics",
            "changed-generated-source": "Changed pinned file: solver/mx_generated.h",
            "raw-digest-changed": "Changed pinned file: benchmarks/lanyon/pulse/m4-max/run-1.json",
            "raw-summary-diverges": "changed historical measurements",
            "child-failed": "euler replay failed (exit 47)",
            "missing-raw-file": "Missing pinned file",
            "missing-raw-pair": "dropped pairs",
            "missing-public-condition": "burgers replay differs from archived statistics",
            "unknown-adapter": "Invalid condition, baseline or adapter",
            "wrong-baseline": "burgers replay differs from archived statistics",
            "failed-suite": "Pulse accuracy suite failed",
        }
        self.assertIn(reasons[label],result.stderr)
        return result

    @contextmanager
    def replace(self, relative, data):
        path = self.checkout / relative
        original = path.read_bytes()
        if data is None:
            path.unlink()
        else:
            path.write_bytes(data)
        try:
            yield
        finally:
            path.write_bytes(original)

    @contextmanager
    def edited_json(self, relative, edit, *, repin=False):
        document = read_json(self.checkout / relative)
        edit(document)
        replacement = encoded(document)
        with ExitStack() as edits:
            edits.enter_context(self.replace(relative, replacement))
            if repin:
                index = read_json(self.checkout / INVENTORY)
                owners = [f for f in index["families"].values() if relative.as_posix() in f["files"]]
                self.assertTrue(owners, f"Mutation target is outside the inventory: {relative}")
                for owner in owners:
                    owner["files"][relative.as_posix()] = hashlib.sha256(replacement).hexdigest()
                edits.enter_context(self.replace(INVENTORY, encoded(index)))
            yield

    def test_cli_writes_all_and_only_the_public_rows(self):
        output = self.scratch / "complete"
        self.assert_status(["--output", output], 0)
        self.assertEqual({p.name for p in output.iterdir()}, {"results.json", "README.md"})
        data = read_json(output / "results.json")
        self.assertEqual(data["schema_version"], 1)
        self.assertEqual(set(data["families"]), set(ARCHIVES))
        self.assertCountEqual([row["id"] for row in data["rows"]], PUBLIC_ROWS)
        table = (output / "README.md").read_text()
        self.assertEqual(sum(line.startswith("|") for line in table.splitlines()), len(PUBLIC_ROWS) + 2)
        for row in data["rows"]:
            family, key, value, baseline = PUBLIC_ROWS[row["id"]]
            self.assertEqual(row["family"], family)
            with self.subTest(condition=row["id"]):
                archive = read_json(self.checkout / ARCHIVES[family] / "paired.json")
                selected = archive if key is None else next(
                    pair for pair in archive["conditions"] if pair[key] == value and pair["baseline"] == baseline)
                self.assertEqual(row["decision"], selected["decision"])
                self.assertEqual(row["adapter"], ADAPTERS[family])
                self.assertIn(row["comparator"], table)
                self.assertIn(row["decision"], table)
                self.assertEqual(row["samples"]["processes"], 2)
                self.assertEqual(row["samples"]["pairs"], 8 if family == "euler" else 48)
                self.assertEqual(row["samples"]["per_order_in_each_process"], 2 if family == "euler" else 12)
                if family == "euler":
                    for name in ("median", "range", "order_medians", "paired_ratios", "loads"):
                        self.assertEqual(row["ratios"][name], selected[name])
                    self.assertIn("Euler timing drift", table)
                    self.assertEqual(row["numerical_checks"]["grids"], [100, 200, 400, 800])
                    self.assertIn(str(ARCHIVES[family] / "driver.s"), row["evidence"])
                else:
                    self.assertEqual(row["ratios"]["per_process"], selected["runs"])
                for field in ("proof_scope", "method_assumptions", "numerical_checks", "evidence"):
                    self.assertTrue(row[field], f"Missing {field} for {row['id']}")
                for relative in row["evidence"]:
                    self.assertTrue((self.checkout / relative).is_file(), f"Broken evidence path {relative}")
        self.assertEqual(set(data["unavailable"]), {"prompt generation", "budget and cost", "hosted solver execution",
                                                   "human or model judging", "unobserved tasks"})
        self.assertIn("cannot authenticate a different checkout", data["trust_boundary"])

    def test_numerical_failure(self):
        path = ARCHIVES["pulse"] / "reproducibility.json"
        with self.edited_json(path, lambda doc: doc["suite"]["data"].update(passed=False), repin=True):
            self.assert_rejected("failed-suite")

    def test_usage_and_existing_output(self):
        self.assert_status([], 2)
        output = self.scratch / "already-present"
        output.mkdir()
        sentinel = output / "keep.txt"
        sentinel.write_text("keep\n")
        self.assert_status(["--output", output], 2)
        self.assertEqual(list(output.iterdir()), [sentinel])
        self.assertEqual(sentinel.read_text(), "keep\n")

    def test_changed_measurement_is_rejected_even_if_inventory_is_updated(self):
        relative = ARCHIVES["pulse"] / "run-1.json"

        def change(data):
            for pair in data["pairs"]:
                pair["ck"]["ns"] += 7_000_000

        with self.edited_json(relative, change):
            self.assert_rejected("raw-digest-changed")
        with self.edited_json(relative, change, repin=True):
            digest = hashlib.sha256((self.checkout / relative).read_bytes()).hexdigest()

            def update_paired_digest(data):
                data["raw_sha256"][0] = digest

            paired = ARCHIVES["pulse"] / "paired.json"
            with self.edited_json(paired, update_paired_digest, repin=True):
                self.assert_rejected("raw-summary-diverges")

    def test_lost_record_and_deleted_condition_are_rejected(self):
        raw = ARCHIVES["maxwell"] / "run-2.json"
        with self.replace(raw, None):
            self.assert_rejected("missing-raw-file")
        with self.edited_json(raw, lambda data: data["pairs"].pop(), repin=True):
            self.assert_rejected("missing-raw-pair")
        paired = ARCHIVES["burgers"] / "paired.json"

        def drop_adapted(data):
            i = next(i for i, row in enumerate(data["conditions"]) if row["baseline"] == "adapted")
            data["conditions"].pop(i)

        with self.edited_json(paired, drop_adapted, repin=True):
            self.assert_rejected("missing-public-condition")

    def test_unknown_adapter_and_changed_baseline_are_rejected(self):
        def change_adapter(data):
            data["families"]["maxwell"]["conditions"][0]["adapter"] = "unlisted-adapter"

        with self.edited_json(INVENTORY, change_adapter):
            self.assert_rejected("unknown-adapter")

        def change_baseline(data):
            row = next(row for row in data["conditions"] if row["baseline"] == "adapted")
            row["baseline"] = "shared"

        with self.edited_json(ARCHIVES["burgers"] / "paired.json", change_baseline, repin=True):
            self.assert_rejected("wrong-baseline")

    def test_altered_euler_statistics_are_rejected(self):
        def edits(data):
            data["order_medians"]["generated"] = math.nextafter(data["order_medians"]["generated"], math.inf)

        with self.edited_json(ARCHIVES["euler"] / "paired.json", edits, repin=True):
            self.assert_rejected("one-ulp-euler-order-median")

    def test_changed_generated_source_is_rejected(self):
        source = Path("solver/mx_generated.h")
        changed = (self.checkout / source).read_bytes() + b"\n/* altered temporary source */\n"
        with self.replace(source, changed):
            self.assert_rejected("changed-generated-source")

    def test_failed_child_leaves_no_partial_bundle(self):
        source = (self.checkout / CHECKER).read_text()
        marker = self.scratch / "child-failed.txt"
        main_guard = re.search(r"(?m)^if __name__ == [\"']__main__[\"']:", source)
        self.assertIsNotNone(main_guard, "Cannot inject the isolated child failure")
        override = ("if '--replay-family' in __import__('sys').argv and 'euler' in __import__('sys').argv:\n"
                    f"    __import__('pathlib').Path({str(marker)!r}).write_text(str(__import__('pathlib').Path.cwd()))\n"
                    "    raise SystemExit(47)\n\n")
        source = source[:main_guard.start()] + override + source[main_guard.start():]
        with self.replace(CHECKER, source.encode()):
            run = self.assert_rejected("child-failed")
        self.assertIn("euler replay failed (exit 47)", run.stderr)
        self.assertTrue(marker.is_file(), "The isolated child did not run the injected failure")
        self.assertEqual(Path(marker.read_text()).resolve(), self.checkout)

    def test_output_failure_does_not_leave_a_bundle(self):
        parent = self.scratch / "blocked-parent"
        parent.write_text("invalid output parent\n")
        output = parent / "report"
        self.assert_status(["--output", output], 1)
        self.assertFalse(output.exists())
        self.assertEqual(parent.read_text(), "invalid output parent\n")


if __name__ == "__main__":
    unittest.main()
