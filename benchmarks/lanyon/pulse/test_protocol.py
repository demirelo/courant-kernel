"""Challenge the untimed freeze, shift ordering and compiled dispatch."""

import unittest
from copy import deepcopy
from pathlib import Path

import pulse_machine as machine
import pulse_protocol as p

HERE = Path(__file__).resolve().parent
FOLDER = HERE / "m4-max"


class Protocol(unittest.TestCase):
    def test_freeze(self):
        manifest = p.read(FOLDER / "freeze.json")
        p.check_freeze(FOLDER, manifest)
        self.assertEqual(len(manifest["fields"]), 6)
        for key in (
            "tools/pulse_c.py",
            "tools/pulse_graph.py",
            "tools/pulse_lean.py",
            "CourantKernel/Pulse.lean",
            "benchmarks/lanyon/pulse/batch.c",
        ):
            self.assertIn(key, manifest["sources"])

    def test_freeze_keys(self):
        for key in ("sources", "records", "fields", "build"):
            f = p.read(FOLDER / "freeze.json")
            if key == "build":
                f[key]["command"].append("-ffast-math")
            else:
                f[key].popitem()
            with self.subTest(key=key), self.assertRaises(ValueError):
                p.check_freeze(FOLDER, f)

    def test_first_solve_failure_retained(self):
        import ctypes as ct
        import json
        from types import SimpleNamespace
        import pulse_native as native

        f = p.read(FOLDER / "freeze.json")
        inputs, tables = p.catalogs(FOLDER, f)
        spec = next(job for job in p.schedule(1)[1] if job["first"] == "ck")

        def fail(solve, update, cfg, inp, out, rows, elapsed):
            rows[0].status = 5
            return 5

        lib = SimpleNamespace(ck_pulse_update=ct.c_void_p(9000), ck_pulse_batch=fail, ck_pulse_once=None)
        dest = []
        with self.assertRaisesRegex(ValueError, "bad plan"):
            native.batch_pair(lib, spec, inputs, tables, dest, f["assembly"]["addresses"])
        result = json.loads(json.dumps(dest, allow_nan=False))[0]["ck"]
        self.assertEqual((result["status"], result["failed_status"], result["failed_index"]), (5, 5, 0))

    def test_tail_calls(self):
        for op in ("b 0x1000", "br x9", "b _malloc", "cbz x9, 0x1000"):
            with self.subTest(op=op), self.assertRaises(ValueError):
                machine.calls("0000000000000024 " + op + "\n")

    def test_identity(self):
        f = p.read(FOLDER / "freeze.json")
        reports = [
            {"pairs": [{**r, "ck": {"ns": 100}, "other": {"ns": 101}} for r in p.schedule(i)[1]]}
            for i in (1, 2)
        ]
        for merged in (False, True):
            for k in p.BASELINES:
                f["assembly"]["identity"][k] = True
                f["assembly"]["merged"][k] = merged
            for item in p.estimates(reports, f)["conditions"]:
                self.assertEqual(
                    (item["identity"], item["merged"], item["decision"]), (True, merged, "Code identity")
                )
                for row in item["runs"]:
                    self.assertFalse({"interval_seed", "interval_95"}.intersection(row))

    def test_stored_step(self):
        import math

        machine.check_literals(p.PLAN)
        for key in ("dx", "dt", "scale"):
            with self.subTest(key=key), self.assertRaises(ValueError):
                machine.check_literals({**p.PLAN, key: math.nextafter(p.PLAN[key], 1.0)})

    def test_order(self):
        for run in (1, 2):
            warm, pairs = p.schedule(run)
            self.assertEqual((len(warm), len(pairs)), (4, 96))
            self.assertTrue(all(r["variant"] == 25 for r in warm))
            for key in p.CONDITIONS:
                trials = [r for r in pairs if (r["velocity"], r["baseline"]) == key]
                self.assertEqual(sum(r["first"] == "ck" for r in trials), 12)
                self.assertEqual(sorted(r["variant"] for r in trials), list(range(24)))

    def test_translations_and_ordering(self):
        shifts = [p.pulse(j) for j in range(64)]
        self.assertEqual(len(set(shifts)), 64)
        self.assertEqual(shifts, [p.rotate(shifts[0], j) for j in range(64)])
        batches = set()
        for j in [*range(24), 25]:
            got = p.shifted_block(b"".join(shifts), j)
            self.assertEqual(got, b"".join(shifts[(j + k) % 64] for k in range(512)))
            batches.add(p.digest(got))
        self.assertEqual(len(batches), 25)
        with self.assertRaises(ValueError):
            p.shifted_block(b"".join(shifts), 24)

    def test_dispatch_and_clock(self):
        text = (FOLDER / "pulse.s").read_text()
        f = p.read(FOLDER / "freeze.json")
        for old, new, reason in [
            ("blr\tx24", "blr\tx23", "clock calls"),
            ("cmp\tx26, #0x1ff", "cmp\tx26, #0x1fe", "batch dispatch"),
            ("cmp\tx8, x23", "cmp\tx8, x22", "update dispatch"),
            ("stp\tx21, x9, [x8, #0x48]", "stp\tx20, x9, [x8, #0x48]", "plan wiring"),
            ("fmul.2d", "fmla.2d", "fused arithmetic"),
        ]:
            mutated = text.replace(old, new)
            self.assertNotEqual(mutated, text)
            with self.subTest(old=old), self.assertRaisesRegex(ValueError, reason):
                machine.inspect(mutated, f["assembly"]["addresses"])
        for key in ("dead_control", "dispatch"):
            wrong = deepcopy(f)
            if key == "dispatch":
                wrong["dispatch"][0]["calls"] -= 1
            else:
                wrong[key]["callback_rejected"] = False
            with self.assertRaises(ValueError):
                machine.check(FOLDER, wrong)

    def test_common_graph_and_live_suite(self):
        record = p.read(FOLDER / "reproducibility.json")
        data = p.read(FOLDER / "accuracy.json")
        for mode in (
            "trial",
            "reproduction",
            "adulterated_plan",
            "missing_case",
            "shifted",
            "costs",
            "proof",
            "mutation",
            "flip_reference",
            "refresh_command",
            "empty",
            "bits",
            "axiom",
        ):
            altered = deepcopy(record)
            accuracy = deepcopy(data)
            if mode == "trial":
                altered["builds"].pop()
            elif mode == "empty":
                altered = {}
            elif mode == "proof":
                altered["builds"][0]["manifest"]["proof"]["standard"]["passed"] = False
            elif mode == "axiom":
                next(iter(altered["suite"]["manifest"]["proof"]["generated"]["axioms"].values())).append(
                    "sorryAx"
                )
            elif mode == "bits":
                accuracy[0]["plan"]["scale"] = -0.0
            elif mode == "refresh_command":
                for item in [*altered["builds"], altered["suite"]]:
                    item["manifest"]["toolchain"]["refresh_command"] = ["true"]
            elif mode in ("mutation", "flip_reference"):
                suite = altered["suite"]
                if mode == "mutation":
                    suite["data"]["mutations"]["slope"]["rejected"] = False
                else:
                    suite["data"]["mutations"]["stored_bit"]["references"]["lean"]["rejected"] = False
                entry = suite["manifest"]
                for key in ("artifacts", "reproducible_artifacts"):
                    entry[key]["suite.json"] = machine.hash_json(suite["data"])
                entry["reproduction_key"] = machine.hash_json(entry["reproducible_artifacts"])
            elif mode == "reproduction":
                altered["builds"][2]["manifest"]["reproduction_key"] = "f" * 64
            elif mode == "adulterated_plan":
                accuracy[0]["plan"]["steps"] -= 1
            elif mode == "missing_case":
                accuracy.pop()
            elif mode == "shifted":
                accuracy[0]["generated_sha256"] = "f" * 64
            else:
                altered["builds"][1]["costs"] = {}
            with self.subTest(mode=mode), self.assertRaises(ValueError):
                machine.check_reproduction(FOLDER, accuracy, altered)

    def test_negative_zero(self):
        cases = p.read(FOLDER / "reproducibility.json")["suite"]["data"]["cases"]
        r = next(c for c in cases if c["name"] == "zero_velocity")
        q = next(c for c in p.read(FOLDER / "accuracy.json") if c["name"] == "zero_velocity")
        r["velocity"] = -0.0
        r["plan_bits"]["negative_speed"] = 1 << 63
        machine.check_plan(q, r)
        for key in ("negative_speed", "positive_speed"):
            r["plan_bits"][key] ^= 1 << 63
            with self.assertRaisesRegex(ValueError, "plan bits"):
                machine.check_plan(q, r)
            r["plan_bits"][key] ^= 1 << 63

    def test_identity_uses_relative_branch_addresses(self):
        def loop(pc, reg="x0", delta=0):
            ops = ["nop"] * 64 + [f"cbnz\t{reg}, 0x{pc + 4 * i + delta:x}" for i in (3, 7, 11)] + ["ret"]
            return "".join(f"{pc + 4 * i:016x}\t{op}\n" for i, op in enumerate(ops))

        self.assertEqual(machine.normalized(loop(32)), machine.normalized(loop(128)))
        for other in (loop(128, "x1"), loop(128, delta=4)):
            self.assertNotEqual(machine.normalized(loop(32)), machine.normalized(other))


if __name__ == "__main__":
    unittest.main()
