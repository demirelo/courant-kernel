"""Negative controls for paired timing, fixture coverage and endpoint checks."""

import struct
import sys
import tempfile
import unittest
from copy import deepcopy
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import bg_audit as audit
import bg_protocol as p
import dyadic


class ProtocolTests(unittest.TestCase):
    def setUp(self):
        self.case = "sine_shocked"
        self.spec = {"case": self.case, "baseline": "adapted", "shift": 17, "first": "other"}
        self.addresses = {"generated": 22, "native": 33, "adapted": 44}
        self.tables = {}
        self.row = dict(self.spec)
        for i, k in enumerate(("initial", "generated", "adapted")):
            self.tables[self.case, k] = b"".join(
                struct.pack("<d", float(j + i)) * (128 + bool(i)) for j in range(256)
            )

        def digest(k):
            return p.digest(p.batch(self.tables[self.case, k], 17))

        for a, k in [("ck", "generated"), ("other", "adapted")]:
            self.row[a] = {
                "ns": 1000000,
                "status": 0,
                "plan": p.plan(self.case),
                "checked": 128,
                "address": self.addresses[k],
                "symbol": p.SYMBOLS[k],
                "input_sha256": digest("initial"),
                "output_sha256": digest(k),
            }

    def test_all_batch_slots(self):
        table = self.tables[self.case, "generated"]
        for j in [*range(24), 128]:
            values = [x for (x,) in struct.iter_unpack("<d", p.batch(table, j))][::129]
            expected = [k + 1 for k in range(128, 256)] if j == 128 else [1 + (k + j) % 128 for k in range(128)]
            self.assertEqual(values, expected)
        with self.assertRaises(ValueError):
            p.batch(table, 24)

    def test_changed_endpoint_or_partial_validation(self):
        p.validate_pair(self.row, self.spec, self.tables, self.addresses)
        for key in ("ck", "other"):
            for field, bad in (
                ("ns", 499999),
                ("status", 1),
                ("address", 33),
                ("symbol", p.SYMBOLS["native"]),
                ("checked", 127),
                ("plan", p.plan("sine_pre_shock")),
                ("input_sha256", ""),
                ("output_sha256", ""),
            ):
                with self.subTest(key=key, field=field):
                    row = deepcopy(self.row)
                    row[key][field] = bad
                    with self.assertRaises(ValueError):
                        p.validate_pair(row, self.spec, self.tables, self.addresses)
        # Flip the low bit of the very first integrated boundary flux in this block.
        buf = bytearray(self.tables[self.case, "generated"])
        buf[(17 * 129 + 128) * 8] ^= 1
        self.tables[self.case, "generated"] = bytes(buf)
        with self.assertRaises(ValueError):
            p.validate_pair(self.row, self.spec, self.tables, self.addresses)

    def test_signed_zero(self):
        key = self.case, "generated"
        raw = bytearray(self.tables[key])
        pos = (17 * 129 + 128) * 8
        struct.pack_into("<d", raw, pos, 0.0)
        self.tables[key] = raw
        self.row["ck"]["output_sha256"] = p.digest(p.batch(raw, 17))
        p.validate_pair(self.row, self.spec, self.tables, self.addresses)
        struct.pack_into("<d", raw, pos, -0.0)
        with self.assertRaises(ValueError):
            p.validate_pair(self.row, self.spec, self.tables, self.addresses)

    def test_balanced_pairs(self):
        for run in (1, 2):
            warm, rows = p.schedule(run)
            self.assertEqual((len(warm), len(rows)), (8, 192))
            for name, key in p.CONDITIONS:
                subset = [r for r in rows if (r["case"], r["baseline"]) == (name, key)]
                self.assertEqual(sorted(r["shift"] for r in subset), list(range(24)))
                self.assertEqual(sum(r["first"] == "ck" for r in subset), 12)

    def test_dyadic(self):
        self.assertEqual(dyadic.check(), p.read(p.HERE / "dyadic.json"))

    def test_catalog_guards(self):
        folder = p.HERE / "m4-max"
        f = p.read(folder / "freeze.json")
        first = next(iter(p.CASES))
        with tempfile.TemporaryDirectory() as temp:
            tmp = Path(temp)
            for name in f["records"]:
                if name.endswith(".f64"):
                    (tmp / name).write_bytes((folder / name).read_bytes())
            for key, idx, error in (("initial", 1024, "amplitude"), ("generated", 0, "endpoint disagreement")):
                name = f"{key}-{first}.f64"
                raw = (folder / name).read_bytes()
                changed = bytearray(raw)
                struct.pack_into("<d", changed, idx, 0.75)
                (tmp / name).write_bytes(changed)
                forged = deepcopy(f)
                forged["records"][name] = p.digest(changed)
                with self.assertRaisesRegex(ValueError, error):
                    p.catalogs(tmp, forged)
                (tmp / name).write_bytes(raw)
            raw = struct.pack("<128d", 5e-324, *([0.0] * 127)) * 256
            name = f"initial-{first}.f64"
            (tmp / name).write_bytes(raw)
            f["records"][name] = p.digest(raw)
            with self.assertRaisesRegex(ValueError, "duplicate input"):
                p.catalogs(tmp, f)

    def test_stencil_and_accuracy_guards(self):
        folder = p.HERE / "m4-max"
        f = p.read(folder / "freeze.json")
        tables = p.catalogs(folder, f)
        for metric in ("mass", "box", "tv_rise"):
            rows = p.read(folder / "preflight.json")
            rows[0]["worst"][metric] = 2e-11
            with self.assertRaisesRegex(ValueError, "invariant"):
                audit.accuracy(rows, f["gaps"], tables)
        rows = p.read(folder / "preflight.json")
        next(r for r in rows if r["n"] == 512)["l1"] = 0.0003
        with self.assertRaisesRegex(ValueError, "refinement"):
            audit.accuracy(rows, f["gaps"], tables)
        code = (folder / "field.s").read_text()
        with self.assertRaisesRegex(ValueError, "fused arithmetic"):
            audit.inspect(code.replace("fmul", "fmadd"), f["assembly"]["addresses"])
        with self.assertRaisesRegex(ValueError, "missing loops"):
            audit.analyze("000000000000abcd ret", True)

        with self.assertRaisesRegex(ValueError, "external branch"):
            audit.analyze("0000000000001234 b 0xabcd", True)
        rows = p.read(folder / "preflight.json")
        rows[0]["linf"] += 0.05
        with self.assertRaisesRegex(ValueError, "historical accuracy"):
            audit.accuracy(rows, f["gaps"], tables)
        forged = deepcopy(f["assembly"]["addresses"])
        forged["generated"] = forged["native"]
        with self.assertRaisesRegex(ValueError, "symbol address"):
            audit.inspect(code, forged)
        for i, k in enumerate(("native", "adapted")):
            forged = deepcopy(f)
            forged["assembly"]["merged"][k] = True
            data = [p.read(folder / f"run-{j}.json") for j in (1, 2)]
            trial = p.decisions(data, forged)["conditions"][i]
            self.assertEqual(trial["decision"], "Code identity")
            self.assertNotIn("interval_95", trial["runs"][0])

    def test_frozen(self):
        folder = p.HERE / "m4-max"
        f = p.read(folder / "freeze.json")
        tables = audit.check_freeze(folder, f)
        report = p.read(folder / "run-1.json")
        checksum = p.sha(folder / "freeze.json")
        p.check_run(report, 1, f, checksum, tables)
        report["pairs"].pop()
        with self.assertRaisesRegex(ValueError, "dropped pairs"):
            p.check_run(report, 1, f, checksum, tables)
        rows = p.read(folder / "preflight.json")
        for key, val in [("fields", 0), ("calls", 1), ("gap", 2e-10), ("l1", 0.05)]:
            bad = deepcopy(rows)
            next(r for r in bad if r["n"] == 128)[key] = val
            with self.assertRaises(ValueError):
                audit.accuracy(bad, f["gaps"], tables)
        self.assertEqual(p.replay(folder), p.read(folder / "paired.json"))
