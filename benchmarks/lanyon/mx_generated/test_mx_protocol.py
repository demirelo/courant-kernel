"""Check plan, code, evidence and ordering assumptions before and after timing."""

from copy import deepcopy
import unittest
import mx_protocol as p
import mx_audit as audit

ARCHIVE = p.HERE / "m4-max"


class Preflight(unittest.TestCase):
    def setUp(self):
        self.f = p.read(ARCHIVE / "freeze.json")

    def test_freeze(self):
        audit.check_freeze(ARCHIVE, self.f)
        for key in ("sources", "records", "build", "control", "assembly"):
            bad = deepcopy(self.f)
            if key == "build":
                bad[key]["command"].append("-ffast-math")
            elif key == "control":
                bad[key]["calls_rejected"] = False
            elif key == "assembly":
                bad[key]["addresses"]["generated"] = bad[key]["addresses"]["native"]
            else:
                bad[key].popitem()
            with self.subTest(key=key), self.assertRaises(ValueError):
                audit.check_freeze(ARCHIVE, bad)

    def test_negative_image(self):
        for k in ("source_sha256", "assembly_sha256"):
            wrong = deepcopy(self.f)
            wrong["control"][k] = "0" * 64
            with self.assertRaisesRegex(ValueError, "dispatch mutation drift"):
                audit.check_freeze(ARCHIVE, wrong)

    def test_linked_instructions(self):
        text = (ARCHIVE / "field.s").read_text()
        for before, after, reason in [
            ("cmp\tx8, x23", "cmp\tx8, x22", "operator dispatch"),
            ("bl\t_mx_fresh", "bl\t_free", "clock boundary"),
            ("stp\tx23, x8, [x19, #0x30]", "stp\tx22, x8, [x19, #0x30]", "plan allocation"),
            ("blr\tx8", "blr\tx7", "stage calls"),
            ("fmul.2d", "fmla.2d", "fused arithmetic"),
        ]:
            changed = text.replace(before, after)
            self.assertNotEqual(changed, text)
            with self.subTest(before=before), self.assertRaisesRegex(ValueError, reason):
                audit.inspect(changed, self.f["assembly"]["addresses"])
        for instr in ("br x5", "b 0x1000", "cbnz x9, 0x1000"):
            with self.assertRaises(ValueError):
                audit.analyze("0000000000000024 " + instr)

    def test_stage_changes(self):
        fields = p.catalogs(ARCHIVE, self.f)
        for mode in ("C", "Lean", "mutation", "missing", "pointer", "graph", "artifact"):
            x = p.read(p.HERE / "verification.json")
            case = x["cases"][0]
            if mode == "C":
                case["c_comparison"]["frames"][2]["generated_sha256"] = "0" * 64
            if mode == "Lean":
                case["lean_comparison"]["frames"][1]["lean_field_sha256"] = "0" * 64
            if mode == "mutation":
                x["mutations"].pop()
            if mode == "missing":
                x["cases"].pop()
            if mode == "pointer":
                case["generated"]["euler_calls"] -= 1
            if mode == "graph":
                x["graph_sha256"] = "0" * 64
            if mode == "artifact":
                x["sources_sha256"]["solver/mx_generated.h"] = "0" * 64
            with self.subTest(mode=mode), self.assertRaises(ValueError):
                audit.check_evidence(x, fields)

    def test_shifts(self):
        for n in (64, 100):
            items = [bytes([i]) * 48 for i in range(n)]
            state = b"".join(items) * n
            for j in [*range(24), 25]:
                self.assertEqual(p.shift(state, n, j), b"".join(items[-j:] + items[:-j]) * n)
            with self.assertRaises(ValueError):
                p.shift(state, n, 24)

    def test_schedule(self):
        for run in (1, 2):
            warm, pairs = p.schedule(run)
            self.assertEqual((len(warm), len(pairs)), (4, 96))
            for condition in p.CONDITIONS:
                rows = [r for r in pairs if (r["n"], r["baseline"]) == condition]
                self.assertEqual(sorted(r["shift"] for r in rows), list(range(24)))
                self.assertEqual(sum(r["first"] == "ck" for r in rows), 12)

    def test_synthetic_verdicts(self):
        for ratio, expected in [
            (1, "Match"),
            (None, "Inconclusive"),
            (1.2, "CK faster"),
            (0.8, "Baseline faster"),
            ("same", "Code identity"),
        ]:
            f = deepcopy(self.f)
            for key in ("native", "projected"):
                f["assembly"]["identity"][key] = ratio == "same"
                f["assembly"]["merged"][key] = key == "native" and ratio == "same"
            reports = []
            for i in (1, 2):
                rows = []
                for job in p.schedule(i)[1]:
                    k = ratio if ratio and ratio != "same" else (1.1 if job["first"] == "ck" else 0.9)
                    rows.append({**job, "ck": {"ns": 1000000}, "other": {"ns": round(k * 1000000)}})
                reports.append({"pairs": rows})
            result = p.decisions(reports, f)
            for c in result["conditions"]:
                self.assertEqual(c["decision"], expected)
                for row in c["runs"]:
                    self.assertEqual("interval_95" in row, ratio != "same")
                    self.assertIn("baseline_first", row)


class Results(unittest.TestCase):
    def test_decisions(self):
        self.assertEqual(p.replay(ARCHIVE), p.read(ARCHIVE / "paired.json"))

    def test_failures(self):
        freeze = p.read(ARCHIVE / "freeze.json")
        fields = p.catalogs(ARCHIVE, freeze)
        checksum = p.sha(ARCHIVE / "freeze.json")
        for mode in (
            "missing",
            "order",
            "load",
            "done",
            "binary",
            "status",
            "symbol",
            "address",
            "plan",
            "ns",
            "input_sha256",
            "output_sha256",
        ):
            report = p.read(ARCHIVE / "run-1.json")
            if mode == "missing":
                report["pairs"].pop()
            elif mode == "order":
                report["pairs"].reverse()
            elif mode == "load":
                del report["load_before"]
            elif mode == "done":
                report["complete"] = False
            elif mode == "binary":
                report["library_sha256"] = "0" * 64
            else:
                report["pairs"][0]["other"][mode] = 123
            with self.subTest(mode=mode), self.assertRaises(ValueError):
                p.check_run(report, 1, freeze, checksum, fields)


if __name__ == "__main__":
    unittest.main()
