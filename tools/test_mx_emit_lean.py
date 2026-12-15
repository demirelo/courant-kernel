"""Check that the exact-real proof follows the live generated Maxwell graph."""

from dataclasses import replace
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
import unittest

import mx_emit_lean
from mx_synthesis import mutate_graph, synthesize


THEOREMS = ("reconstruct_eq", "fluctuations_eq", "volume_eq", "euler_eq", "ssprk2_eq",
            "iterate_component_sum", "iterate_embed_characteristic_tvd")
AXIOMS = {"propext", "Classical.choice", "Quot.sound"}


class MaxwellLeanTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.graph = synthesize()
        cls.source = mx_emit_lean.render(cls.graph)

    def lean(self, source):
        with TemporaryDirectory(prefix="ck-mx-lean-") as folder:
            module = Path(folder) / "GeneratedMaxwell.lean"
            module.write_text(source, encoding="utf-8")
            result = subprocess.run(["lake", "env", "lean", "-DwarningAsError=true", str(module)],
                                    cwd=mx_emit_lean.ROOT, capture_output=True, text=True)
        return result.returncode, result.stdout + result.stderr

    def test_regenerated_proofs_and_transitive_axioms(self):
        self.assertEqual(self.source, mx_emit_lean.SOURCE.read_text(encoding="utf-8"))
        names = {f"CourantKernel.GeneratedMaxwell.{name}" for name in THEOREMS}
        lines = "\n".join(f"#print axioms {name}" for name in sorted(names))
        status, log = self.lean(self.source + "\n" + lines + "\n")
        self.assertEqual(status, 0, log)
        actual = {}
        for name, printed in re.findall(r"(?m)^'([^']+)' depends on axioms: \[([^\]]*)\]$", log):
            axioms = {item.strip() for item in printed.split(",")}
            self.assertLessEqual(axioms, AXIOMS, name)
            self.assertNotIn(name, actual)
            actual[name] = axioms
        self.assertEqual(set(actual), names)

    def test_each_live_graph_mutant_fails_its_real_identity(self):
        controls = {"axis": "reconstruct_eq", "sign": "reconstruct_eq", "pair": "reconstruct_eq",
                    "speed": "fluctuations_eq", "volume": "volume_eq",
                    "projection": "reconstruct_eq", "neighbor": "reconstruct_eq"}
        for kind, theorem in controls.items():
            with self.subTest(kind=kind):
                source = mx_emit_lean.render(mutate_graph(self.graph, kind))
                self.assertNotEqual(source, self.source)
                status, log = self.lean(source)
                self.assertNotEqual(status, 0)
                start = 1 + source[:source.index(f"theorem {theorem} ")].count("\n")
                following = source.index("\n\n", source.index(f"theorem {theorem} "))
                end = 1 + source[:following].count("\n")
                failures = re.findall(r"GeneratedMaxwell\.lean:(\d+):\d+: error: unsolved goals", log)
                self.assertTrue(any(start <= int(line) <= end for line in failures), log)

    def test_generated_source_rejects_structural_graph_errors(self):
        x, y = self.graph.axes
        stage = x.stage("reconstruct")
        first = stage.nodes[0]
        for kind, change in {
            "missing": replace(stage, nodes=stage.nodes[1:]),
            "duplicated": replace(stage, nodes=(first, *stage.nodes)),
            "mistyped": replace(stage, nodes=(replace(first, type="index"), *stage.nodes[1:])),
            "cyclic": replace(stage, nodes=(replace(first, op="neg", args=(first.name,)), *stage.nodes[1:])),
        }.items():
            with self.subTest(kind=kind):
                mutant = replace(self.graph, axes=(replace(x, stages=(change, *x.stages[1:])), y))
                with self.assertRaises(ValueError):
                    mx_emit_lean.render(mutant)


if __name__ == "__main__":
    unittest.main()
