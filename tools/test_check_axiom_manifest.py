#!/usr/bin/env python3

from __future__ import annotations

import shutil
import sys
import tempfile
import unittest
from pathlib import Path


TOOLS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS_DIR))

from check_axiom_manifest import (  # noqa: E402
    discover_public_theorems,
    manifest_declarations,
    verify_manifest,
)


REPOSITORY_ROOT = TOOLS_DIR.parent
CI_WORKFLOW = REPOSITORY_ROOT / ".github" / "workflows" / "ci.yml"


class AxiomManifestTests(unittest.TestCase):
    def test_current_repository_matches_manifest(self) -> None:
        self.assertEqual(verify_manifest(REPOSITORY_ROOT), [])
        self.assertEqual(len(discover_public_theorems(REPOSITORY_ROOT)), 129)
        self.assertEqual(len(manifest_declarations(REPOSITORY_ROOT)), 129)

    def test_new_public_theorem_requires_manifest_entry(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            shutil.copytree(REPOSITORY_ROOT / "CertifiedNumerics", root / "CertifiedNumerics")
            source = root / "CertifiedNumerics" / "Grid.lean"
            source.write_text(
                source.read_text(encoding="utf-8")
                + "\nnamespace CertifiedNumerics.GridOperator\ntheorem newly_added_public_theorem : True := by trivial\nend CertifiedNumerics.GridOperator\n",
                encoding="utf-8",
            )
            errors = verify_manifest(root)
        self.assertTrue(any("unmanifested public theorem" in error for error in errors))
        self.assertTrue(any("newly_added_public_theorem" in error for error in errors))

    def test_removed_manifest_entry_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            shutil.copytree(REPOSITORY_ROOT / "CertifiedNumerics", root / "CertifiedNumerics")
            manifest = root / "CertifiedNumerics" / "AxiomAudit.lean"
            text = manifest.read_text(encoding="utf-8")
            text = text.replace(
                "  CertifiedNumerics.Minmod.update_tvd\n", "", 1
            )
            manifest.write_text(text, encoding="utf-8")
            errors = verify_manifest(root)
        self.assertTrue(any("unmanifested public theorem" in error for error in errors))
        self.assertTrue(any("Minmod.update_tvd" in error for error in errors))

    def test_doc_comment_theorem_line_is_ignored(self) -> None:
        declarations = discover_public_theorems(REPOSITORY_ROOT)
        self.assertNotIn("CertifiedNumerics.Lanyon.LinearAdvection1D.340", declarations)
        self.assertIn(
            "CertifiedNumerics.Lanyon.LinearAdvection1D.fluxJump_eq_fluctuationSum",
            declarations,
        )

    def test_ci_runs_completeness_checker(self) -> None:
        workflow = CI_WORKFLOW.read_text(encoding="utf-8")
        self.assertIn("python3 tools/check_axiom_manifest.py", workflow)


if __name__ == "__main__":
    unittest.main()
