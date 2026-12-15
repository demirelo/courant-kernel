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
        self.assertEqual(len(discover_public_theorems(REPOSITORY_ROOT)), 490)
        self.assertEqual(len(manifest_declarations(REPOSITORY_ROOT)), 490)

    def test_new_public_theorem_requires_manifest_entry(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            shutil.copytree(REPOSITORY_ROOT / "CourantKernel", root / "CourantKernel")
            source = root / "CourantKernel" / "Grid.lean"
            source.write_text(
                source.read_text(encoding="utf-8")
                + "\nnamespace CourantKernel.GridOperator\ntheorem newly_added_public_theorem : True := by trivial\nend CourantKernel.GridOperator\n",
                encoding="utf-8",
            )
            errors = verify_manifest(root)
        self.assertTrue(any("unmanifested public theorem" in error for error in errors))
        self.assertTrue(any("newly_added_public_theorem" in error for error in errors))

    def test_removed_manifest_entry_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            shutil.copytree(REPOSITORY_ROOT / "CourantKernel", root / "CourantKernel")
            manifest = root / "CourantKernel" / "AxiomAudit.lean"
            text = manifest.read_text(encoding="utf-8")
            text = text.replace(
                "  CourantKernel.Minmod.update_tvd\n", "", 1
            )
            manifest.write_text(text, encoding="utf-8")
            errors = verify_manifest(root)
        self.assertTrue(any("unmanifested public theorem" in error for error in errors))
        self.assertTrue(any("Minmod.update_tvd" in error for error in errors))

    def test_protected_and_attributed_theorems_are_discovered(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            shutil.copytree(REPOSITORY_ROOT / "CourantKernel", root / "CourantKernel")
            source = root / "CourantKernel" / "Grid.lean"
            source.write_text(
                source.read_text(encoding="utf-8")
                + "\nnamespace CourantKernel.GridOperator\n"
                + "protected theorem escaped_by_protected : True := by trivial\n"
                + "@[simp] theorem escaped_by_attribute : True := by trivial\n"
                + "end CourantKernel.GridOperator\n",
                encoding="utf-8",
            )
            declarations = discover_public_theorems(root)
            errors = verify_manifest(root)
        self.assertIn("CourantKernel.GridOperator.escaped_by_protected", declarations)
        self.assertIn("CourantKernel.GridOperator.escaped_by_attribute", declarations)
        self.assertTrue(any("escaped_by_protected" in error for error in errors))
        self.assertTrue(any("escaped_by_attribute" in error for error in errors))

    def test_private_theorems_are_excluded_from_public_surface(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            shutil.copytree(REPOSITORY_ROOT / "CourantKernel", root / "CourantKernel")
            source = root / "CourantKernel" / "Grid.lean"
            source.write_text(
                source.read_text(encoding="utf-8")
                + "\nnamespace CourantKernel.GridOperator\n"
                + "private theorem internal_helper : True := by trivial\n"
                + "end CourantKernel.GridOperator\n",
                encoding="utf-8",
            )
            declarations = discover_public_theorems(root)
            errors = verify_manifest(root)
        self.assertNotIn("CourantKernel.GridOperator.internal_helper", declarations)
        self.assertEqual(errors, [])

    def test_named_section_does_not_pop_enclosing_namespace(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            source_dir = root / "CourantKernel"
            source_dir.mkdir()
            (source_dir / "Shadow.lean").write_text(
                "namespace CourantKernel.Foo\n"
                "section Foo\n"
                "theorem inside_section : True := by trivial\n"
                "end Foo\n"
                "theorem after_section : True := by trivial\n"
                "end CourantKernel.Foo\n",
                encoding="utf-8",
            )
            declarations = discover_public_theorems(root)
        self.assertIn("CourantKernel.Foo.inside_section", declarations)
        self.assertIn("CourantKernel.Foo.after_section", declarations)
        self.assertNotIn("after_section", declarations)

    def test_comment_markers_inside_string_literals_are_ignored(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            source_dir = root / "CourantKernel"
            source_dir.mkdir()
            (source_dir / "Strings.lean").write_text(
                "namespace CourantKernel.Foo\n"
                'def marker : String := "contains /- and -- markers"\n'
                "theorem after_string : True := by trivial\n"
                "end CourantKernel.Foo\n",
                encoding="utf-8",
            )
            declarations = discover_public_theorems(root)
        self.assertIn("CourantKernel.Foo.after_string", declarations)

    def test_public_lemma_is_discovered(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            shutil.copytree(REPOSITORY_ROOT / "CourantKernel", root / "CourantKernel")
            source = root / "CourantKernel" / "Grid.lean"
            source.write_text(
                source.read_text(encoding="utf-8")
                + "\nnamespace CourantKernel.GridOperator\n"
                + "lemma escaped_by_lemma : True := trivial\n"
                + "end CourantKernel.GridOperator\n",
                encoding="utf-8",
            )
            declarations = discover_public_theorems(root)
            errors = verify_manifest(root)
        self.assertIn("CourantKernel.GridOperator.escaped_by_lemma", declarations)
        self.assertTrue(any("escaped_by_lemma" in error for error in errors))

    def test_in_combinator_and_unicode_declarations_do_not_escape(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            shutil.copytree(REPOSITORY_ROOT / "CourantKernel", root / "CourantKernel")
            source = root / "CourantKernel" / "Grid.lean"
            source.write_text(
                source.read_text(encoding="utf-8")
                + "\nnamespace CourantKernel.GridOperator\n"
                + "set_option autoImplicit false in axiom escaped_via_in_axiom : False\n"
                + "set_option autoImplicit false in theorem escaped_via_in_thm : True := trivial\n"
                + "theorem φ_unicode_named : True := trivial\n"
                + "end CourantKernel.GridOperator\n",
                encoding="utf-8",
            )
            declarations = discover_public_theorems(root)
            errors = verify_manifest(root)
        self.assertTrue(any("escaped_via_in_thm" in d for d in declarations))
        self.assertTrue(any("φ_unicode_named" in d for d in declarations))
        self.assertTrue(
            any("forbidden 'axiom'" in e and "escaped_via_in_axiom" in e for e in errors)
        )

    def test_axiom_declaration_is_forbidden(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            root = Path(temporary_directory)
            shutil.copytree(REPOSITORY_ROOT / "CourantKernel", root / "CourantKernel")
            source = root / "CourantKernel" / "Grid.lean"
            source.write_text(
                source.read_text(encoding="utf-8")
                + "\nnamespace CourantKernel.GridOperator\n"
                + "axiom sneaky_axiom : False\n"
                + "end CourantKernel.GridOperator\n",
                encoding="utf-8",
            )
            errors = verify_manifest(root)
        self.assertTrue(any("forbidden 'axiom'" in error and "sneaky_axiom" in error for error in errors))

    def test_doc_comment_theorem_line_is_ignored(self) -> None:
        declarations = discover_public_theorems(REPOSITORY_ROOT)
        self.assertNotIn("CourantKernel.Lanyon.LinearAdvection1D.340", declarations)
        self.assertIn(
            "CourantKernel.Lanyon.LinearAdvection1D.fluxJump_eq_fluctuationSum",
            declarations,
        )

    def test_ci_runs_completeness_checker(self) -> None:
        workflow = CI_WORKFLOW.read_text(encoding="utf-8")
        self.assertIn("python3 tools/check_axiom_manifest.py", workflow)


if __name__ == "__main__":
    unittest.main()
