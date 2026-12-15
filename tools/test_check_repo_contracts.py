#!/usr/bin/env python3

from __future__ import annotations

import re
import shutil
import sys
import tempfile
import unittest
from pathlib import Path


TOOLS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS_DIR))

from check_repo_contracts import FROZEN_BUNDLES, main, verify_contracts  # noqa: E402


REPOSITORY_ROOT = TOOLS_DIR.parent
CI_WORKFLOW = REPOSITORY_ROOT / ".github" / "workflows" / "ci.yml"


class ContractAttestationTests(unittest.TestCase):
    def test_current_repository_matches_every_frozen_bundle(self) -> None:
        self.assertEqual(verify_contracts(REPOSITORY_ROOT), [])
        self.assertEqual(len(FROZEN_BUNDLES), 19)

    def test_changed_bundle_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            fixture_root = Path(temporary_directory)
            shutil.copytree(REPOSITORY_ROOT / "specs", fixture_root / "specs")
            bundle_path = fixture_root / next(iter(FROZEN_BUNDLES))
            bundle_path.write_bytes(bundle_path.read_bytes() + b"\nchanged fixture\n")

            errors = verify_contracts(fixture_root)
            command_status = main(["--root", str(fixture_root)])

        self.assertEqual(len(errors), 1)
        self.assertIn("digest mismatch", errors[0])
        self.assertNotEqual(command_status, 0)

    def test_missing_bundle_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            fixture_root = Path(temporary_directory)
            (fixture_root / "specs").mkdir()

            errors = verify_contracts(fixture_root)

        self.assertEqual(len(errors), len(FROZEN_BUNDLES))
        self.assertTrue(
            all(error.startswith("missing frozen bundle:") for error in errors)
        )

    def test_ci_discovers_acceptance_modules_without_filename_list(self) -> None:
        workflow = CI_WORKFLOW.read_text(encoding="utf-8")

        self.assertIn(
            "find Tests -type f -name '*.lean' -print0 | sort -z",
            workflow,
        )
        self.assertIn('modules+=("$test_file")', workflow)
        self.assertIn('if [[ "${#modules[@]}" -eq 0 ]]', workflow)
        self.assertIn('build-args: "--wfail CourantKernel Tests"', workflow)
        self.assertIn('lake build --wfail --no-build CourantKernel.lean "${modules[@]}"', workflow)
        self.assertNotRegex(
            workflow,
            r"lake env lean -E warning Tests/\S+\.lean",
        )

    def test_ci_pins_actions_and_runs_required_gates(self) -> None:
        workflow = CI_WORKFLOW.read_text(encoding="utf-8")
        action_refs = re.findall(
            r"^\s*-\s+uses:\s+([^@\s]+)@([0-9a-f]{40})(?:\s+#.*)?$",
            workflow,
            re.MULTILINE,
        )

        self.assertEqual(
            [action for action, _ in action_refs],
            ["actions/checkout", "leanprover/lean-action"],
        )
        self.assertIn("python3 tools/check_repo_contracts.py", workflow)
        self.assertIn("lake build --wfail", workflow)
        self.assertIn("python3 experiments/reproduce.py --check", workflow)
        self.assertIn(
            "python3 -m unittest -v experiments/test_reproductions.py",
            workflow,
        )


if __name__ == "__main__":
    unittest.main()
