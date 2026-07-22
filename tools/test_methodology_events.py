#!/usr/bin/env python3

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path


TOOLS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(TOOLS_DIR))

from check_methodology_events import EXPECTED_GATES, validate_events  # noqa: E402


REPOSITORY_ROOT = TOOLS_DIR.parent
EVENTS = REPOSITORY_ROOT / "docs" / "methodology-events.jsonl"


class MethodologyEventTests(unittest.TestCase):
    def test_current_log_passes_and_covers_all_gates(self) -> None:
        self.assertEqual(validate_events(EVENTS), [])

    def test_malformed_json_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "events.jsonl"
            path.write_text("{not json}\n", encoding="utf-8")
            errors = validate_events(path)
        self.assertTrue(any("invalid JSON" in error for error in errors))
        self.assertTrue(any("missing methodology gate" in error for error in errors))

    def test_missing_and_duplicate_gate_are_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "events.jsonl"
            lines = EVENTS.read_text(encoding="utf-8").splitlines()
            lines.pop()
            lines.append(lines[0])
            path.write_text("\n".join(lines) + "\n", encoding="utf-8")
            errors = validate_events(path)
        self.assertTrue(any("duplicate gate" in error for error in errors))
        self.assertTrue(any("missing methodology gate: release_hygiene" in error for error in errors))

    def test_dashless_date_is_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "events.jsonl"
            lines = EVENTS.read_text(encoding="utf-8").splitlines()
            first = json.loads(lines[0])
            first["recorded_at"] = first["recorded_at"].replace("-", "")
            lines[0] = json.dumps(first)
            path.write_text("\n".join(lines) + "\n", encoding="utf-8")
            errors = validate_events(path)
        self.assertTrue(
            any("recorded_at must be YYYY-MM-DD" in error for error in errors)
        )

    def test_schema_and_required_fields_are_checked(self) -> None:
        with tempfile.TemporaryDirectory() as temporary_directory:
            path = Path(temporary_directory) / "events.jsonl"
            event = {
                "schema": "wrong",
                "event": "gate",
                "gate": EXPECTED_GATES[0],
                "result": "pass",
                "artifact": "x",
                "evidence": ["y"],
                "claim_boundary": "z",
                "recorded_at": "not-a-date",
                "private": "forbidden",
            }
            path.write_text(json.dumps(event) + "\n", encoding="utf-8")
            errors = validate_events(path)
        self.assertTrue(any("schema must be" in error for error in errors))
        self.assertTrue(any("unexpected fields" in error for error in errors))
        self.assertTrue(any("recorded_at must be" in error for error in errors))


if __name__ == "__main__":
    unittest.main()
