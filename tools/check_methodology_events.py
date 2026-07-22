#!/usr/bin/env python3
"""Validate the de-identified, append-only methodology gate log."""

from __future__ import annotations

import argparse
import json
import re
from datetime import date
from pathlib import Path


SCHEMA = "courant-kernel.audit.v1"
DATE_RE = re.compile(r"\d{4}-\d{2}-\d{2}")
EXPECTED_GATES = (
    "statement_signoff",
    "source_conformance",
    "lean_elaboration",
    "axiom_audit",
    "numerical_reproduction",
    "release_hygiene",
)
REQUIRED_FIELDS = {
    "schema",
    "event",
    "gate",
    "result",
    "artifact",
    "evidence",
    "claim_boundary",
    "recorded_at",
}


def validate_events(path: Path) -> list[str]:
    """Return deterministic schema and coverage errors for a JSONL audit log."""

    path = Path(path)
    errors: list[str] = []
    if not path.is_file():
        return [f"missing methodology event log: {path}"]

    seen_gates: dict[str, int] = {}
    for line_number, raw_line in enumerate(path.read_text(encoding="utf-8").splitlines(), start=1):
        if not raw_line.strip():
            errors.append(f"line {line_number}: blank lines are not permitted")
            continue
        try:
            event = json.loads(raw_line)
        except json.JSONDecodeError as exc:
            errors.append(f"line {line_number}: invalid JSON ({exc.msg})")
            continue
        if not isinstance(event, dict):
            errors.append(f"line {line_number}: event must be a JSON object")
            continue

        fields = set(event)
        missing = sorted(REQUIRED_FIELDS - fields)
        extra = sorted(fields - REQUIRED_FIELDS)
        if missing:
            errors.append(f"line {line_number}: missing fields: {', '.join(missing)}")
        if extra:
            errors.append(f"line {line_number}: unexpected fields: {', '.join(extra)}")

        if event.get("schema") != SCHEMA:
            errors.append(f"line {line_number}: schema must be {SCHEMA}")
        if event.get("event") not in {"gate", "release"}:
            errors.append(f"line {line_number}: event must be gate or release")
        gate = event.get("gate")
        if gate not in EXPECTED_GATES:
            errors.append(f"line {line_number}: unknown gate: {gate!r}")
        elif gate in seen_gates:
            errors.append(
                f"line {line_number}: duplicate gate {gate!r} (first seen on line {seen_gates[gate]})"
            )
        else:
            seen_gates[gate] = line_number
        if event.get("result") not in {"pass", "fail", "not_applicable"}:
            errors.append(f"line {line_number}: invalid result")
        if not isinstance(event.get("artifact"), str) or not event.get("artifact", "").strip():
            errors.append(f"line {line_number}: artifact must be a non-empty string")
        evidence = event.get("evidence")
        if (
            not isinstance(evidence, list)
            or not evidence
            or any(not isinstance(item, str) or not item.strip() for item in evidence)
        ):
            errors.append(f"line {line_number}: evidence must be a non-empty string array")
        if (
            not isinstance(event.get("claim_boundary"), str)
            or not event.get("claim_boundary", "").strip()
        ):
            errors.append(f"line {line_number}: claim_boundary must be non-empty")
        recorded_at = event.get("recorded_at")
        if not isinstance(recorded_at, str) or not DATE_RE.fullmatch(recorded_at):
            # date.fromisoformat alone is too permissive (Python >= 3.11 accepts
            # the dashless basic format), so the dashed shape is enforced first.
            errors.append(f"line {line_number}: recorded_at must be YYYY-MM-DD")
        else:
            try:
                date.fromisoformat(recorded_at)
            except ValueError:
                errors.append(f"line {line_number}: recorded_at must be YYYY-MM-DD")

    for gate in EXPECTED_GATES:
        if gate not in seen_gates:
            errors.append(f"missing methodology gate: {gate}")
    return errors


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Validate the methodology gate JSONL record.")
    parser.add_argument(
        "--path",
        type=Path,
        default=Path("docs/methodology-events.jsonl"),
        help="JSONL event log (default: docs/methodology-events.jsonl)",
    )
    args = parser.parse_args(argv)
    errors = validate_events(args.path)
    if errors:
        print("Methodology event validation failed:")
        for error in errors:
            print(f"- {error}")
        return 1
    print(f"Methodology event validation passed: {len(EXPECTED_GATES)} gates")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
