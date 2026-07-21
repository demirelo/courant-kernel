#!/usr/bin/env python3
"""Validate frozen telemetry logs and emit CN-07 descriptive denominators."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from datetime import datetime
from decimal import Decimal, InvalidOperation
import json
from pathlib import Path
import re
import subprocess
from typing import Iterable


ROOT = Path(__file__).resolve().parent
REPOSITORY = ROOT.parent
PRIMARY = REPOSITORY / "logs/formalization-events.csv"
PROCESS = REPOSITORY / "logs/process-events.csv"
OUTPUT = ROOT / "results/telemetry-summary.json"

PRIMARY_HEADERS = [
    "event_id", "logical_review_id", "event_type", "protocol_version", "rung", "artifact",
    "theorem", "statement_id", "statement_version", "informal_spec_version",
    "repository_revision", "toolchain_version", "model_id", "model_session_id", "timestamp_utc",
    "entry_timestamp_utc", "recording_mode", "stage", "role", "audit_gate", "outcome",
    "defect_class", "defect_origin", "defect_class_counts", "defect_origin_counts", "defect_ids",
    "defect_class_by_id", "defect_origin_by_id", "defect_severity_by_id", "severity",
    "detection_timing", "amendment", "supersedes_event_id", "defect_count",
    "proof_search_batch_id", "proof_search_batch_owner", "proof_search_attempts",
    "proof_search_seconds", "human_audit_seconds", "non_proof_model_runtime_seconds",
    "instrumentation_overhead_seconds", "interface_change", "completion_status", "notes",
]
PROCESS_HEADERS = [
    "event_id", "logical_process_event_id", "event_type", "protocol_version", "process_event_kind",
    "artifact", "repository_revision", "toolchain_version", "model_id", "model_session_id",
    "timestamp_utc", "entry_timestamp_utc", "recording_mode", "role", "audit_gate", "outcome",
    "supersedes_event_id", "process_duration_seconds", "instrumentation_overhead_seconds",
    "completion_status", "notes",
]

ID_PATTERN = re.compile(r"^[A-Z][A-Z0-9]*(?:-[A-Z0-9]+)*$")
CLASSES = {
    "omitted-hypothesis", "extra-hypothesis", "unused-hypothesis", "weakened-conclusion",
    "strengthened-conclusion", "trivial-conclusion", "wrong-conclusion",
    "incorrect-constant-bound", "quantifier-domain-type-error", "sign-index-convention",
    "boundary-case-exclusion", "vacuity", "source-conformance-mismatch",
    "terminology-claim-overreach", "interface-mismatch",
}
ORIGINS = {"informal-spec", "formal-statement-generation", "unknown"}
SEVERITIES = {"low", "medium", "high", "critical"}
SEVERITY_ORDER = {name: index for index, name in enumerate(("low", "medium", "high", "critical"))}
STATUSES = {"not-started", "in-progress", "complete", "narrowed", "deferred", "published-open-obligation"}
RUNGS = {"CN-00", "R0", "R1", "R2", "R3", "R4", "R5", "R6", "R7"}
RECORDING_MODES = {"contemporaneous", "retrospective"}
ROLES = {"Operator", "Builder", "Reviewer", "Automation"}
STAGES = {"statement-signoff", "proof-search-checkpoint", "post-proof-audit"}
PRIMARY_GATES = {
    "operator-sign-off", "adversarial-statement-audit", "independent-review",
    "proof-search-checkpoint", "axiom-audit", "semantic-audit",
    "counterexample-boundary-audit",
}
PROCESS_KIND_TO_GATE = {
    "build": "build-gate",
    "release": "release-gate",
    "inventory-source-map-update": "inventory-source-map-gate",
    "timebox-decision": "timebox-decision-gate",
    "schema-event": "schema-freeze-gate",
    "environment-setup": "environment-setup-gate",
    "dependency-hydration": "dependency-hydration-gate",
    "standalone-instrumentation": "instrumentation-gate",
    "other-non-review": "other-process-gate",
}
PRIMARY_STABLE_FIELDS = (
    "event_type", "rung", "artifact", "theorem", "statement_id", "statement_version",
    "informal_spec_version", "audit_gate", "timestamp_utc", "proof_search_batch_id",
    "proof_search_batch_owner",
)
PROCESS_STABLE_FIELDS = (
    "event_type", "process_event_kind", "artifact", "repository_revision", "toolchain_version",
    "model_id", "model_session_id", "audit_gate", "timestamp_utc",
)
RELEASE_CATEGORY_CORRECTIONS = {
    "PE-CN04-RELEASE-AUDIT-20260720-001": "PE-CN04-RELEASE-AUDIT-20260720-002",
    "PE-CN05-RELEASE-AUDIT1-20260721-001": "PE-CN05-RELEASE-AUDIT1-20260721-002",
    "PE-CN05-RELEASE-AUDIT2-20260721-001": "PE-CN05-RELEASE-AUDIT2-20260721-002",
    "PE-CN06-RELEASE-AUDIT1-20260721-001": "PE-CN06-RELEASE-AUDIT1-20260721-002",
    "PE-CN06-RELEASE-AUDIT2-20260721-001": "PE-CN06-RELEASE-AUDIT2-20260721-002",
    "PE-CN07-RELEASE-REVIEW1-20260721-001": "PE-CN07-RELEASE-REVIEW1-20260721-002",
    "PE-CN07-RELEASE-REVIEW2-20260721-001": "PE-CN07-RELEASE-REVIEW2-20260721-002",
    "PE-CN07-RELEASE-REVIEW3-20260721-001": "PE-CN07-RELEASE-REVIEW3-20260721-002",
}


def load_csv(path: Path, expected_headers: list[str]) -> list[dict[str, str]]:
    raw = path.read_bytes()
    if not raw.endswith(b"\n"):
        raise ValueError(f"{path}: CSV must end with a final newline")
    expected_header = (",".join(expected_headers) + "\n").encode("utf-8")
    if not raw.startswith(expected_header):
        raise ValueError(f"{path}: header bytes do not match the frozen schema")
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames != expected_headers:
            raise ValueError(f"{path}: header does not match the frozen {len(expected_headers)}-column schema")
        rows = list(reader)
    for line, row in enumerate(rows, start=2):
        if None in row or any(value is None for value in row.values()):
            raise ValueError(f"{path}:{line}: CSV row width does not match the frozen schema")
        row["_line"] = str(line)
    return rows


def validate_timestamp(value: str, field: str, event: str) -> None:
    if not re.fullmatch(r"[0-9]{4}-[0-9]{2}-[0-9]{2}T[0-9]{2}:[0-9]{2}:[0-9]{2}Z", value):
        raise ValueError(f"{event}: invalid {field}")
    try:
        datetime.fromisoformat(value.replace("Z", "+00:00"))
    except ValueError as error:
        raise ValueError(f"{event}: invalid {field}") from error


def require_nonblank(row: dict[str, str], fields: Iterable[str]) -> None:
    event = row["event_id"]
    for field in fields:
        if not row[field]:
            raise ValueError(f"{event}: blank required field {field}")


def resolve_git_object(revision: str) -> str | None:
    if not re.fullmatch(r"[0-9a-f]{7,40}", revision):
        return None
    result = subprocess.run(
        ["git", "rev-parse", "--verify", f"{revision}^{{object}}"],
        cwd=REPOSITORY,
        check=False,
        capture_output=True,
        text=True,
    )
    resolved = result.stdout.strip()
    if result.returncode != 0 or not re.fullmatch(r"[0-9a-f]{40}", resolved):
        return None
    return resolved


def is_canonical_git_expansion(predecessor: dict[str, str], correction: dict[str, str]) -> bool:
    old = predecessor["repository_revision"]
    new = correction["repository_revision"]
    return (
        7 <= len(old) < 40
        and len(new) == 40
        and "canonical" in correction["notes"].lower()
        and resolve_git_object(old) == resolve_git_object(new) == new
    )


def is_release_audit_or_review(row: dict[str, str]) -> bool:
    pattern = r"-RELEASE-(?:AUDIT|REVIEW)[0-9]*-"
    return all(re.search(pattern, row[field]) for field in ("event_id", "logical_process_event_id"))


def is_release_category_correction(
    predecessor: dict[str, str], correction: dict[str, str]
) -> bool:
    return (
        RELEASE_CATEGORY_CORRECTIONS.get(predecessor["event_id"]) == correction["event_id"]
        and is_release_audit_or_review(predecessor)
        and is_release_audit_or_review(correction)
        and predecessor["process_event_kind"] == "other-non-review"
        and predecessor["audit_gate"] == "other-process-gate"
        and correction["process_event_kind"] == "release"
        and correction["audit_gate"] == "release-gate"
        and "release-category" in correction["notes"].lower()
    )


def active_tips(
    rows: list[dict[str, str]],
    logical_field: str,
    stable_fields: Iterable[str] = (),
    allow_git_expansion: bool = False,
    allow_release_category_correction: bool = False,
) -> list[dict[str, str]]:
    by_event: dict[str, dict[str, str]] = {}
    successor: dict[str, str] = {}
    groups: dict[str, list[dict[str, str]]] = {}
    for order, row in enumerate(rows):
        event = row["event_id"]
        logical = row[logical_field]
        if not event or not logical or event in by_event:
            raise ValueError(f"duplicate/blank event identity at line {row['_line']}")
        predecessor_id = row["supersedes_event_id"]
        if predecessor_id:
            if predecessor_id not in by_event:
                raise ValueError(f"{event}: missing or non-earlier predecessor {predecessor_id}")
            predecessor = by_event[predecessor_id]
            if predecessor[logical_field] != logical:
                raise ValueError(f"{event}: correction crosses logical identities")
            if predecessor_id in successor:
                raise ValueError(f"{predecessor_id}: correction chain forks or supersedes a stale tip")
            for field in stable_fields:
                if predecessor[field] == row[field]:
                    continue
                if (
                    allow_git_expansion
                    and field == "repository_revision"
                    and is_canonical_git_expansion(predecessor, row)
                ):
                    continue
                if (
                    allow_release_category_correction
                    and field in {"process_event_kind", "audit_gate"}
                    and is_release_category_correction(predecessor, row)
                ):
                    continue
                raise ValueError(f"{event}: stable correction identity drift in {field}")
            if predecessor.get("amendment") not in (None, "none"):
                if row.get("amendment") != predecessor["amendment"]:
                    raise ValueError(f"{event}: version-creating amendment is not retained")
            successor[predecessor_id] = event
        by_event[event] = row
        row["_order"] = str(order)
        groups.setdefault(logical, []).append(row)

    tips = []
    for logical, members in groups.items():
        roots = [row for row in members if not row["supersedes_event_id"]]
        local_tips = [row for row in members if row["event_id"] not in successor]
        if len(roots) != 1 or len(local_tips) != 1:
            raise ValueError(f"{logical}: expected one root and one active tip")
        seen = set()
        cursor = local_tips[0]
        while cursor["supersedes_event_id"]:
            if cursor["event_id"] in seen:
                raise ValueError(f"{logical}: cycle in correction chain")
            seen.add(cursor["event_id"])
            cursor = by_event[cursor["supersedes_event_id"]]
        if cursor["event_id"] != roots[0]["event_id"] or len(seen) + 1 != len(members):
            raise ValueError(f"{logical}: disconnected correction chain")
        local_tips[0]["_root_order"] = roots[0]["_order"]
        tips.append(local_tips[0])
    return sorted(tips, key=lambda row: row["event_id"].encode("ascii"))


def parse_nonnegative_decimal(value: str, field: str, event: str) -> Decimal | None:
    if value == "":
        return None
    try:
        number = Decimal(value)
    except InvalidOperation as error:
        raise ValueError(f"{event}: invalid {field}") from error
    if not number.is_finite() or number < 0:
        raise ValueError(f"{event}: negative/non-finite {field}")
    return number


def parse_nonnegative_int(value: str, field: str, event: str, blank_ok: bool = False) -> int | None:
    if value == "" and blank_ok:
        return None
    if not re.fullmatch(r"0|[1-9][0-9]*", value):
        raise ValueError(f"{event}: invalid {field}")
    return int(value)


def ascii_sorted(parts: list[str]) -> bool:
    return parts == sorted(parts, key=lambda item: item.encode("ascii")) and len(parts) == len(set(parts))


def parse_pairs(value: str, permitted: set[str], field: str, event: str) -> dict[str, str]:
    parts = value.split("|")
    parsed: dict[str, str] = {}
    ids = []
    for part in parts:
        if part.count("=") != 1:
            raise ValueError(f"{event}: malformed {field}")
        defect_id, label = part.split("=")
        if not ID_PATTERN.fullmatch(defect_id) or label not in permitted or defect_id in parsed:
            raise ValueError(f"{event}: invalid {field} pair")
        parsed[defect_id] = label
        ids.append(defect_id)
    if not ascii_sorted(ids):
        raise ValueError(f"{event}: unsorted {field}")
    return parsed


def joined_counts(counter: Counter[str]) -> str:
    return "|".join(f"{key}={counter[key]}" for key in sorted(counter, key=lambda item: item.encode("ascii")))


def joined_labels(labels: Iterable[str]) -> str:
    return "|".join(sorted(set(labels), key=lambda item: item.encode("ascii")))


def validate_primary(rows: list[dict[str, str]]) -> tuple[list[dict[str, str]], dict[str, dict[str, str]]]:
    active = active_tips(rows, "logical_review_id", PRIMARY_STABLE_FIELDS)
    active_ids = {row["event_id"] for row in active}
    defects: dict[str, dict[str, str]] = {}
    batches: Counter[str] = Counter()
    for row in rows:
        event = row["event_id"]
        require_nonblank(row, (
            "rung", "artifact", "theorem", "statement_id", "statement_version",
            "informal_spec_version", "repository_revision", "toolchain_version", "model_id",
            "model_session_id", "timestamp_utc", "entry_timestamp_utc", "recording_mode", "stage",
            "role", "audit_gate", "outcome", "amendment", "defect_count", "interface_change",
            "completion_status",
        ))
        if row["event_type"] != "statement-review" or row["protocol_version"] != "CN-00-v9":
            raise ValueError(f"{event}: invalid primary type/protocol")
        if row["rung"] not in RUNGS or row["recording_mode"] not in RECORDING_MODES:
            raise ValueError(f"{event}: invalid rung/recording_mode")
        if row["stage"] not in STAGES or row["role"] not in ROLES or row["audit_gate"] not in PRIMARY_GATES:
            raise ValueError(f"{event}: invalid stage/role/audit_gate")
        validate_timestamp(row["timestamp_utc"], "timestamp_utc", event)
        validate_timestamp(row["entry_timestamp_utc"], "entry_timestamp_utc", event)
        if row["outcome"] not in {"defect", "no-defect"} or row["completion_status"] not in STATUSES:
            raise ValueError(f"{event}: invalid outcome/status")
        statement_version = parse_nonnegative_int(row["statement_version"], "statement_version", event)
        if statement_version == 0:
            raise ValueError(f"{event}: statement_version must be positive")
        defect_count = parse_nonnegative_int(row["defect_count"], "defect_count", event)
        if row["outcome"] == "no-defect":
            expected = {
                "defect_class": "no-defect", "defect_origin": "not-applicable",
                "defect_class_counts": "no-defect=0", "defect_origin_counts": "not-applicable=0",
                "defect_ids": "not-applicable", "defect_class_by_id": "not-applicable",
                "defect_origin_by_id": "not-applicable", "defect_severity_by_id": "not-applicable",
                "severity": "none", "detection_timing": "not-applicable",
            }
            if (
                defect_count != 0
                or row["amendment"] != "none"
                or any(row[key] != value for key, value in expected.items())
            ):
                raise ValueError(f"{event}: invalid no-defect encoding")
        else:
            ids = row["defect_ids"].split("|")
            if not ids or not ascii_sorted(ids) or any(not ID_PATTERN.fullmatch(item) for item in ids):
                raise ValueError(f"{event}: invalid defect_ids")
            class_map = parse_pairs(row["defect_class_by_id"], CLASSES, "defect_class_by_id", event)
            origin_map = parse_pairs(row["defect_origin_by_id"], ORIGINS, "defect_origin_by_id", event)
            severity_map = parse_pairs(row["defect_severity_by_id"], SEVERITIES, "defect_severity_by_id", event)
            if set(ids) != set(class_map) or set(ids) != set(origin_map) or set(ids) != set(severity_map):
                raise ValueError(f"{event}: per-ID mapping coverage mismatch")
            if defect_count != len(ids):
                raise ValueError(f"{event}: defect_count mismatch")
            if row["amendment"] not in {"none", f"creates-v{statement_version + 1}"}:
                raise ValueError(f"{event}: invalid defect amendment encoding")
            if row["defect_class"] != joined_labels(class_map.values()):
                raise ValueError(f"{event}: defect_class aggregate mismatch")
            if row["defect_origin"] != joined_labels(origin_map.values()):
                raise ValueError(f"{event}: defect_origin aggregate mismatch")
            if row["defect_class_counts"] != joined_counts(Counter(class_map.values())):
                raise ValueError(f"{event}: defect_class_counts mismatch")
            if row["defect_origin_counts"] != joined_counts(Counter(origin_map.values())):
                raise ValueError(f"{event}: defect_origin_counts mismatch")
            maximum = max(severity_map.values(), key=lambda item: SEVERITY_ORDER[item])
            if row["severity"] != maximum or row["detection_timing"] not in {"pre-proof", "post-proof", "unknown"}:
                raise ValueError(f"{event}: invalid severity/timing")
            if event in active_ids:
                for defect_id in ids:
                    if defect_id in defects:
                        raise ValueError(f"{event}: active defect ID reused: {defect_id}")
                    defects[defect_id] = {
                        "class": class_map[defect_id],
                        "origin": origin_map[defect_id],
                        "severity": severity_map[defect_id],
                        "gate": row["audit_gate"],
                        "timing": row["detection_timing"],
                    }

        batch = row["proof_search_batch_id"]
        owner = row["proof_search_batch_owner"]
        if batch == "not-applicable":
            if owner != "not-applicable" or row["proof_search_attempts"] != "0" or row["proof_search_seconds"] != "0":
                raise ValueError(f"{event}: invalid no-batch encoding")
        else:
            if not batch.strip() or owner != "true":
                raise ValueError(f"{event}: invalid or blank proof-search batch owner encoding")
            if event in active_ids:
                batches[batch] += 1
            parse_nonnegative_int(row["proof_search_attempts"], "proof_search_attempts", event, blank_ok=True)
            parse_nonnegative_decimal(row["proof_search_seconds"], "proof_search_seconds", event)
        for field in ("human_audit_seconds", "non_proof_model_runtime_seconds", "instrumentation_overhead_seconds"):
            parse_nonnegative_decimal(row[field], field, event)
    duplicate_batches = [batch for batch, count in batches.items() if count != 1]
    if duplicate_batches:
        raise ValueError("proof-search batches do not have exactly one active owner: " + ", ".join(duplicate_batches))
    available_versions = {(row["statement_id"], int(row["statement_version"])) for row in active}
    creators: dict[tuple[str, int], list[dict[str, str]]] = {}
    for row in active:
        event = row["event_id"]
        version = int(row["statement_version"])
        amendment = row["amendment"]
        if amendment == "none":
            continue
        expected = f"creates-v{version + 1}"
        if row["outcome"] != "defect" or amendment != expected:
            raise ValueError(f"{event}: invalid version-creating amendment")
        if (row["statement_id"], version + 1) not in available_versions:
            raise ValueError(f"{event}: amendment has no active next-version review")
        creators.setdefault((row["statement_id"], version + 1), []).append(row)

    for row in active:
        if row["outcome"] != "defect" or row["amendment"] != "none":
            continue
        later_reviews = [
            candidate for candidate in active
            if candidate["theorem"] == row["theorem"]
            and int(candidate["_root_order"]) > int(row["_root_order"])
        ]
        if later_reviews:
            raise ValueError(
                f"{row['event_id']}: unamended defect precedes a later theorem review"
            )

    for statement_id in sorted({row["statement_id"] for row in active}):
        history = [row for row in active if row["statement_id"] == statement_id]
        first = min(history, key=lambda row: int(row["_root_order"]))
        if first["statement_version"] != "1":
            raise ValueError(f"{statement_id}: first logical review is not statement_version 1")
        versions = {int(row["statement_version"]) for row in history}
        if versions != set(range(1, max(versions) + 1)):
            raise ValueError(f"{statement_id}: statement versions are not contiguous from 1")
        for row in history:
            version = int(row["statement_version"])
            if version == 1:
                continue
            valid_creators = [
                creator for creator in creators.get((statement_id, version), [])
                if int(creator["_root_order"]) < int(row["_root_order"])
                and creator["timestamp_utc"] < row["timestamp_utc"]
            ]
            if not valid_creators:
                raise ValueError(f"{row['event_id']}: review precedes its creating amendment")
        for (created_statement, created_version), version_creators in creators.items():
            if created_statement != statement_id:
                continue
            cutoff = min(int(row["_root_order"]) for row in version_creators)
            stale = [
                row for row in history
                if int(row["statement_version"]) == created_version - 1
                and int(row["_root_order"]) > cutoff
            ]
            if stale:
                raise ValueError(
                    f"{stale[0]['event_id']}: new review of superseded statement version"
                )
    return active, defects


def validate_process(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    active = active_tips(
        rows,
        "logical_process_event_id",
        PROCESS_STABLE_FIELDS,
        allow_git_expansion=True,
        allow_release_category_correction=True,
    )
    active_ids = {row["event_id"] for row in active}
    for row in rows:
        event = row["event_id"]
        kind = row["process_event_kind"]
        require_nonblank(row, (
            "process_event_kind", "artifact", "repository_revision", "toolchain_version", "model_id",
            "model_session_id", "timestamp_utc", "entry_timestamp_utc", "recording_mode", "role",
            "audit_gate", "outcome", "completion_status",
        ))
        if row["event_type"] != "process-observation" or row["protocol_version"] != "CN-00-process-v3":
            raise ValueError(f"{event}: invalid process type/protocol")
        if kind not in PROCESS_KIND_TO_GATE or row["audit_gate"] != PROCESS_KIND_TO_GATE[kind]:
            raise ValueError(f"{event}: process kind/gate mismatch")
        # The frozen process protocol deliberately leaves workflow roles open (for example,
        # Controller); require_nonblank enforces the structural rule, while non-personal naming is
        # a semantic audit constraint rather than the primary log's closed role enum.
        if row["recording_mode"] not in RECORDING_MODES:
            raise ValueError(f"{event}: invalid process recording_mode")
        validate_timestamp(row["timestamp_utc"], "timestamp_utc", event)
        validate_timestamp(row["entry_timestamp_utc"], "entry_timestamp_utc", event)
        if row["outcome"] not in {"pass", "fail", "decision", "complete", "not-applicable"}:
            raise ValueError(f"{event}: invalid process outcome")
        if row["completion_status"] not in STATUSES:
            raise ValueError(f"{event}: invalid process status")
        if kind == "other-non-review" and not row["notes"].strip():
            raise ValueError(f"{event}: other-non-review requires a description")
        if event in active_ids and is_release_audit_or_review(row) and kind != "release":
            raise ValueError(f"{event}: release audit/review requires release category")
        for field in ("process_duration_seconds", "instrumentation_overhead_seconds"):
            parse_nonnegative_decimal(row[field], field, event)
    return active


def decimal_total(rows: Iterable[dict[str, str]], field: str) -> tuple[int, Decimal]:
    values = [Decimal(row[field]) for row in rows if row[field] != ""]
    return len(values), sum(values, Decimal(0))


def decimal_text(value: Decimal) -> str:
    text = format(value, "f")
    return text.rstrip("0").rstrip(".") if "." in text else text


def ratio(numerator: int, denominator: int) -> dict[str, int | str]:
    result: dict[str, int | str] = {"numerator": numerator, "denominator": denominator}
    if denominator == 0:
        result["estimate"] = "not estimable (zero denominator)"
    elif denominator < 5:
        result["estimate"] = "not estimable (small-n)"
    else:
        result["estimate"] = format(numerator / denominator, ".6f")
    return result


def duration_coverage(
    rows: list[dict[str, str]], field: str, eligible: list[dict[str, str]] | None = None
) -> dict[str, int | str]:
    eligible_rows = rows if eligible is None else eligible
    measured, total = decimal_total(eligible_rows, field)
    return {
        "measured": measured,
        "eligible": len(eligible_rows),
        "missing": len(eligible_rows) - measured,
        "total_seconds": decimal_text(total),
    }


def counter_dict(values: Iterable[str]) -> dict[str, int]:
    counts = Counter(values)
    return {key: counts[key] for key in sorted(counts, key=lambda item: item.encode("ascii"))}


def build_summary(
    primary: list[dict[str, str]], process: list[dict[str, str]], defects: dict[str, dict[str, str]]
) -> dict[str, object]:
    statement_ids = {row["statement_id"] for row in primary}
    versions = {(row["statement_id"], row["statement_version"]) for row in primary}
    first_version = {row["statement_id"] for row in primary if row["statement_version"] == "1"}
    defect_first = {
        row["statement_id"] for row in primary
        if row["statement_version"] == "1" and row["outcome"] == "defect"
    }
    no_defect_rows = [row for row in primary if row["outcome"] == "no-defect"]
    no_defect_statements = {row["statement_id"] for row in no_defect_rows}
    amended = {row["statement_id"] for row in primary if row["amendment"] != "none"}

    timings = Counter(item["timing"] for item in defects.values())
    d_pre, d_post, d_unknown = timings["pre-proof"], timings["post-proof"], timings["unknown"]
    known = d_pre + d_post
    defect_total = len(defects)

    owners = [row for row in primary if row["proof_search_batch_id"] != "not-applicable"]
    attempt_measured = [row for row in owners if row["proof_search_attempts"] != ""]
    attempts = sum(int(row["proof_search_attempts"]) for row in attempt_measured)

    complete_case = [
        row for row in primary
        if row["proof_search_seconds"] != ""
        and row["human_audit_seconds"] != ""
        and row["non_proof_model_runtime_seconds"] != ""
        and row["instrumentation_overhead_seconds"] != ""
    ]
    complete_totals = {
        field: sum((Decimal(row[field]) for row in complete_case), Decimal(0))
        for field in (
            "proof_search_seconds", "human_audit_seconds", "non_proof_model_runtime_seconds",
            "instrumentation_overhead_seconds",
        )
    }
    complete_total = sum(complete_totals.values(), Decimal(0))
    if complete_total == 0:
        shares: dict[str, str] = {field: "not estimable (zero denominator)" for field in complete_totals}
    elif len(complete_case) < 5:
        shares = {field: "not estimable (small-n)" for field in complete_totals}
    else:
        shares = {field: format(value / complete_total, ".6f") for field, value in complete_totals.items()}

    process_by_kind: dict[str, object] = {}
    for kind in sorted({row["process_event_kind"] for row in process}, key=lambda item: item.encode("ascii")):
        subset = [row for row in process if row["process_event_kind"] == kind]
        process_by_kind[kind] = {
            "count": len(subset),
            "duration": duration_coverage(subset, "process_duration_seconds"),
            "instrumentation": duration_coverage(subset, "instrumentation_overhead_seconds"),
        }

    return {
        "schema": "certified-numerics-telemetry-summary-v1",
        "validation": {
            "primary_active_chains": len(primary),
            "process_active_chains": len(process),
            "per_id_mappings_validated_before_aggregation": True,
            "primary_process_denominators_separate": True,
        },
        "primary": {
            "R_reviews": len(primary),
            "S_distinct_statements": len(statement_ids),
            "V_distinct_statement_versions": len(versions),
            "S1_first_version_statements": len(first_version),
            "version_excess_V_minus_S": len(versions) - len(statement_ids),
            "defect_bearing_first_submissions": ratio(len(defect_first), len(first_version)),
            "N0_no_defect_reviews": len(no_defect_rows),
            "no_defect_review_rate": ratio(len(no_defect_rows), len(primary)),
            "S0_statements_with_no_defect_outcome": len(no_defect_statements),
            "no_defect_statement_rate": ratio(len(no_defect_statements), len(statement_ids)),
            "amended_statement_count": len(amended),
            "amendment_rate": ratio(len(amended), len(statement_ids)),
            "reviews_by_rung": counter_dict(row["rung"] for row in primary),
            "statements_by_rung": {
                rung: len({row["statement_id"] for row in primary if row["rung"] == rung})
                for rung in sorted({row["rung"] for row in primary}, key=lambda item: item.encode("ascii"))
            },
            "reviews_by_gate": counter_dict(row["audit_gate"] for row in primary),
            "reviews_by_statement_version": counter_dict(row["statement_version"] for row in primary),
            "completion_status": counter_dict(row["completion_status"] for row in primary),
            "recording_mode": counter_dict(row["recording_mode"] for row in primary),
        },
        "defects": {
            "distinct_ids": defect_total,
            "pre_proof": d_pre,
            "post_proof": d_post,
            "unknown_timing": d_unknown,
            "pre_proof_known_timing_share": ratio(d_pre, known),
            "post_proof_known_timing_share": ratio(d_post, known),
            "unknown_timing_share": ratio(d_unknown, defect_total),
            "by_class": counter_dict(item["class"] for item in defects.values()),
            "by_origin": counter_dict(item["origin"] for item in defects.values()),
            "by_severity": counter_dict(item["severity"] for item in defects.values()),
            "by_gate": counter_dict(item["gate"] for item in defects.values()),
            "by_timing": counter_dict(item["timing"] for item in defects.values()),
        },
        "effort": {
            "proof_search_batches": len(owners),
            "proof_search_attempts": {
                "measured": len(attempt_measured), "eligible": len(owners),
                "missing": len(owners) - len(attempt_measured), "total": attempts,
            },
            "proof_search_seconds": duration_coverage(primary, "proof_search_seconds", owners),
            "human_audit_seconds": duration_coverage(primary, "human_audit_seconds"),
            "non_proof_model_runtime_seconds": duration_coverage(primary, "non_proof_model_runtime_seconds"),
            "primary_instrumentation_overhead_seconds": duration_coverage(primary, "instrumentation_overhead_seconds"),
            "complete_case": {
                "measured": len(complete_case), "eligible": len(primary),
                "missing": len(primary) - len(complete_case),
                "coverage": ratio(len(complete_case), len(primary)),
                "totals_seconds": {field: decimal_text(value) for field, value in complete_totals.items()},
                "total_seconds": decimal_text(complete_total),
                "shares": shares,
            },
        },
        "process": {
            "Q_observations": len(process),
            "by_kind": process_by_kind,
            "by_gate": counter_dict(row["audit_gate"] for row in process),
            "by_outcome": counter_dict(row["outcome"] for row in process),
            "by_status": counter_dict(row["completion_status"] for row in process),
            "by_recording_mode": counter_dict(row["recording_mode"] for row in process),
            "duration": duration_coverage(process, "process_duration_seconds"),
            "instrumentation": duration_coverage(process, "instrumentation_overhead_seconds"),
            "excluded_from_primary_denominators": True,
        },
        "limitations": [
            "One bounded formalization campaign; descriptive counts are not population estimates.",
            "Missing durations are counted and never imputed.",
            "Ratios with denominators below five are withheld as not estimable (small-n).",
        ],
    }


def render() -> bytes:
    primary_rows = load_csv(PRIMARY, PRIMARY_HEADERS)
    process_rows = load_csv(PROCESS, PROCESS_HEADERS)
    primary, defects = validate_primary(primary_rows)
    process = validate_process(process_rows)
    summary = build_summary(primary, process, defects)
    return (json.dumps(summary, indent=2, ensure_ascii=True) + "\n").encode("utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="compare with committed summary")
    args = parser.parse_args()
    content = render()
    if args.check:
        if not OUTPUT.exists() or OUTPUT.read_bytes() != content:
            raise SystemExit("telemetry summary differs from committed output")
    else:
        OUTPUT.parent.mkdir(parents=True, exist_ok=True)
        OUTPUT.write_bytes(content)


if __name__ == "__main__":
    main()
