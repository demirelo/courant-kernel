#!/usr/bin/env python3
"""Attest the SHA-256 identities of the frozen R0-R5 statement bundles."""

from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
from typing import Mapping


FROZEN_BUNDLES: Mapping[str, str] = {
    "specs/R0-STATEMENTS-v1.txt":
        "72c35a216301fdcfe8145e52d352fd3b551976144a17dc8d47baa41eea0a6d7e",
    "specs/R1-STATEMENTS-v1.txt":
        "cf4812367587841bb520a9a1829eaa7bf6c2aa528ed607ab9aa612fb5a08458f",
    "specs/R2-STATEMENTS-v2.txt":
        "d89ea98e6ab39cbddfbd59b2f19f1b0b6b7fcb1e6014812f3845c52b5fced606",
    "specs/R3-STATEMENTS-v1.txt":
        "b1930a6cf03262edd586ac2f60cc8961edd7497dd5d47b568b0ed4333c330d5b",
    "specs/R4-STATEMENTS-v1.txt":
        "bf0097afecdb14c31da247b96be155a62621668a98988d5b83de85fd46979b58",
    "specs/R5-STATEMENTS-v1.txt":
        "2c28314c172c64cadeec257112245d6ca5c7b213162b1380ff7f7d606d014a45",
}


def verify_contracts(root: Path) -> list[str]:
    """Return deterministic errors for missing or changed frozen bundles."""

    root = Path(root)
    errors: list[str] = []
    for relative_path, expected_digest in FROZEN_BUNDLES.items():
        bundle_path = root / relative_path
        if not bundle_path.is_file():
            errors.append(f"missing frozen bundle: {relative_path}")
            continue

        actual_digest = hashlib.sha256(bundle_path.read_bytes()).hexdigest()
        if actual_digest != expected_digest:
            errors.append(
                f"digest mismatch: {relative_path} "
                f"(expected {expected_digest}, got {actual_digest})"
            )
    return errors


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Verify the frozen R0-R5 statement-bundle SHA-256 digests."
    )
    parser.add_argument(
        "--root",
        type=Path,
        default=Path.cwd(),
        help="repository root to attest (default: current working directory)",
    )
    args = parser.parse_args(argv)
    root = args.root.resolve()
    errors = verify_contracts(root)
    if errors:
        print("Repository contract attestation failed:", flush=True)
        for error in errors:
            print(f"- {error}", flush=True)
        return 1

    print(f"Repository contract attestation passed: {len(FROZEN_BUNDLES)} bundles")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
