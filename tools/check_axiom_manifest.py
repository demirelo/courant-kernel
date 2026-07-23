#!/usr/bin/env python3
"""Check that every public Lean theorem is covered by the axiom-audit manifest.

The Lean audit checks the dependencies of the declarations named by its manifest.  This
source-level check closes the complementary omission gap: adding a public theorem without
adding it to that manifest is a release failure.

Discovery covers plain, ``protected``, and attribute-decorated (``@[...]``) theorem
declarations.  ``private theorem`` declarations are deliberately excluded: they are not
part of the public surface, and any ``sorryAx``/unexpected axiom they introduce is still
caught transitively when the Lean audit collects the axioms of the public theorems that
use them.
"""

from __future__ import annotations

import argparse
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


# Unicode-aware: `[^\W\d]` is any word character that is not a digit (a letter or `_`, including
# non-ASCII letters such as Greek), so a declaration named with Unicode does not escape discovery.
IDENTIFIER = r"[^\W\d][\w']*"
# `(?:.*?\bin\s+)?` also catches a declaration wrapped on the same line by the `in` combinator,
# e.g. `set_option autoImplicit false in theorem foo ...`, which a start-anchored pattern misses.
_IN_COMBINATOR = r"(?:.*?\bin\s+)?"
# `lemma` is a Lean/Mathlib alias for `theorem`; both are public proof declarations and must be
# covered by the axiom-audit manifest, so discovery treats them identically.
THEOREM_RE = re.compile(
    rf"^\s*{_IN_COMBINATOR}(?:@\[[^\]]*\]\s*)*(?:(private|protected)\s+)?(?:theorem|lemma)\s+"
    rf"({IDENTIFIER}(?:\.{IDENTIFIER})*)\b"
)
# A raw `axiom` declaration bypasses proof entirely; it must never appear in the production
# proof surface (the only trusted axioms are the allowlisted propext/Classical.choice/Quot.sound,
# which are Lean core, not local `axiom` declarations).
AXIOM_RE = re.compile(
    rf"^\s*{_IN_COMBINATOR}(?:@\[[^\]]*\]\s*)*axiom\s+({IDENTIFIER}(?:\.{IDENTIFIER})*)\b"
)
NAMESPACE_RE = re.compile(rf"^\s*namespace\s+({IDENTIFIER}(?:\.{IDENTIFIER})*)\s*$")
SECTION_RE = re.compile(
    rf"^\s*(?:noncomputable\s+)?section(?:\s+({IDENTIFIER}(?:\.{IDENTIFIER})*))?\s*$"
)
END_RE = re.compile(rf"^\s*end(?:\s+({IDENTIFIER}(?:\.{IDENTIFIER})*))?\s*$")
MANIFEST_NAME_RE = re.compile(rf"^\s+({IDENTIFIER}(?:\.{IDENTIFIER})+)\s*$")


@dataclass(frozen=True)
class TheoremLocation:
    path: str
    line: int


def _strip_comments(text: str) -> str:
    """Remove Lean line and nested block comments while preserving line numbers.

    Double-quoted string literals are copied through verbatim so that ``--`` or
    ``/-`` inside a string is never mistaken for a comment opener.
    """

    output: list[str] = []
    index = 0
    depth = 0
    while index < len(text):
        if depth:
            if text.startswith("/-", index):
                depth += 1
                output.extend("  ")
                index += 2
            elif text.startswith("-/", index):
                depth -= 1
                output.extend("  ")
                index += 2
            else:
                output.append("\n" if text[index] == "\n" else " ")
                index += 1
        elif text[index] == '"':
            output.append('"')
            index += 1
            while index < len(text) and text[index] != '"':
                if text[index] == "\\" and index + 1 < len(text):
                    output.append(text[index])
                    output.append(text[index + 1])
                    index += 2
                else:
                    output.append(text[index])
                    index += 1
            if index < len(text):
                output.append('"')
                index += 1
        elif text.startswith("--", index):
            while index < len(text) and text[index] != "\n":
                output.append(" ")
                index += 1
        elif text.startswith("/-", index):
            depth = 1
            output.extend("  ")
            index += 2
        else:
            output.append(text[index])
            index += 1
    return "".join(output)


def _qualified_namespace(frames: list[tuple[str, str | None]]) -> str:
    """Return the innermost enclosing namespace among the open scope frames."""

    for kind, name in reversed(frames):
        if kind == "namespace" and name is not None:
            return name
    return ""


def discover_public_theorems(root: Path) -> dict[str, TheoremLocation]:
    """Discover anchored top-level theorem declarations in the library sources."""

    root = Path(root)
    declarations: dict[str, TheoremLocation] = {}
    source_root = root / "CourantKernel"
    for path in sorted(source_root.rglob("*.lean")):
        if path.name == "AxiomAudit.lean":
            continue
        cleaned = _strip_comments(path.read_text(encoding="utf-8"))
        # Open scope frames, innermost last: ("namespace", qualified-name) or
        # ("section", name-or-None).  Tracking sections separately keeps a named
        # `section Foo ... end Foo` from popping an enclosing namespace whose
        # trailing component happens to also be `Foo`.
        frames: list[tuple[str, str | None]] = []
        for line_number, line in enumerate(cleaned.splitlines(), start=1):
            namespace_match = NAMESPACE_RE.match(line)
            if namespace_match:
                name = namespace_match.group(1)
                current = _qualified_namespace(frames)
                if name == "CourantKernel" or name.startswith("CourantKernel."):
                    frames.append(("namespace", name))
                elif current:
                    frames.append(("namespace", f"{current}.{name}"))
                else:
                    frames.append(("namespace", name))
                continue

            section_match = SECTION_RE.match(line)
            if section_match:
                frames.append(("section", section_match.group(1)))
                continue

            end_match = END_RE.match(line)
            if end_match:
                name = end_match.group(1)
                if frames:
                    top_kind, top_name = frames[-1]
                    if name is None:
                        if top_kind == "section" and top_name is None:
                            frames.pop()
                    elif top_kind == "section":
                        if top_name == name:
                            frames.pop()
                    elif top_name is not None and (
                        top_name == name or top_name.endswith(f".{name}")
                    ):
                        frames.pop()
                continue

            theorem_match = THEOREM_RE.match(line)
            if not theorem_match:
                continue
            if theorem_match.group(1) == "private":
                continue
            declaration = theorem_match.group(2)
            if declaration.startswith("CourantKernel."):
                qualified = declaration
            elif _qualified_namespace(frames):
                qualified = f"{_qualified_namespace(frames)}.{declaration}"
            else:
                qualified = declaration
            declarations[qualified] = TheoremLocation(
                path=str(path.relative_to(root)), line=line_number
            )
    return declarations


def discover_axioms(root: Path) -> list[tuple[str, TheoremLocation]]:
    """Find raw ``axiom`` declarations in the library source (forbidden in production)."""

    root = Path(root)
    found: list[tuple[str, TheoremLocation]] = []
    source_root = root / "CourantKernel"
    for path in sorted(source_root.rglob("*.lean")):
        cleaned = _strip_comments(path.read_text(encoding="utf-8"))
        for line_number, line in enumerate(cleaned.splitlines(), start=1):
            match = AXIOM_RE.match(line)
            if match:
                found.append(
                    (match.group(1), TheoremLocation(path=str(path.relative_to(root)), line=line_number))
                )
    return found


def manifest_declarations(root: Path) -> list[str]:
    """Read the declaration names listed by ``audit_axioms`` in the Lean manifest."""

    path = Path(root) / "CourantKernel" / "AxiomAudit.lean"
    if not path.is_file():
        return []
    names: list[str] = []
    in_manifest = False
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("audit_axioms "):
            in_manifest = True
            continue
        if in_manifest and line.startswith("end CourantKernel"):
            break
        if in_manifest:
            match = MANIFEST_NAME_RE.match(line)
            if match:
                names.append(match.group(1))
    return names


def verify_manifest(root: Path) -> list[str]:
    """Return deterministic errors for manifest/source divergence."""

    source = discover_public_theorems(root)
    manifest = manifest_declarations(root)
    errors: list[str] = []

    for name, count in sorted(Counter(manifest).items()):
        if count > 1:
            errors.append(f"duplicate manifest declaration: {name} ({count} entries)")

    manifest_set = set(manifest)
    source_set = set(source)
    for name in sorted(source_set - manifest_set):
        location = source[name]
        errors.append(
            f"unmanifested public theorem: {name} ({location.path}:{location.line})"
        )
    for name in sorted(manifest_set - source_set):
        errors.append(f"manifest declaration not found in source: {name}")
    if len(manifest) != len(source):
        errors.append(
            f"manifest/source theorem count mismatch: manifest {len(manifest)}, source {len(source)}"
        )
    for name, location in discover_axioms(root):
        errors.append(
            f"forbidden 'axiom' declaration in production source: {name} "
            f"({location.path}:{location.line})"
        )
    return errors


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Verify that every public theorem is named by the axiom-audit manifest."
    )
    parser.add_argument(
        "--root", type=Path, default=Path.cwd(), help="repository root (default: current directory)"
    )
    args = parser.parse_args(argv)
    root = args.root.resolve()
    errors = verify_manifest(root)
    if errors:
        print("Axiom manifest completeness failed:")
        for error in errors:
            print(f"- {error}")
        return 1
    print(f"Axiom manifest completeness passed: {len(manifest_declarations(root))} theorems")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
