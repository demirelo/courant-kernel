#!/usr/bin/env python3
"""Check public Lanyon files against the pinned corpus manifest."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import shlex
import subprocess
from tempfile import NamedTemporaryFile
import time
from urllib.error import HTTPError, URLError
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MANIFEST = HERE / "upstream.json"
CACHE = ROOT.parents[1] / "work/public-pde"
RAW = "https://raw.githubusercontent.com/lanyonai"
C_FLAGS = ("-std=c11", "-pedantic", "-fsyntax-only")
HEX = re.compile(r"[0-9a-f]{40}\Z")
NAME = re.compile(r"[A-Za-z0-9_]+\Z")
INCLUDE = re.compile(r"^[ \t]*#[ \t]*include[ \t]*(.*)$", re.MULTILINE)
IMPORT = re.compile(r"^[ \t]*(?:public[ \t]+)?import[ \t]+([^\n]+)", re.MULTILINE)
WARNING = re.compile(r"\[(-W[^\]]+)\]")


@dataclass(frozen=True)
class Entry:
    repository: str
    revision: str
    variant: str
    kind: str
    expected_blob: str

    @property
    def source_path(self):
        if self.kind == "C":
            return f"implementations/{self.variant}.c"
        return f"proofs/{self.variant}.lean"

    @property
    def url(self):
        return f"{RAW}/{self.repository}/{self.revision}/{self.source_path}"

    def cache_path(self, cache):
        return cache / self.repository / self.revision / self.source_path


def read_manifest():
    data = MANIFEST.read_bytes()
    entries = []
    for repository, definition in json.loads(data).items():
        revision = definition["revision"]
        if not NAME.fullmatch(repository) or not HEX.fullmatch(revision):
            raise ValueError(f"Invalid repository or revision for {repository}")
        for variant, files in definition["variants"].items():
            if not NAME.fullmatch(variant) or set(files) != {"C", "Lean"}:
                raise ValueError(f"Invalid pair for {repository}/{variant}")
            for kind, blob in files.items():
                if not HEX.fullmatch(blob):
                    raise ValueError(f"Invalid blob hash for {repository}/{variant}/{kind}")
                entries.append(Entry(repository, revision, variant, kind, blob))
    return entries, hashlib.sha256(data).hexdigest()


def blob_hash(data):
    header = f"blob {len(data)}\0".encode("ascii")
    return hashlib.sha1(header + data).hexdigest()


def download(entry):
    for attempt in range(3):
        try:
            with urlopen(entry.url, timeout=20) as response:
                return response.read()
        except HTTPError as exc:
            if exc.code not in (429, 500, 502, 503, 504) or attempt == 2:
                raise
        except (TimeoutError, URLError):
            if attempt == 2:
                raise
        time.sleep(0.25 * 2**attempt)
    raise RuntimeError("Unreachable download state")


def atomic_write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile(dir=path.parent, delete=False) as file:
        temp = Path(file.name)
        try:
            file.write(data)
            file.close()
            temp.replace(path)
        finally:
            if temp.exists():
                temp.unlink()


def inventory(entry, cache, offline):
    path = entry.cache_path(cache)
    row = {"repository": entry.repository, "revision": entry.revision, "variant": entry.variant,
           "kind": entry.kind, "source_path": entry.source_path, "url": entry.url,
           "expected_git_blob_sha1": entry.expected_blob}
    try:
        data = path.read_bytes() if path.exists() else None
        if data is None or blob_hash(data) != entry.expected_blob:
            if offline:
                row["status"] = "missing_cache" if data is None else "hash_mismatch"
                if data is not None:
                    row["git_blob_sha1"] = blob_hash(data)
                return row
            data = download(entry)
        actual_blob = blob_hash(data)
        row.update(git_blob_sha1=actual_blob, bytes=len(data), sha256=hashlib.sha256(data).hexdigest())
        if actual_blob != entry.expected_blob:
            row["status"] = "hash_mismatch"
            return row
        if not path.exists() or path.read_bytes() != data:
            atomic_write(path, data)
        row["status"] = "hash_verified"
        source = data.decode("utf-8")
        if entry.kind == "C":
            row["include_directives"] = sorted(set(value.strip() for value in INCLUDE.findall(source)))
            row["has_driver_placeholder"] = "Insert simulation drivers here." in source
        else:
            row["lean_import_modules"] = sorted({
                module for line in IMPORT.findall(source)
                for module in line.split("--", maxsplit=1)[0].split()
            })
    except (OSError, UnicodeDecodeError) as exc:
        row.update(status="read_error", detail=str(exc).replace(str(cache), "<cache>"))
    return row


def syntax(entry, cache, command):
    try:
        result = subprocess.run([*command, *C_FLAGS, str(entry.cache_path(cache))],
                                text=True, capture_output=True, timeout=60)
    except subprocess.TimeoutExpired:
        return {"status": "timeout"}
    diagnostics = (result.stdout + result.stderr).strip().replace(str(cache) + "/", "")
    status = "failed" if result.returncode else ("accepted_with_diagnostics" if diagnostics else "accepted")
    return {"status": status, "returncode": result.returncode, "diagnostics": diagnostics,
            "warning_categories": dict(Counter(WARNING.findall(diagnostics)))}


def coverage(rows):
    result = {}
    for repo in sorted({row["repository"] for row in rows}):
        subset = [row for row in rows if row["repository"] == repo]
        c_rows = [row for row in subset if row["kind"] == "C"]
        lean_rows = [row for row in subset if row["kind"] == "Lean"]
        result[repo] = {
            "revision": subset[0]["revision"],
            "source_pairs": len(c_rows),
            "hash_verified": {
                kind: sum(row["status"] == "hash_verified" for row in rs)
                for kind, rs in (("C", c_rows), ("Lean", lean_rows))
            },
            "c_syntax": dict(Counter(
                row.get("c_syntax", {}).get("status", "unchecked") for row in c_rows)),
            "c_warning_categories_by_file": dict(sorted(Counter(
                category for row in c_rows
                for category in row.get("c_syntax", {}).get("warning_categories", {})
            ).items())),
            "c_include_directive_files": dict(sorted(Counter(
                directive for row in c_rows for directive in row.get("include_directives", [])
            ).items())),
            "c_files_with_driver_placeholder": sum(
                row.get("has_driver_placeholder") is True for row in c_rows),
            "lean_import_files": dict(sorted(Counter(
                module for row in lean_rows for module in row.get("lean_import_modules", [])
            ).items())),
            "lean_files_without_imports": sum(
                row.get("lean_import_modules") == [] for row in lean_rows),
        }
    return result


def run(args):
    entries, manifest_hash = read_manifest()
    cache = args.cache.resolve()
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        rows = list(pool.map(lambda entry: inventory(entry, cache, args.offline), entries))
    bad_hash = any(row["status"] != "hash_verified" for row in rows)
    compiler_version = None
    if args.check_c:
        command = shlex.split(os.environ.get("CC", "cc"))
        compiler_version = subprocess.check_output([*command, "--version"], text=True).strip()
        for entry, row in zip(entries, rows):
            if entry.kind == "C" and row["status"] == "hash_verified":
                row["c_syntax"] = syntax(entry, cache, command)

    totals = Counter(row["status"] for row in rows)
    c_totals = Counter(row.get("c_syntax", {}).get("status", "unchecked")
                       for row in rows if row["kind"] == "C")
    data = {
        "manifest": str(MANIFEST.relative_to(ROOT)), "manifest_sha256": manifest_hash,
        "hash_algorithm": "Git blob SHA-1 over header and unaltered source bytes; SHA-256 also recorded",
        "host": platform.platform(), "c_syntax_flags": list(C_FLAGS) if args.check_c else [],
        "compiler": compiler_version, "public_files": len(rows), "hash_status": dict(totals),
        "c_syntax_status": dict(c_totals), "repositories": coverage(rows), "files": rows,
    }
    if args.out:
        args.out.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    print(f"Verified {totals['hash_verified']}/{len(rows)} blobs")
    for repo, counts in data["repositories"].items():
        print(repo, counts["hash_verified"], counts["c_syntax"])
    return int(bad_hash or (args.check_c and c_totals["accepted"] +
                           c_totals["accepted_with_diagnostics"] != len(entries) // 2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=CACHE)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--offline", action="store_true", help="Only inspect already verified cache files")
    parser.add_argument("--check-c", action="store_true", help="Run C syntax checks without linking")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if not 1 <= args.jobs <= 8:
        parser.error("--jobs must be between 1 and 8")
    raise SystemExit(run(args))


if __name__ == "__main__":
    main()
