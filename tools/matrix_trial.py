"""Reproduce the preregistered matrix generalization experiment in a new directory."""

import argparse
import hashlib
import itertools
import json
from pathlib import Path
import struct
import subprocess
import sys
import numpy as np

import compile_waves
import matrix_accuracy as accuracy
import matrix_float
from matrix_accuracy import ROOT, require

BASE = ROOT / "benchmarks/matrix"
FREEZE = BASE / "freeze.json"


def inventory():
    paths = set(compile_waves._matrix_sources()) | set(matrix_float.source_hashes())
    paths.update(
        (
            "tools/matrix_accuracy.py",
            "tools/matrix_trial.py",
            "tools/test_matrix_accuracy.py",
            "tools/test_linear_wave_compiler.py",
            "docs/MATRIX-TRIAL.md",
            "tools/check_repo_contracts.py",
            "benchmarks/matrix/synthetic.json",
        )
    )
    paths.update(f"benchmarks/matrix/calibration-{i}.json" for i in range(1, 6))
    hashes = {
        name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in paths
    }
    return (json.dumps(hashes, sort_keys=True, separators=(",", ":")) + "\n").encode()


def draws(seed):
    for counter in itertools.count():
        yield from hashlib.sha256(seed + counter.to_bytes(8, "big")).digest()


def fixtures(seed):
    stream = draws(seed)

    def draw(b):
        return next(x for x in stream if x < 256 - 256 % b) % b

    def sign():
        return 2 * draw(2) - 1

    def shuffle(n):
        p = list(range(n))
        for i in range(n - 1, 0, -1):
            j = draw(i + 1)
            p[i], p[j] = p[j], p[i]
        return p

    while True:
        p = shuffle(3)
        signs = [sign() for _ in range(3)]
        if p != [0, 1, 2] and len(set(signs)) > 1:
            break
    identity = np.eye(3, dtype=int)
    transform = identity[p] * np.array(signs)[:, None]
    axes = np.zeros((2, 3, 3), dtype=int)
    for i in range(2):
        axes[i, 0, i + 1] = axes[i, i + 1, 0] = 1
    m = 4 + draw(3)

    def axis():
        order = shuffle(m)
        matrix = np.zeros((m, m), dtype=int)
        for a, b in ((0, 1), (2, 3)):
            i, j = order[a], order[b]
            matrix[i, j] = matrix[j, i] = sign()
        for i in order[4:]:
            matrix[i, i] = draw(3) - 1
        return matrix

    while True:
        x, y = axis(), axis()
        if not np.array_equal(x @ y, y @ x):
            break
    for name, T, matrices in (
        ("acoustics", identity, axes),
        ("permuted", transform, transform @ axes @ transform.T),
        ("synthetic", None, np.stack([x, y])),
    ):
        count = 35 * matrices.shape[1]
        initial = struct.pack(
            f"<{count}d", *((next(stream) - 128) / 128 for _ in range(count))
        )
        yield name, T, dict(version=1, matrices=matrices.tolist()), initial


def run_one(folder, T, spec, initial):
    folder.mkdir()
    (folder / "initial.f64le").write_bytes(initial)
    if T is None:
        accuracy.build(spec, folder)
        result = dict(passed=True)
    else:
        half = float.fromhex("0x1.6a09e667f3bcdp-1")
        modes = [
            ([1, 0], [1, 1, 0], 1),
            ([0, 1], [1, 0, 1], 1),
            ([1, 1], [1, half, half], 2 * half),
            ([1, 0], [1, -1, 0], -1),
        ]
        cases = [(k, (T @ v).tolist(), speed) for k, v, speed in modes]
        result = accuracy.study(spec, cases, folder, (T @ [0, 0, 1]).tolist())
        result["transform"] = T.tolist()
    issued = folder / "issued"
    manifest = json.loads((issued / "manifest.json").read_text())
    require(
        manifest["proof"]["checked"] and len(manifest["proof"]["axioms"]) == 30,
        "Incomplete proof",
    )
    result["theorems"] = 30
    (folder / "solver.so").unlink()
    status = subprocess.run(
        [
            sys.executable,
            "-B",
            "tools/matrix_float.py",
            "--spec",
            str(folder / "input.json"),
            "--nx",
            "7",
            "--ny",
            "5",
            "--steps",
            "3",
            "--initial",
            str(folder / "initial.f64le"),
            "--c-source",
            str(issued / "waves.c"),
            "--output",
            str(folder / "float.json"),
        ],
        cwd=ROOT,
    )
    report = json.loads((folder / "float.json").read_text())
    (row,) = report["cases"]
    result["words"] = sum(r["words"] for r in row["phases"].values())
    result["passed"] &= (
        status.returncode == 0
        and report["passed"]
        and row["mismatched_words"] == 0
        and result["words"] == 350 * len(spec["matrices"][0])
        and row["initial_sha256"] == hashlib.sha256(initial).hexdigest()
    )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    output = parser.parse_args().output.resolve()
    frozen = FREEZE.read_bytes()
    require(frozen == inventory(), "Frozen sources changed")
    seed = hashlib.sha256(frozen).digest()
    output.mkdir()
    systems = {}
    for name, T, spec, initial in fixtures(seed):
        systems[name] = accuracy.record(run_one, output / name, T, spec, initial)
    intact = frozen == inventory() == FREEZE.read_bytes()
    passed = intact and len(systems) == 3 and all(r["passed"] for r in systems.values())
    result = dict(
        freeze_sha256=seed.hex(), sources_intact=intact, systems=systems, passed=passed
    )
    (output / "results.json").write_text(
        json.dumps(result, allow_nan=False, indent=2) + "\n"
    )
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
