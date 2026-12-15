#!/usr/bin/env python3
"""Compile a checked linear wave system or regenerate one archived wave preset."""

import argparse
from dataclasses import asdict
import hashlib
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import linear_wave
import linear_wave_c
import linear_wave_contract


ROOT = linear_wave.ROOT
PRESETS = ("pulse", "maxwell", "burgers", "euler")
MATRIX_SOURCES = (
    "tools/compile_waves.py",
    "tools/linear_wave.py",
    "tools/linear_wave_c.py",
    "tools/linear_wave_contract.py",
    "tools/check_axiom_manifest.py",
    "tools/linear_wave_lean.py",
    "solver/linear_wave/axis.c.in",
    "solver/linear_wave/driver.c.in",
    "CourantKernel/MatrixWave.lean",
    "CourantKernel/AxiomAudit.lean",
    "CourantKernel/BurgersLine.lean",
    "CourantKernel/Minmod.lean",
    "Tests/R40Signatures.lean",
    "specs/R40-STATEMENTS-v1.txt",
    "lean-toolchain",
    "lakefile.toml",
    "lake-manifest.json",
    "docs/MATRIX-WAVE-COMPILER.md",
)
AXIOMS = {"propext", "Classical.choice", "Quot.sound"}
LEAN_FLAGS = ("-DwarningAsError=true",)
LEAN_BUILD = ("lake", "build", "--wfail", "CourantKernel.MatrixWave", "CourantKernel.AxiomAudit",
              "Tests.R40Signatures")


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _text(value):
    return value.encode("utf-8")


def _matrix_sources():
    """Include the local Lean reference's full import chain."""
    seen = set()
    pending = ["CourantKernel/AxiomAudit.lean", "CourantKernel/MatrixWave.lean", "Tests/R40Signatures.lean"]
    while pending:
        name = pending.pop()
        if name in seen:
            continue
        seen.add(name)
        source = (ROOT / name).read_text(encoding="utf-8")
        for module in re.findall(r"(?m)^import (CourantKernel(?:\.\w+)+)\s*$", source):
            pending.append(module.replace(".", "/") + ".lean")
    return sorted(set(MATRIX_SOURCES) | seen)


def matrix_artifacts(spec):
    """Return matrix source artifacts and a separately extensible manifest."""
    import linear_wave_lean

    sources = {name: _sha((ROOT / name).read_bytes()) for name in _matrix_sources()}
    graph = linear_wave.synthesize(spec)
    c = linear_wave_c.render(graph)
    dispatch = linear_wave_contract.check_dispatch(c, spec.dimensions)
    artifacts = {
        "waves.c": _text(c),
        "waves.h": _text(linear_wave_c.header()),
        "Waves.lean": _text(linear_wave_lean.render(graph)),
        "InstanceSignatures.lean": _text(linear_wave_contract.render_signatures(spec.components, spec.dimensions)),
        "graph.json": graph.canonical_bytes(),
        "spec.json": linear_wave.canonical_bytes({"version": 1, "matrices": spec.matrices}),
    }
    manifest = {
        "version": 1,
        "backend": "signed-partial-permutation-waves",
        "dimensions": spec.dimensions,
        "components": spec.components,
        "graph_sha256": _sha(artifacts["graph.json"]),
        "artifacts_sha256": {name: _sha(data) for name, data in artifacts.items()},
        "source_sha256": sources,
        "search": {"selected": graph.selected, "candidates": [asdict(c) for c in graph.candidates],
                   "cost": "Scalar arithmetic nodes per scalar graph traversal. Literals cost zero.",
                   "order_requirement": "Ordered scalar expression trees and canonical block coordinates."},
        "native": {"flags": list(linear_wave_c.FLAGS),
                   "symbols": ["ck_linear_wave_euler", "ck_linear_wave_solve"],
                   "constraints": "Periodic unit domain, nonnegative directional scales with exact sum at most 1/2.",
                   "dispatch": dispatch},
        "proof": {"checked": False, "artifact": "Waves.lean", "signatures": "InstanceSignatures.lean"},
    }
    return artifacts, manifest


def _historical_pulse(graph):
    """Regenerate the original timing build, including its libc tie behavior."""
    import pulse_c

    source = pulse_c.render(graph)
    for stage in graph.stages:
        for node in stage.nodes:
            if node.op in ("fmin", "fmax"):
                current = pulse_c._expr(node)
                historical = f"{node.op}(" + ", ".join(f"v_{arg}" for arg in node.args) + ")"
                linear_wave.require(source.count(current) == 1, "Unexpected pulse speed expression")
                source = source.replace(current, historical)
    return source


def _archive_preset(name):
    if name == "pulse":
        import pulse_graph
        import pulse_lean

        graph = pulse_graph.default_graph()
        return ("periodic-pulse-predictor", graph,
                [(_historical_pulse, "benchmarks/lanyon/pulse/m4-max/pulse.c", "Pulse.c"),
                 (pulse_lean.render_real, "CourantKernel/Pulse.lean", "Pulse.lean")])
    if name == "maxwell":
        import mx_emit_c
        import mx_emit_lean
        import mx_synthesis

        return ("vacuum-maxwell-characteristics", mx_synthesis.synthesize(),
                [(mx_emit_c.render, "solver/mx_generated.h", "mx_generated.h"),
                 (mx_emit_lean.render, "CourantKernel/GeneratedMaxwell.lean", "GeneratedMaxwell.lean")])
    if name == "burgers":
        import bw_emit_c
        import bw_emit_lean
        import bw_synthesis

        return ("burgers-explicit-waves", bw_synthesis.synthesize(),
                [(bw_emit_c.render, bw_synthesis.C_SOURCE, "generated.c"),
                 (bw_emit_lean.render, bw_synthesis.LEAN_SOURCE, "GeneratedBurgersWaves.lean")])
    if name == "euler":
        import ew_emit_c
        import ew_emit_lean
        import ew_synthesis

        return ("euler-explicit-waves", ew_synthesis.synthesize(),
                [(ew_emit_c.render, ew_synthesis.C_SOURCE, "generated.inc"),
                 (ew_emit_lean.render, ew_synthesis.LEAN_SOURCE, "GeneratedEulerWaves.lean")])
    raise ValueError(f"Unknown preset: {name}")


def preset_artifacts(name):
    """Run the existing generators and require byte identity with frozen sources."""
    backend, graph, recipe = _archive_preset(name)
    graph_bytes = graph.canonical_bytes()
    artifacts = {"graph.json": graph_bytes}
    archived = {}
    for render, checked_path, output_name in recipe:
        data = _text(render(graph))
        linear_wave.require(data == (ROOT / checked_path).read_bytes(), f"Preset source drift: {checked_path}")
        artifacts[output_name] = data
        archived[output_name] = {"path": checked_path, "sha256": _sha(data)}
    manifest = {
        "version": 1,
        "backend": backend,
        "preset": name,
        "generalization": False,
        "graph_sha256": _sha(graph_bytes),
        "archived_byte_checks": archived,
        "proof": {"checked": False, "scope": "Source regeneration against the archived Lean file."},
    }
    return artifacts, manifest


def _check_lean(staging, source, signatures, components, dimensions):
    from check_axiom_manifest import _strip_comments

    text = _strip_comments(source.decode())
    linear_wave.require(not re.search(r"\b(?:axiom|sorry|admit|native_decide|implemented_by|extern)\b", text),
                        "Generated Lean includes an unsupported proof escape")
    printed = tuple(re.findall(r"(?m)^#print axioms ([\w.]+)\s*$", text))
    names = {f"{linear_wave_contract.NAMESPACE}.{name}"
             for name in linear_wave_contract.statement_types(components, dimensions)}
    linear_wave.require(set(printed) == names and len(printed) == len(names),
                        "Generated Lean misses required axiom checks")
    build = subprocess.run(LEAN_BUILD, cwd=ROOT, capture_output=True, text=True, timeout=180)
    linear_wave.require(build.returncode == 0, f"Lean dependency build failed:\n{build.stdout}{build.stderr}")
    audit_file = staging / "CheckedInstance.lean"
    import_line, signature_body = signatures.split(b"\n", 1)
    linear_wave.require(import_line == b"import Waves", "Invalid Lean signature module header")
    audit_file.write_bytes(source + b"\n" + signature_body)
    command = ["lake", "env", "lean", *LEAN_FLAGS, f"--root={staging}", str(audit_file)]
    result = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, timeout=180)
    audit_file.unlink()
    linear_wave.require(result.returncode == 0, f"Lean verification failed:\n{result.stdout}{result.stderr}")
    observed = {}
    audit = re.compile(r"(?m)^'([^'\n]+)'\s+(?:depends on axioms:\s*\[([^\]]*)\]|"
                       r"does not depend on any axioms)\s*$")
    linear_wave.require(not audit.sub("", result.stdout).strip(), f"Unexpected Lean audit output:\n{result.stdout}")
    for m in audit.finditer(result.stdout):
        linear_wave.require(m[1] in names and m[1] not in observed, f"Unexpected Lean audit: {m[1]}")
        values = [name.strip() for name in m[2].split(",")] if m[2] else []
        linear_wave.require(set(values) <= AXIOMS, f"Unexpected axioms for {m[1]}: {values}")
        observed[m[1]] = values
    linear_wave.require(set(observed) == set(names), "Incomplete Lean axiom audit")
    return {"checked": True, "artifact": "Waves.lean", "signatures": "InstanceSignatures.lean",
            "ascriptions_checked": len(names), "flags": list(LEAN_FLAGS), "dependency_build": list(LEAN_BUILD),
            "axioms": observed}


def _build(output, artifacts, manifest, *, check_lean=False):
    with tempfile.TemporaryDirectory(prefix=".compile-waves-", dir=output.parent) as directory:
        staging = Path(directory) / "result"
        staging.mkdir()
        for name, data in artifacts.items():
            (staging / name).write_bytes(data)
        if check_lean:
            manifest["proof"] = _check_lean(staging, artifacts["Waves.lean"], artifacts["InstanceSignatures.lean"],
                                                   manifest["components"], manifest["dimensions"])
        for name, digest in manifest.get("source_sha256", {}).items():
            linear_wave.require(_sha((ROOT / name).read_bytes()) == digest, f"Compiler source changed: {name}")
        (staging / "manifest.json").write_bytes(linear_wave.canonical_bytes(manifest))
        if os.path.lexists(output):
            raise FileExistsError(f"Output already exists: {output}")
        staging.rename(output)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--spec", type=Path, help="Version 1 JSON flux matrices")
    source.add_argument("--preset", choices=PRESETS, help="Regenerate one frozen, equation-specific backend")
    proof = parser.add_mutually_exclusive_group()
    proof.add_argument("--check-lean", action="store_true", help="Check the emitted matrix instance (default)")
    proof.add_argument("--emit-only", action="store_true", help="Emit matrix proofs for a separate Lean check")
    parser.add_argument("--output", type=Path, required=True, help="New output directory")
    args = parser.parse_args(argv)
    output = args.output.absolute()
    if os.path.lexists(output):
        parser.error(f"output already exists: {output}")
    if args.preset and (args.check_lean or args.emit_only):
        parser.error("Lean check options apply to matrix specifications")
    try:
        if args.preset:
            artifacts, manifest = preset_artifacts(args.preset)
        else:
            artifacts, manifest = matrix_artifacts(linear_wave.load_spec(args.spec))
        _build(output, artifacts, manifest, check_lean=bool(args.spec and not args.emit_only))
    except (ValueError, OSError, TypeError, RecursionError, subprocess.TimeoutExpired) as error:
        print(f"{parser.prog}: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
