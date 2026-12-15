#!/usr/bin/env python3
"""Replay the live Euler wave components and sweeps with independent Lean Float."""

import argparse
import ctypes as ct
import hashlib
from importlib.util import module_from_spec, spec_from_file_location
import json
import os
from pathlib import Path
import platform
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
LEAN = ROOT / "Tests/EulerWavesDeployment.lean"
SYNTHESIS = HERE / "synthesis.json"
PIN_REV = "a736aa5f8b17efd225c4692404e2442361d06729"
PIN_SOURCE = "compressible_euler_2d.c"
PIN_SHA = "57c04f1aedeb877363c1814a1d79aa792cd6423fc3e95b9393b179c0333393a6"
PIN_BLOB = "0ccb1cf3ad6bdbca3d6a7bcedb54cb122b63814f"
DEFAULT_PIN = ROOT.parents[1] / f"work/public-pde/CompressibleEuler/{PIN_REV}/implementations/{PIN_SOURCE}"
PACKET_WIDTH = 65
COMPONENT_TOL = 5e-13
SWEEP_TOL = 5e-8
SWEEP_CONTROLS = tuple(f"{axis}_{term}" for axis in "xy" for term in ("minus", "plus", "internal"))
PUBLIC_CONTROLS = tuple(f"{axis}_{kind}" for axis in "xy" for kind in ("minus", "plus", "axis"))

_previous_spec = spec_from_file_location("previous_euler_float_verification", HERE.parent / "eu_generated/verify.py")
previous = module_from_spec(_previous_spec)
_previous_spec.loader.exec_module(previous)
protocol, compiler, records = previous.protocol, previous.compiler, previous.records
sys.path.insert(0, str(ROOT / "tools"))


def pin_source(path):
    pin = path.read_bytes()
    sha = hashlib.sha256(pin).hexdigest()
    blob = hashlib.sha1(f"blob {len(pin)}\0".encode() + pin).hexdigest()
    records.require((sha, blob) == (PIN_SHA, PIN_BLOB), "Pinned Euler source digest differs")
    return pin, {"repository": "lanyonai/CompressibleEuler", "revision": PIN_REV, "name": PIN_SOURCE,
                 "sha256": sha, "git_blob": blob}


def fingerprint():
    paths = (ROOT / "docs/EULER-WAVE-SYNTHESIS.md", LEAN, HERE / "ew_capture.c", Path(__file__).resolve(),
             ROOT / "tools/ew_synthesis.py", ROOT / "tools/ew_emit_c.py", ROOT / "tools/ew_emit_lean.py",
             ROOT / "CourantKernel/GeneratedEulerWaves.lean", ROOT / "specs/R39-STATEMENTS-v1.txt",
             HERE / "sweeps.c.inc", HERE / "generated.inc", SYNTHESIS, HERE.parent / "eu_generated/verify.py")
    return {**previous.source_hashes(), **{str(path.relative_to(ROOT)): records.digest(path) for path in paths}}


def capture_entries(lib, label):
    prefix = f"ew_{label}"
    minmax = getattr(lib, f"{prefix}_minmax")
    minmax.argtypes = [ct.c_double, ct.c_double, ct.c_void_p]
    minmax.restype = None
    components = getattr(lib, f"{prefix}_component")
    components.argtypes = [ct.c_int, ct.c_void_p, ct.c_void_p]
    components.restype = ct.c_int
    sweeps = getattr(lib, f"{prefix}_sweeps")
    sweeps.argtypes = [ct.c_size_t, ct.c_size_t, ct.c_void_p, ct.c_void_p, ct.c_void_p]
    sweeps.restype = ct.c_int
    capture = SimpleNamespace(eu_capture_minmax=minmax, eu_capture_component=components, eu_capture_sweeps=sweeps)
    if label == "public":
        capture.lanyon_euler_probe = lib.lanyon_euler_probe
    return capture


def build_c(folder, sources, pin=None, cc="clang"):
    version = compiler.version(cc)
    records.require("clang version" in version.lower(), "Use Clang to audit strict floating-point actions")
    c_flags = [*compiler.C_FLAGS, "-flto", "-fPIC", "-Wno-unused-function", "-Wno-unused-variable",
               "-Wno-unused-parameter", "-Wno-strict-prototypes", "-I", "solver", "-I", str(previous.ORIGINAL),
               "-I", str(folder)]
    if pin is not None:
        (folder / "upstream.c").write_bytes(pin)
    objects = []
    compiles = {}
    for name, contents in sources.items():
        source = folder / f"{name}.c"
        source.write_bytes(contents)
        obj = folder / f"{name}.o"
        recipe = [cc, *c_flags, f'-DCK_EW_CAPTURE_SOURCE="{source}"', f"-DCK_EW_CAPTURE_PREFIX=ew_{name}",
                  "-c", str(HERE / "ew_capture.c"), "-o", str(obj)]
        actions = compiler.compiler_actions(recipe)
        protocol.checked_command(recipe)
        objects.append(str(obj))
        compiles[name] = {"command": recipe, "actions": actions, "issued_source_sha256": records.digest(source)}
    image = folder / "euler-waves-capture.so"
    link = [cc, "-flto", "-shared", "-fPIC", *compiler.FP_FLAGS, *objects, "-lm", "-o", str(image)]
    if platform.system() == "Linux":
        link.insert(1, "-fuse-ld=lld")
    protocol.checked_command(link)
    lib = ct.CDLL(str(image))
    return {name: capture_entries(lib, name) for name in sources}, {
        "compiler_version": version, "compiles": compiles, "link": link, "library_sha256": records.digest(image)}


def build_lean(folder, lean, leanc):
    source = folder / "EulerWavesDeployment.c"
    replay = folder / "euler-waves-deployment"
    generate = [lean, *compiler.LEAN_FLAGS, "-c", str(source), str(LEAN.relative_to(ROOT))]
    recipe = [leanc, *compiler.FP_FLAGS, str(source), "-o", str(replay)]
    version = compiler.version(leanc)
    records.require("clang version" in version.lower(), "Use the strict Clang Lean backend")
    protocol.checked_command(generate)
    actions = compiler.compiler_actions(recipe)
    protocol.checked_command(recipe)
    return replay, {"lean_version": compiler.version(lean), "c_compiler_version": version,
                    "actions": actions, "generation_command": generate, "command": recipe,
                    "c_source_sha256": records.digest(source), "binary_sha256": records.digest(replay),
                    "toolchain": (ROOT / "lean-toolchain").read_text().strip()}


def fixtures():
    labels, states = previous.component_fixtures()
    stationary = np.array([1.0, 0.0, -0.0, 1.0])
    moving = np.array([1.25, -0.625, 0.375, 2.25])
    other = np.array([1.75, 0.25, -0.5, 1.875])
    edge = np.array([[stationary] * 3, [moving] * 3, [moving, moving, other], [other, moving, moving]])
    labels += ["zero_jump_signed", "zero_jump_moving", "copied_left", "copied_right"]
    states = np.concatenate((states, edge))
    # Replay the original independent Euler component fixtures as a separate block.
    from reference import conserved
    rng = np.random.default_rng(7828)
    primitive = rng.uniform([0.125, -2, -2, 0.02], [1.8, 2, 2, 2], size=(128, 4, 4))
    original = conserved(*np.moveaxis(primitive, -1, 0))
    left, right = original[:, 0], original[:, 3]
    center = 0.7 * left + 0.3 * right
    return {"dyadic_and_endpoints": (labels, states),
            "original_component_probes": ([f"original_{i:03}" for i in range(128)], np.stack((left, center, right), axis=1))}


def components(lib, axis, data):
    words = np.full((len(data), PACKET_WIDTH), np.nan)
    statuses = [lib.eu_capture_component(axis, q.ctypes.data, row.ctypes.data)
                for q, row in zip(data, words, strict=True)]
    records.require(not any(statuses), f"Inadmissible C component probe on axis {axis}: {statuses}")
    return words


def bounded(expected, actual, tolerance):
    records.require(expected.shape == actual.shape, "Compared output shapes differ")
    finite = np.isfinite(expected).all() and np.isfinite(actual).all()
    gap = float(np.max(np.abs(expected - actual))) if finite else None
    return {"passed": bool(finite and gap <= tolerance), "words": int(actual.size), "max_abs_gap": gap,
            "lean_sha256": protocol.field_digest(expected), "public_sha256": protocol.field_digest(actual)}


def component_report(name, labels, data, libraries, lean, folder):
    rows = []
    for axis in (0, 1):
        expected = previous.execute_lean(lean, folder, f"{name}-{axis}", ["components", str(axis)],
                                         data, (len(data), PACKET_WIDTH))
        generated = components(libraries["generated"], axis, data)
        public = components(libraries["public"], axis, data)
        bits = previous.compare(expected, generated)
        approximation = bounded(expected, public, COMPONENT_TOL)
        wave_gaps = {sign: bounded(expected[:, section], public[:, section], COMPONENT_TOL)
                     for sign, section in (("minus", slice(47, 51)), ("plus", slice(51, 55)))}
        guards_match = bool(np.array_equal(expected[:, 16:19], public[:, 16:19]))
        row = {"axis": axis, "passed": previous.equal(bits) and approximation["passed"] and guards_match,
               "generated": bits, "public": approximation, "public_wave_agreement": wave_gaps,
               "guard_decisions_match": guards_match, "guard_uses": int(np.count_nonzero(expected[:, 18]))}
        if name == "dyadic_and_endpoints":
            checks = {}
            for label in ("lo_invalid", "hi_invalid", "zero_jump_signed", "zero_jump_moving", "copied_left", "copied_right"):
                i = labels.index(label)
                sample = expected[i]
                if label in ("lo_invalid", "hi_invalid"):
                    flags = (0, 1, 1) if label == "lo_invalid" else (1, 0, 1)
                    checks[label] = tuple(sample[16:19]) == flags and all(
                        np.array_equal(sample[start:start + 4].view(np.uint64), data[i, 1].view(np.uint64)) for start in (19, 28))
                elif label.startswith("zero_jump"):
                    checks[label] = not np.any(sample[47:55]) and not np.any(sample[56:64])
                else:
                    checks[label] = all(np.array_equal(sample[start:start + 4], data[i, 1]) for start in (6, 10))
            row["explicit_checks"] = checks
            row["passed"] = row["passed"] and all(checks.values())
        rows.append(row)
    return {"name": name, "input_sha256": protocol.field_digest(data), "input_count": len(data), "labels": labels,
            "axes": rows, "passed": all(row["passed"] for row in rows)}


def sweep_report(name, grid, libraries, lean, folder):
    ny, nx, _ = grid.shape
    values = previous.execute_lean(lean, folder, name, ["sweeps", str(nx), str(ny)], grid, (2 * grid.size + 12,))
    expected = {"x": values[:grid.size].reshape(grid.shape),
                "xy": values[grid.size:2 * grid.size].reshape(grid.shape), "stats": values[-12:]}
    generated = previous.sweep(libraries["generated"], grid)
    public = previous.sweep(libraries["public"], grid)
    exact = {phase: previous.compare(data, generated[phase]) for phase, data in expected.items()}
    approximate = {phase: bounded(data, public[phase], SWEEP_TOL) for phase, data in expected.items()}
    native_count = [int(x) for x in expected["stats"][2:4]]
    public_count = [int(x) for x in public["stats"][2:4]]
    passed = all(previous.equal(item) for item in exact.values()) and all(item["passed"] for item in approximate.values())
    passed = passed and native_count == public_count
    evidence = {"fixture": name, "nx": nx, "ny": ny, "initial_sha256": protocol.field_digest(grid),
                "generated": exact, "public": approximate, "lean_flatten_counts_x_xy": native_count,
                "public_flatten_counts_x_xy": public_count, "lean_stats_bits": previous.float_words(expected["stats"])}
    if name == "one_cell":
        signs = {phase: previous.float_words(generated[phase].reshape(-1)) for phase in ("x", "xy")}
        evidence["singleton_zero_words"] = signs
        passed = passed and all(bits == [previous.ZN] * 4 for bits in signs.values())
    if name == "uniform_moving":
        zero_rates = {phase: not np.any(generated[phase]) and not np.any(public[phase]) for phase in ("x", "xy")}
        evidence["uniform_rate_zero"] = zero_rates
        passed = passed and all(zero_rates.values())
    if name == "retry_and_flatten":
        passed = passed and native_count[1] > 0
    return {**evidence, "passed": passed}


def sweep_fixtures():
    grids = previous.sweep_fixtures()
    grids["uniform_moving"] = np.broadcast_to(np.array([1.25, -0.625, 0.375, 2.25]), (3, 4, 4)).copy()
    return grids


def mutation_reports(folder, cc, pin, pin_path, libraries, graph, grid, component_data):
    from ew_emit_c import generated_source, public_source
    from ew_synthesis import mutate_graph

    requests = ([('sweep', kind) for kind in SWEEP_CONTROLS] + [('generated', kind) for kind in ("sign", "axis")] +
                [('public_call', kind) for kind in PUBLIC_CONTROLS])
    original_sweeps = {name: previous.sweep(lib, grid) for name, lib in libraries.items()}
    original_components = {name: [components(lib, axis, component_data) for axis in (0, 1)]
                           for name, lib in libraries.items()}
    rows = []
    for family, kind in requests:
        result = {"family": family, "kind": kind, "passed": False}
        try:
            scratch = folder / f"{family}-{kind}"
            scratch.mkdir()
            if family == "sweep":
                caller, source = "generated", generated_source(sweep_mutation=kind)
            elif family == "public_call":
                caller, source = "public", public_source(wave_mutation=kind, pin_path=pin_path)
            else:
                caller, source = "generated", generated_source(mutate_graph(graph, kind))
            ordinary = generated_source() if caller == "generated" else public_source(pin_path=pin_path)
            records.require(source != ordinary, "The mutation did not change the issued translation unit")
            native, result["build"] = build_c(scratch, {caller: source}, pin if caller == "public" else None, cc)
            lib = native[caller]
            changed = previous.sweep(lib, grid)
            sweeps = {phase: previous.compare(original_sweeps[caller][phase], changed[phase]) for phase in ("x", "xy")}
            result["sweeps"] = sweeps
            result["passed"] = sweeps["xy"]["finite_mismatches"] > 0 and not sweeps["xy"]["nonfinite_words"]
            if family in ("sweep", "public_call"):
                x = kind.startswith("x_")
                result["passed"] = result["passed"] and bool(sweeps["x"]["finite_mismatches"]) == x and not sweeps["x"]["nonfinite_words"]
            if family != "sweep":
                wave_fields = {"minus": (slice(47, 51), slice(56, 60)), "plus": (slice(51, 55), slice(60, 64))}
                by_axis = {}
                for axis in (0, 1):
                    mutated = components(lib, axis, component_data)
                    original = original_components[caller][axis]
                    by_axis["xy"[axis]] = {sign: previous.compare(np.concatenate([original[:, s] for s in sections], axis=1),
                                                                  np.concatenate([mutated[:, s] for s in sections], axis=1))
                                           for sign, sections in wave_fields.items()}
                result["wave_outputs"] = by_axis
                if family == "public_call":
                    expected_axis, expected_sign = kind.split("_")
                    for axis, signs in by_axis.items():
                        for sign, evidence in signs.items():
                            expect_change = axis == expected_axis and expected_sign in (sign, "axis")
                            result["passed"] = (result["passed"] and bool(evidence["finite_mismatches"]) == expect_change
                                                and not evidence["nonfinite_words"])
                else:
                    result["passed"] = result["passed"] and any(evidence["finite_mismatches"] for signs in by_axis.values()
                                                                 for evidence in signs.values())
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            result["error"] = str(error)
        rows.append(result)
    return rows


def run_suite(args, folder, report):
    from ew_emit_c import generated_source, public_source, render
    from ew_synthesis import synthesize

    report["sources_sha256"] = fingerprint()
    graph = synthesize()
    report["graph_sha256"] = hashlib.sha256(graph.canonical_bytes()).hexdigest()
    records.require(render(graph).encode() == (HERE / "generated.inc").read_bytes(), "The emitted component and sweep source changed")
    pin, report["pin"] = pin_source(args.source)
    units = {"generated": generated_source(), "public": public_source(pin_path=args.source)}
    check_issued_sources(units, report["graph_sha256"])
    libraries, builds = build_c(folder, units, pin, args.cc)
    lean, builds["lean"] = build_lean(folder, args.lean, args.leanc)
    report["build"] = builds
    report["minmax"] = previous.minmax_probe(libraries, lean, folder)
    all_fixtures = fixtures()
    report["components"] = [component_report(name, labels, data, libraries, lean, folder)
                            for name, (labels, data) in all_fixtures.items()]
    public_probes = runpy.run_path(str(previous.ORIGINAL / "verify.py"))["probe_components"]
    report["existing_public_component_probes"] = public_probes(libraries["public"])
    grids = sweep_fixtures()
    report["sweeps"] = [sweep_report(name, grid, libraries, lean, folder) for name, grid in grids.items()]
    report["mutations"] = mutation_reports(folder, args.cc, pin, args.source, libraries, graph, grids["rectangular_dyadic"],
                                          all_fixtures["dyadic_and_endpoints"][1])
    records.require(fingerprint() == report["sources_sha256"], "A bound source changed during execution")
    records.require(pin_source(args.source)[0] == pin, "The public source changed during execution")
    report["passed"] = (report["minmax"]["passed"] and report["existing_public_component_probes"]["all_match_threshold"] and
                        all(row["passed"] for key in ("components", "sweeps", "mutations") for row in report[key]))


def check_issued_sources(units, graph_sha):
    manifest = json.loads(SYNTHESIS.read_text())
    expected = {name: row["issued_source_sha256"] for name, row in manifest["splice"]["sources"].items()}
    records.require(expected == {k: hashlib.sha256(src).hexdigest() for k, src in units.items()} and
                    manifest["graph_sha256"] == graph_sha, "Issued Euler wave sources differ from the synthesis manifest")


def check_archive(report, pin_path):
    from ew_emit_c import generated_source, public_source
    from ew_synthesis import synthesize

    records.require(report["schema"] == 1 and report["passed"] is True, "Euler wave archive failed")
    records.require(report["sources_sha256"] == fingerprint(), "Euler wave source ledger changed")
    records.require(report["pin"] == pin_source(pin_path)[1], "Archived Euler pin differs")
    records.require(report["graph_sha256"] == hashlib.sha256(synthesize().canonical_bytes()).hexdigest(),
                    "Archived Euler wave graph differs")
    records.require(report["component_tolerance"] == COMPONENT_TOL and report["public_rate_tolerance"] == SWEEP_TOL,
                    "Archived tolerances differ")

    def exact(entry, count):
        return (entry["words"] == count and previous.equal(entry) and not entry["zero_sign_differences"]
                and not entry["finite_mismatches"] and entry["expected_sha256"] == entry["observed_sha256"])

    def approximate(entry, count, tolerance):
        gap = entry["max_abs_gap"]
        return entry["passed"] is True and entry["words"] == count and gap is not None and 0 <= gap <= tolerance

    compiles = report["build"]["compiles"]
    units = {"generated": generated_source(), "public": public_source(pin_path=pin_path)}
    check_issued_sources(units, report["graph_sha256"])
    records.require(set(compiles) == set(units), "Archived Euler compilation units differ")
    for name, source in units.items():
        compile_record = compiles[name]
        records.require(compile_record["issued_source_sha256"] == hashlib.sha256(source).hexdigest() and
                        {"-O3", "-std=c11", "-flto", "-fno-fast-math", "-ffp-contract=off"} <= set(compile_record["command"]) and
                        len(compile_record["actions"]) == 1 and compile_record["actions"][0]["fp_contract"] == "off",
                        "Archived Euler compile record differs")

    pos, neg = previous.ZP, previous.ZN
    signed_zero_rows = [[neg, pos, pos], [neg, pos, pos], [neg, neg, pos], [pos, pos, pos]]
    minmax = report["minmax"]
    records.require(minmax["passed"] is True and set(minmax["zero_output_bits"]) == {"lean", "generated", "public"}
                    and set(minmax["peers"]) == {"generated", "public"}
                    and all(rows == signed_zero_rows for rows in minmax["zero_output_bits"].values())
                    and all(exact(row, 24) for row in minmax["peers"].values()), "Signed-zero archive differs")

    blocks = fixtures()
    records.require([row["name"] for row in report["components"]] == list(blocks), "Component coverage differs")
    for row in report["components"]:
        labels, data = blocks[row["name"]]
        records.require(row["passed"] is True and row["labels"] == labels and row["input_count"] == len(data)
                        and row["input_sha256"] == protocol.field_digest(data)
                        and [a["axis"] for a in row["axes"]] == [0, 1], "Component replay inputs differ")
        for axis in row["axes"]:
            words = len(data) * PACKET_WIDTH
            records.require(axis["passed"] is True and exact(axis["generated"], words)
                            and approximate(axis["public"], words, COMPONENT_TOL) and axis["guard_decisions_match"] is True,
                            "Archived component comparison failed")
            records.require(set(axis["public_wave_agreement"]) == {"minus", "plus"} and all(
                approximate(x, 4 * len(data), COMPONENT_TOL) for x in axis["public_wave_agreement"].values()),
                "Archived public wave comparison failed")
            if row["name"] == "dyadic_and_endpoints":
                expected = {"lo_invalid", "hi_invalid", "zero_jump_signed", "zero_jump_moving", "copied_left", "copied_right"}
                records.require(set(axis["explicit_checks"]) == expected and all(axis["explicit_checks"].values()),
                                "Archived guard and endpoint coverage differs")

    grids = sweep_fixtures()
    records.require([row["fixture"] for row in report["sweeps"]] == list(grids), "Sweep coverage differs")
    for row in report["sweeps"]:
        grid = grids[row["fixture"]]
        records.require(row["passed"] is True and (row["ny"], row["nx"]) == grid.shape[:2]
                        and row["initial_sha256"] == protocol.field_digest(grid)
                        and row["lean_flatten_counts_x_xy"] == row["public_flatten_counts_x_xy"]
                        and set(row["generated"]) == set(row["public"]) == {"x", "xy", "stats"}, "Archived sweep inputs differ")
        for phase, count in (("x", grid.size), ("xy", grid.size), ("stats", 12)):
            records.require(exact(row["generated"][phase], count) and approximate(row["public"][phase], count, SWEEP_TOL),
                            "Archived sweep comparison failed")
        if row["fixture"] == "one_cell":
            records.require(row["singleton_zero_words"] == {phase: [neg] * 4 for phase in ("x", "xy")},
                            "Archived singleton signed-zero rates differ")
        if row["fixture"] == "uniform_moving":
            records.require(row["uniform_rate_zero"] == {"x": True, "xy": True}, "Archived uniform rates differ")
        if row["fixture"] == "retry_and_flatten":
            records.require(row["lean_flatten_counts_x_xy"] == [4, 6], "Archived retry fallback counts differ")

    original = report["existing_public_component_probes"]
    records.require(original["cases_per_axis"] == 128 and original["all_match_threshold"] is True and
                    all(0 <= original[key] <= COMPONENT_TOL for key in ("flux_max_abs_diff", "fluctuations_max_abs_diff",
                        "minmod_max_abs_diff", "speed_pair_max_abs_diff", "native_flux_fluctuation_identity_max_abs_diff")),
                    "Archived original public probe gate failed")
    expected_controls = ([('sweep', kind) for kind in SWEEP_CONTROLS] + [('generated', kind) for kind in ("sign", "axis")] +
                         [('public_call', kind) for kind in PUBLIC_CONTROLS])
    records.require([(item["family"], item["kind"]) for item in report["mutations"]] == expected_controls,
                    "Mutation coverage differs")
    for row in report["mutations"]:
        family, kind = row["family"], row["kind"]
        sweeps = row["sweeps"]
        records.require(row["passed"] is True and sweeps["xy"]["finite_mismatches"] > 0 and
                        all(not phase["nonfinite_words"] for phase in sweeps.values()), "Archived mutation lacks a finite witness")
        if family in ("sweep", "public_call"):
            records.require(bool(sweeps["x"]["finite_mismatches"]) == kind.startswith("x_"), "Mutation changed the wrong sweep")
        if family == "public_call":
            axis, term = kind.split("_")
            waves = row["wave_outputs"]
            records.require(set(waves) == {"x", "y"}, "Public mutation axis coverage differs")
            for direction, signs in waves.items():
                records.require(set(signs) == {"minus", "plus"} and all(not item["nonfinite_words"] and
                    bool(item["finite_mismatches"]) == (direction == axis and term in (sign, "axis"))
                    for sign, item in signs.items()), "Public mutation changed the wrong fluctuation")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", default=os.environ.get("CC", "clang"))
    parser.add_argument("--lean", default="lean")
    parser.add_argument("--leanc", default="leanc")
    parser.add_argument("--source", type=Path, default=DEFAULT_PIN, help="pinned compressible_euler_2d.c")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--output", type=Path)
    mode.add_argument("--check-report", type=Path, help="recheck an archived report without compiling or running native code")
    args = parser.parse_args(argv)
    if args.check_report is not None:
        check_archive(json.loads(args.check_report.read_text()), args.source)
        return 0
    records.require(not args.output.exists(), f"Archive already exists: {args.output}")
    report = {"schema": 1, "passed": False, "components": [], "sweeps": [], "mutations": [],
              "component_tolerance": COMPONENT_TOL, "public_rate_tolerance": SWEEP_TOL,
              "host": {"platform": platform.platform(), "machine": platform.machine(), "python": platform.python_version(),
                       "numpy": np.__version__}}
    with TemporaryDirectory(prefix="ck-euler-waves-") as name:
        folder = Path(name).resolve()
        prefixes = [(str(folder), "$BUILD"), (str(ROOT), "$REPO"), (str(Path.home()), "$USER_HOME")]
        try:
            lean_prefix = protocol.checked_command([args.lean, "--print-prefix"]).strip()
            if lean_prefix:
                prefixes.insert(0, (lean_prefix, "$LEAN_PREFIX"))
            run_suite(args, folder, report)
        except (OSError, ValueError, AssertionError, subprocess.CalledProcessError) as error:
            report.update(passed=False, error=str(error))
        with args.output.open("x") as output:
            json.dump(compiler.sanitize(report, prefixes), output, indent=2, allow_nan=False)
            output.write("\n")
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
