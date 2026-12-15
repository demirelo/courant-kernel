#!/usr/bin/env python3
"""Compare Euler components and live handwritten sweeps with independent Lean Float."""

import argparse
import ctypes as ct
import hashlib
from importlib.util import module_from_spec, spec_from_file_location
import json
import os
from pathlib import Path
import platform
import random
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ORIGINAL = HERE.parent / "euler"
DRIVER = ROOT / "solver/euler.c"
GENERATED = HERE / "generated.inc"
LEAN = ROOT / "Tests/EulerDeployment.lean"
MUTATIONS = ("pressure_axis", "transverse_flux", "speed", "dissipation", "limiter", "guard", "cut", "sweep_sign")
PACKET_WIDTH = 57
ZP, ZN = "0000000000000000", "8000000000000000"

_verify_spec = spec_from_file_location("burgers_trace_tools", HERE.parent / "bg_generated/verify.py")
protocol = module_from_spec(_verify_spec)
_verify_spec.loader.exec_module(protocol)
sys.path.insert(0, str(ORIGINAL))
compiler = protocol.original
records = protocol.records


def source_hashes():
    manifest = ORIGINAL / "optimized-paired-m4-max.json"
    pinned = json.loads(manifest.read_text())["source_sha256"]
    files = {"euler.c": DRIVER, "euler.h": ROOT / "solver/euler.h",
             **{name: ORIGINAL / name for name in ("probe.c", "euler_pinned.inc", "run.py")}}
    records.require(set(pinned) == set(files), "Optimized Euler source ledger differs")
    bound = {}
    for name, path in files.items():
        actual = records.digest(path)
        records.require(pinned[name] == actual, f"Frozen Euler source changed: {name}")
        bound[str(path.relative_to(ROOT))] = actual
    sources = (manifest, ROOT / "CourantKernel/GeneratedBurgersWaves.lean", ROOT / "lake-manifest.json", ROOT / "CourantKernel/GeneratedEuler.lean", ROOT / "tools/eu_emit_lean.py",
               ROOT / "tools/bg_synthesis.py", HERE / "synthesis.json", ORIGINAL / "reference.py", ORIGINAL / "verify.py", ROOT / "docs/EULER-SYNTHESIS-PRD.md",
               ROOT / "tools/eu_emit_c.py", ROOT / "tools/eu_synthesis.py", GENERATED, HERE / "capture.c", LEAN,
               Path(__file__).resolve(), ROOT / "lean-toolchain", HERE.parent / "bg_generated/verify.py",
               HERE.parent / "burgers_trace/run.py", HERE.parent / "burgers_trace/records.py")
    return {**bound, **{str(path.relative_to(ROOT)): records.digest(path) for path in sources}}


def build_c(folder, source, cc="clang"):
    driver = folder / "driver.c"
    driver.write_bytes(source)
    image = folder / "euler-capture.so"
    recipe = [cc, *compiler.C_FLAGS, "-fPIC", "-shared", "-I", "solver", f'-DCK_EULER_CAPTURE_SOURCE="{driver}"',
              str(HERE / "capture.c"), "-lm", "-o", str(image)]
    version = compiler.version(cc)
    records.require("clang version" in version.lower(), "Use Clang for the checked finite-zero convention")
    actions = compiler.compiler_actions(recipe)
    protocol.checked_command(recipe)
    native = ct.CDLL(str(image))
    native.eu_capture_component.argtypes = [ct.c_int, ct.c_void_p, ct.c_void_p]
    native.eu_capture_component.restype = ct.c_int
    native.eu_capture_sweeps.argtypes = [ct.c_size_t, ct.c_size_t, ct.c_void_p, ct.c_void_p, ct.c_void_p]
    native.eu_capture_sweeps.restype = ct.c_int
    native.eu_capture_minmax.argtypes = [ct.c_double, ct.c_double, ct.c_void_p]
    native.eu_capture_minmax.restype = None
    return native, {"compiler_version": version, "command": recipe, "actions": actions,
                    "driver_sha256": records.digest(driver), "library_sha256": records.digest(image)}


def build_lean(folder, lean, leanc):
    c_source = folder / "EulerDeployment.c"
    replay = folder / "euler-deployment"
    generation = [lean, *compiler.LEAN_FLAGS, "-c", str(c_source), str(LEAN.relative_to(ROOT))]
    recipe = [leanc, *compiler.FP_FLAGS, str(c_source), "-o", str(replay)]
    version = compiler.version(leanc)
    records.require("clang version" in version.lower(), "Use the strict Clang Lean backend")
    protocol.checked_command(generation)
    actions = compiler.compiler_actions(recipe)
    protocol.checked_command(recipe)
    return replay, {"lean_version": compiler.version(lean), "c_compiler_version": version, "actions": actions,
                    "generation_command": generation, "command": recipe, "c_source_sha256": records.digest(c_source),
                    "binary_sha256": records.digest(replay), "toolchain": (ROOT / "lean-toolchain").read_text().strip()}


def float_words(values):
    return [records.bits(value) for value in values]


def compare(expected, observed):
    records.require(expected.shape == observed.shape, "Binary64 output shapes differ")
    a, b = expected.view(np.uint64), observed.view(np.uint64)
    different = a != b
    finite_expected, finite_observed = np.isfinite(expected), np.isfinite(observed)
    result = {"words": int(a.size), "mismatches": int(np.count_nonzero(different)),
              "finite_mismatches": int(np.count_nonzero(different & finite_expected & finite_observed)),
              "zero_sign_differences": int(np.count_nonzero(different & (expected == 0.0) & (observed == 0.0))),
              "nonfinite_words": int(np.count_nonzero(~finite_expected) + np.count_nonzero(~finite_observed)),
              "expected_sha256": protocol.field_digest(expected), "observed_sha256": protocol.field_digest(observed)}
    if result["mismatches"]:
        index = tuple(map(int, np.unravel_index(np.argmax(different), a.shape)))
        result["first_mismatch"] = {"index": index, "expected_bits": f"{a[index]:016x}",
                                    "observed_bits": f"{b[index]:016x}"}
    return result


def equal(metrics):
    return not metrics["mismatches"] and not metrics["nonfinite_words"]


def components(lib, axis, inputs):
    words = np.full((len(inputs), PACKET_WIDTH), np.nan)
    status = [lib.eu_capture_component(axis, q.ctypes.data, row.ctypes.data)
              for q, row in zip(inputs, words, strict=True)]
    return words, status


def sweep(lib, grid):
    ny, nx, _ = grid.shape
    fields = np.full((2, ny, nx, 4), np.nan)
    stats = np.full(12, np.nan)
    status = lib.eu_capture_sweeps(nx, ny, grid.ctypes.data, fields.ctypes.data, stats.ctypes.data)
    records.require(status == 0, f"Sweep capture failed with status {status}")
    return {"x": fields[0], "xy": fields[1], "stats": stats}


def execute_lean(binary, folder, name, flags, data, shape):
    initial = folder / f"{name}.in"
    output = folder / f"{name}.out"
    initial.write_bytes(records.field_bytes(data))
    protocol.checked_command([str(binary), *flags, str(initial), str(output)])
    records.require(output.stat().st_size == 8 * int(np.prod(shape)), f"Invalid Lean output length for {name}")
    return np.fromfile(output, dtype="<f8").reshape(shape)


def component_fixtures():
    base = {
        "signed_zero": [[1.0, 0.0, -0.0, 1.0], [1.0, -0.0, 0.0, 1.0], [1.0, -0.0, -0.0, 1.0]],
        "lo_invalid": [[1.75, -1.75, 0.25, 2.75], [0.25, -0.125, -1.0, 3.125], [1.75, 1.875, -0.375, 2.75]],
        "hi_invalid": [[0.75, 0.125, -0.375, 3.125], [0.625, 1.375, 0.5, 1.75], [1.875, 0.75, 0.0, 0.625]],
        "bounded_slopes": [[0.75, -0.625, 0.75, 2.625], [1.0, -0.375, 0.5, 2.0], [1.125, 0.125, 0.25, 1.875]],
    }
    rng = random.Random(381025)
    for i in range(96):
        base[f"dyadic_{i:02}"] = [(rng.randint(8, 32) / 16, rng.randint(-16, 16) / 16, rng.randint(-16, 16) / 16,
                                  rng.randint(32, 56) / 16) for _ in range(3)]
    return list(base), np.asarray(list(base.values()), dtype=np.float64)


def sweep_fixtures():
    original = runpy.run_path(str(ORIGINAL / "run.py"))
    conserved = original["conserved"]
    rho, u, v, p = np.random.default_rng(6734).random((4, 4, 3, 4))[-1]
    retry = conserved(np.exp(4 * rho - 3), 24 * u - 12, 24 * v - 12, np.exp(8 * p - 8))
    y, x = np.mgrid[:3, :6]
    signed = np.stack((1 + (x + y) / 16, (x - 2 * y - 2) / 16, (2 * x - y - 3) / 16, 2 + (y - x) / 16), axis=-1)
    signed[0, 1, 1] = -0.0
    signed[2, 3, 2] = -0.0
    return {"one_cell": signed[0:1, 1:2].copy(), "thin_x": signed[:1].copy(),
            "thin_y": signed[:, 1:2].copy(), "rectangular_dyadic": signed,
            "quadrant_8": original["quadrant"](8), "retry_and_flatten": retry}


def minmax_probe(libraries, binary, folder):
    pairs = [(0.0, -0.0), (-0.0, 0.0), (-0.0, -0.0), (0.0, 0.0),
             (-0.5, -0.25), (0.75, 0.5), (-0.75, 0.5), (0.5, -0.75)]
    expected = execute_lean(binary, folder, "minmax", ["minmax"], pairs, (len(pairs), 3))
    observed = {}
    for mode, lib in libraries.items():
        rows = np.empty_like(expected)
        for (left, right), row in zip(pairs, rows, strict=True):
            lib.eu_capture_minmax(left, right, row.ctypes.data)
        observed[mode] = rows
    convention = [[ZN, ZP, ZP], [ZN, ZP, ZP], [ZN, ZN, ZP], [ZP, ZP, ZP]]
    metrics = {mode: compare(expected, rows) for mode, rows in observed.items()}
    signed = {mode: list(map(float_words, rows[:4])) for mode, rows in {"lean": expected, **observed}.items()}
    return {"passed": all(equal(item) for item in metrics.values()) and all(row == convention for row in signed.values()),
            "input_bits": list(map(float_words, pairs)), "zero_output_bits": signed, "peers": metrics}


def component_report(labels, data, libraries, binary, folder):
    run = {}
    for axis in (0, 1):
        expected = execute_lean(binary, folder, f"components-{axis}", ["components", str(axis)], data,
                                (len(data), PACKET_WIDTH))
        peers = {}
        statuses = {}
        for name, lib in libraries.items():
            words, statuses[name] = components(lib, axis, data)
            peers[name] = compare(expected, words)
        masks = {labels[i]: [int(expected[i, k]) for k in (16, 17, 18)] for i in range(4)}
        both_equal_center = {labels[i]: all(np.array_equal(expected[i, start:start + 4].view(np.uint64),
                                                           data[i, 1].view(np.uint64)) for start in (19, 28))
                             for i in (1, 2)}
        passed = (all(equal(item) for item in peers.values()) and all(not any(codes) for codes in statuses.values())
                  and masks["lo_invalid"] == [0, 1, 1] and masks["hi_invalid"] == [1, 0, 1]
                  and masks["bounded_slopes"] == [1, 1, 0] and all(both_equal_center.values()))
        run[str(axis)] = {"passed": passed, "peers": peers, "statuses": statuses, "guard_witnesses": masks,
                          "guard_uses": int(np.count_nonzero(expected[:, 18])), "both_traces_equal_center": both_equal_center}
    return run


def sweep_report(name, grid, libraries, binary, folder):
    ny, nx, _ = grid.shape
    expected = execute_lean(binary, folder, name, ["sweeps", str(nx), str(ny)], grid, (2 * grid.size + 12,))
    split = {"x": expected[:grid.size].reshape(grid.shape),
             "xy": expected[grid.size:2 * grid.size].reshape(grid.shape), "stats": expected[-12:]}
    peers = {}
    for kind, lib in libraries.items():
        data = sweep(lib, grid)
        peers[kind] = {phase: compare(split[phase], field) for phase, field in data.items()}
    passed = all(equal(cmp) for phases in peers.values() for cmp in phases.values())
    if name == "retry_and_flatten":
        passed = passed and split["stats"][3] > 0
    return {"passed": bool(passed),
            "fixture": name, "nx": nx, "ny": ny, "initial_sha256": protocol.field_digest(grid), "peers": peers,
            "boundary_cell_count": nx * ny - max(nx - 2, 0) * max(ny - 2, 0), "stats_words": float_words(split["stats"]),
            "flattened_after_x": int(split["stats"][2]), "flattened_after_xy": int(split["stats"][3])}


def mutate_sweep(source, kind):
    changes = {"cut_y": (b"s->y_inc[x] = bottom.flux;", b"s->y_inc[x] = bottom.flux; s->y_inc[x].q[MY] = 0.0;"),
               "sign_y": (b"s->y_inc[x].q[m] - face.q[m]", b"face.q[m] - s->y_inc[x].q[m]"),
               "cut": (b"ck_euler_state inc = prev.flux;", b"ck_euler_state inc = prev.flux; inc.q[MX] = 0.0;"),
               "sweep_sign": (b"rate[x - 1].q[m] = (double)s->nx * (inc.q[m] - face.q[m]);",
                              b"rate[x - 1].q[m] = (double)s->nx * (face.q[m] - inc.q[m]);")}
    anchor, changed = changes[kind]
    records.require(source.count(anchor) == 1, f"{kind} has no unique sweep anchor")
    return source.replace(anchor, changed)


def mutation_report(folder, graph, source, pristine, expected_c, data, labels, grid, cc):
    from eu_emit_c import render, splice
    from eu_synthesis import mutate_graph

    rows = []
    for kind in MUTATIONS:
        row = {"kind": kind, "passed": False}
        try:
            scratch = folder / kind
            scratch.mkdir()
            use_sweep = kind in ("cut", "sweep_sign")
            changed = mutate_sweep(source, kind) if use_sweep else splice(pristine, render(mutate_graph(graph, kind)).encode())
            records.require(changed != source, f"No compiled source change for {kind}")
            lib, row["build"] = build_c(scratch, changed, cc)
            if use_sweep:
                before, after = sweep(expected_c, grid), sweep(lib, grid)
                row["comparisons"] = {phase: compare(field, after[phase]) for phase, field in before.items()}
                row["passed"] = all(row["comparisons"][phase]["finite_mismatches"] > 0 and
                                    not row["comparisons"][phase]["nonfinite_words"] for phase in ("x", "xy"))
                if kind == "cut":
                    changed_cells = before["x"].view(np.uint64) != after["x"].view(np.uint64)
                    first_column_x_momentum = np.zeros_like(changed_cells)
                    first_column_x_momentum[:, 0, 1] = True
                    row["only_first_column_x_momentum_changed"] = bool(np.array_equal(changed_cells, first_column_x_momentum))
                    row["passed"] = row["passed"] and row["only_first_column_x_momentum_changed"]
            else:
                axis_rows = []
                for axis in (0, 1):
                    before, _ = components(expected_c, axis, data)
                    after, codes = components(lib, axis, data)
                    info = compare(before, after)
                    witness = info.get("first_mismatch")
                    if witness is not None:
                        witness["fixture"] = labels[witness["index"][0]]
                    guard_changes = sum(before[i, 18] != after[i, 18] and codes[i] == 0 for i in (1, 2))
                    axis_rows.append({"axis": axis, "comparison": info, "rejected_inputs": int(sum(code != 0 for code in codes)),
                                      "guard_count_changes_on_witnesses": int(guard_changes)})
                row["by_axis"] = axis_rows
                if kind == "guard":
                    row["passed"] = all(item["guard_count_changes_on_witnesses"] == 2 and
                                        item["comparison"]["finite_mismatches"] > 0 for item in axis_rows)
                else:
                    row["passed"] = any(item["comparison"]["finite_mismatches"] > 0 for item in axis_rows)
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            row["error"] = str(error)
        rows.append(row)
    return rows


def run_suite(args, folder, report):
    from eu_emit_c import render, splice, splice_bounds
    from eu_synthesis import synthesize

    report["sources_sha256"] = source_hashes()
    graph = synthesize()
    report["graph_sha256"] = hashlib.sha256(graph.canonical_bytes()).hexdigest()
    components_bytes = render(graph).encode()
    records.require(components_bytes == GENERATED.read_bytes(), "Live C components differ from the graph emitter")
    pristine = DRIVER.read_bytes()
    generated = splice(pristine, components_bytes)
    start, stop = splice_bounds(pristine)
    prefix, suffix = pristine[:start], pristine[stop:]
    records.require(generated == prefix + components_bytes + suffix, "The temporary splice changed handwritten sweep bytes")
    report["splice"] = {"start": start, "stop": stop, "emitted_bytes": len(components_bytes),
                        "prefix_sha256": hashlib.sha256(prefix).hexdigest(),
                        "suffix_sha256": hashlib.sha256(suffix).hexdigest(), "outside_bytes_identical": True}
    libraries, builds = {}, {}
    for name, source in (("native", pristine), ("generated", generated)):
        scratch = folder / name
        scratch.mkdir()
        libraries[name], builds[name] = build_c(scratch, source, args.cc)
    binary, builds["lean"] = build_lean(folder, args.lean, args.leanc)
    report["build"] = builds
    labels, data = component_fixtures()
    report["component_input"] = {"labels": labels, "sha256": protocol.field_digest(data), "seed": 381025,
                                 "guard_fixture_input_bits": np.vectorize(records.bits)(data[1:3]).tolist()}
    report["minmax"] = minmax_probe(libraries, binary, folder)
    report["components"] = component_report(labels, data, libraries, binary, folder)
    grids = sweep_fixtures()
    report["sweeps"] = [sweep_report(name, grid, libraries, binary, folder) for name, grid in grids.items()]
    report["mutations"] = mutation_report(folder, graph, generated, pristine, libraries["generated"], data, labels,
                                          grids["rectangular_dyadic"], args.cc)
    records.require(report["sources_sha256"] == source_hashes(), "A bound source changed during execution")
    report["passed"] = (report["minmax"]["passed"] and all(case["passed"] for case in report["components"].values()) and
                        all(case["passed"] for key in ("sweeps", "mutations") for case in report[key]))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", default=os.environ.get("CC", "clang"))
    parser.add_argument("--lean", default="lean")
    parser.add_argument("--leanc", default="leanc")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args(argv)
    records.require(not args.output.exists(), f"Archive already exists: {args.output}")
    report = {"schema": 1, "passed": False, "host": {"platform": platform.platform(), "machine": platform.machine(),
                                                     "python": platform.python_version(), "numpy": np.__version__}}
    with TemporaryDirectory(prefix="ck-euler-generated-") as name:
        folder = Path(name).resolve()
        prefixes = [(str(folder), "$BUILD"), (str(ROOT), "$REPO"), (str(Path.home()), "$USER_HOME")]
        try:
            lean_prefix = protocol.checked_command([args.lean, "--print-prefix"]).strip()
            if lean_prefix:
                prefixes.insert(0, (lean_prefix, "$LEAN_PREFIX"))
            run_suite(args, folder, report)
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            report.update(passed=False, error=str(error))
        with args.output.open("x") as output:
            json.dump(compiler.sanitize(report, prefixes), output, indent=2, allow_nan=False)
            output.write("\n")
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
