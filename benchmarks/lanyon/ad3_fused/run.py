#!/usr/bin/env python3
"""Untimed original/fused AD3 parity on frozen and native fixtures."""
import argparse
import hashlib
from itertools import product
import json
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
V1 = ROOT / "benchmarks/lanyon/ad3/accuracy.json"
GENERATOR = ROOT / "tools/fuse_ad3.py"
ORIGINAL = "solver/ck_ad3.c"
PYTHON_VERSION = "3.12.12"
TRAIN = (1, 4, 16, 64)
HOLDOUT = (2, 8, 32)
PROVIDERS = ("direct", "fourier", "public_derived")
PIPELINE = (
    ORIGINAL, "solver/ck_ad3.h", "solver/ck_ad3_internal.h", "solver/ck_ad3_fourier.c",
    "benchmarks/lanyon/inventory.py", "benchmarks/lanyon/upstream.json",
    "benchmarks/lanyon/ad3/verify.py", "benchmarks/lanyon/ad3/fixture.py",
    "benchmarks/lanyon/ad3/public_adapter.c", "benchmarks/lanyon/ad3/public_adapter.h",
    "benchmarks/lanyon/ad3/test_memory.c",
)
NATIVE_COLUMNS = (
    "case", "provider", "layout", "input", "n", "steps", "mask", "dt_hex",
    "status", "reason", "executed", "executed_steps", "rhs_evaluations",
    "forward_ffts", "inverse_ffts", "powered_modes", "public_setup_impulses",
    "peak_heap_bytes", "allocation_attempts", "cells",
)
NATIVE_TEXT = {"case", "provider", "layout", "input", "dt_hex"}
# Retain memory evidence for each build separately. The shared allocator's
# work counts and the selected algorithm must still agree.
WORKSPACE = {"peak_heap_bytes", "live_heap_bytes_after"}
LINK_ORDERS = ("forward", "reverse")
BUILDS = ("original", "fused")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def sha(path):
    return digest(path.read_bytes())


def dump(path, content):
    path.write_text(json.dumps(content, indent=2, sort_keys=True, allow_nan=False) + "\n")


def check_version():
    current = platform.python_version()
    if current != PYTHON_VERSION:
        raise SystemExit(f"Use Python {PYTHON_VERSION} to reproduce the frozen fixtures (found {current}).")


def frozen_provider_paths(paths, case):
    if set(paths) != set(PROVIDERS):
        raise AssertionError(f"incomplete providers for {case}")
    for route, evidence in paths.items():
        steps = case[1]
        stats = (evidence["rhs_evaluations"], evidence["forward_ffts"], evidence["inverse_ffts"],
                 evidence["powered_modes"], evidence["public_setup_impulses"])
        required = (0, 1, 1, case[0] ** 3, 0) if route == "fourier" else (
            3 * steps, 0, 0, 0, 27 if route == "public_derived" else 0)
        if evidence["status"] != 0 or evidence["steps"] != steps or stats != required:
            raise AssertionError((case, route, evidence))


def expected_keys(steps):
    return set(product((32, 64), steps, ("iso", "full")))


def key(row):
    return row["config"]["n"], row["config"]["steps"], row["tensor"]


def index_rows(rows, wanted):
    result = {key(row): row for row in rows}
    if len(rows) != len(result) or set(result) != wanted:
        raise AssertionError("missing, duplicate or unexpected accuracy cases")
    return result


def stage(mirror, frozen, replacement):
    for name, value in frozen.items():
        path = mirror / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(replacement if name == ORIGINAL else value)


def make_compiler_shim(shim, cc, order, events):
    # The compiler argv is unchanged except that the reverse build reverses
    # the object-file order on the shared-library link of the frozen verifier.
    code = f"""#!{sys.executable}
import json, os, sys
from pathlib import Path
args = sys.argv[1:]
if '-dynamiclib' in args or '-shared' in args:
    slots = [i for i, arg in enumerate(args) if arg.endswith('.o')]
    order = [args[i] for i in slots]
    if {order == "reverse"!r}:
        order.reverse()
    for i, obj in zip(slots, order, strict=True):
        args[i] = obj
    Path({str(events)!r}).write_text(json.dumps([Path(obj).name for obj in order]))
os.execv({cc!r}, [{cc!r}, *args])
"""
    shim.write_text(code)
    shim.chmod(0o700)


def native_rows(executable, work, cc, flags, mirror, lib):
    command = (cc, *flags, "-Wall", "-Wextra", "-Werror", "-I", str(mirror / "solver"),
               "-I", str(mirror / "benchmarks/lanyon/ad3"), str(HERE / "native_parity.c"),
               str(lib), "-lm", "-Wl,-rpath," + str(lib.parent), "-o", str(executable))
    subprocess.run(command, check=True)
    path = work / "native_fields.bin"
    metadata = subprocess.check_output((str(executable), str(path)), text=True)
    rows = []
    offset = 0
    with path.open("rb") as raw:
        for line in metadata.splitlines():
            fields = dict(zip(NATIVE_COLUMNS, line.split("\t"), strict=True))
            row = {name: value if name in NATIVE_TEXT else int(value) for name, value in fields.items()}
            size = 8 * row["cells"]
            initial, actual = raw.read(size), raw.read(size)
            if len(initial) != size or len(actual) != size:
                raise ValueError("short native field capture")
            row |= {"initial_sha256": digest(initial), "output_sha256": digest(actual),
                    "field_offset": offset + size}
            rows.append(row)
            offset += 2 * size
        if raw.read(1):
            raise ValueError("unrecorded native field bytes")
    validate_native_coverage(rows)
    return rows


def native_key(row):
    return tuple(row[name] for name in ("case", "provider", "layout", "input", "n", "steps", "mask"))


def validate_native_coverage(rows):
    have = {native_key(row) for row in rows}
    if len(have) != len(rows):
        raise AssertionError("duplicate native control")
    wanted = {("cross_mask", route, "disjoint", initial, n, 3, mask)
              for route, initial, n, mask in product(("direct", "public_derived"),
                                                    ("seam_impulse", "random_signed"), (4, 5, 8, 9), range(8))}
    wanted |= {("output_alias", route, layout, "random_signed", 8, 5, 7)
               for route, layout in product(("direct", "public_derived", "auto", "fourier"), ("exact", "partial"))}
    wanted |= {("zero_and_subnormal", route, "disjoint", initial, 5, 2, 7)
               for route, initial in product(("direct", "public_derived"), ("signed_zero", "subnormal"))}
    wanted |= {(label, route, "disjoint", "random_signed", n, k, 7) for label, route, n, k in (
        ("non_power_two_auto", "auto", 9, 48), ("non_power_two_forced", "fourier", 9, 48),
        ("auto_threshold", "auto", 8, 36), ("auto_threshold", "auto", 8, 37),
        ("fft_allocation_fallback", "auto", 8, 48), ("fft_allocation_forced", "fourier", 8, 48),
    )}
    wanted |= {(label, route, "disjoint", "random_signed", 5, k, 7)
               for route, (label, k) in product(("direct", "public_derived"), (
                   ("reject_nonfinite", 1), ("reject_magnitude", 1), ("reject_tensor", 1),
                   ("reject_steps", (1 << 24) + 1)))}
    if have != wanted:
        raise AssertionError(("native coverage mismatch", sorted(wanted - have), sorted(have - wanted)))


def worker(mirror, cache, cc, order, work):
    sys.path.insert(0, str(mirror / "benchmarks/lanyon/ad3"))
    import verify
    if verify.ROOT != mirror:
        raise AssertionError("frozen verifier did not resolve to its build mirror")
    build = work / "build"
    build.mkdir()
    events = work / "link_order.json"
    shim = work / "cc"
    make_compiler_shim(shim, cc, order, events)
    native = verify.Native(str(shim), cache, build)
    cases = []
    for n, k, kind in product((32, 64), (*TRAIN, *HOLDOUT), ("iso", "full")):
        cfg, initial, expected = verify.timing_fixture(n, k, kind)
        cases.append(verify.solve_series(native, "frozen_timing_fixture", cfg, initial, expected, kind, PROVIDERS))
    left = native_rows(work / "native_cases", work, cc, native.flags, mirror, build / "ad3.so")
    result = {"cases": cases, "native_cases": left, "link_order": json.loads(events.read_text()),
              "manifest_sha256": native.manifest_digest, "compile_flags": native.flags,
              "compiler_version": native.cc_version, "effective_solver_sha256": sha(mirror / ORIGINAL)}
    dump(work / "worker.json", result)


def portable_metadata(meta):
    return {k: v for k, v in meta.items() if k not in WORKSPACE}


def compare_case(candidate, original, name):
    for axis in ("config", "tensor", "initial_sha256", "reference_sha256"):
        if candidate[axis] != original[axis]:
            raise AssertionError(("fixture mismatch", name, key(candidate), axis))
    k = key(candidate)
    frozen_provider_paths(candidate["paths"], k)
    frozen_provider_paths(original["paths"], k)
    for provider in PROVIDERS:
        actual = portable_metadata(candidate["paths"][provider])
        reference = portable_metadata(original["paths"][provider])
        if actual != reference:
            changed = {field: (reference.get(field), actual.get(field))
                       for field in sorted(set(reference) | set(actual)) if actual.get(field) != reference.get(field)}
            raise AssertionError(("cross-build difference", name, k, provider, changed))


def first_difference(rows, row, work):
    source = rows[("original", "forward")]
    original_dir = work / "original_forward"
    which = native_key(row)
    old = next(x for x in source["native_cases"] if native_key(x) == which)
    result = {}
    field_bytes = {}
    for tag, r, directory in (("original", old, original_dir), ("candidate", row, work / row["_work"])):
        with (directory / "native_fields.bin").open("rb") as f:
            f.seek(r["field_offset"])
            field_bytes[tag] = f.read(8 * r["cells"])
    for pos in range(row["cells"]):
        low, high = 8 * pos, 8 * (pos + 1)
        if field_bytes["original"][low:high] != field_bytes["candidate"][low:high]:
            result = {"cell_ordinal": pos, "original_memory_hex": field_bytes["original"][low:high].hex(),
                      "candidate_memory_hex": field_bytes["candidate"][low:high].hex()}
            break
    return result


def compare_native(all_rows, work):
    def by_case(result):
        return {native_key(row): row for row in result["native_cases"]}

    def metadata(row):
        return {k: v for k, v in portable_metadata(row).items() if k != "field_offset"}

    origin = by_case(all_rows[("original", "forward")])
    for (build, order), result in all_rows.items():
        candidates = by_case(result)
        if set(candidates) != set(origin):
            raise AssertionError(("native coverage", build, order))
        for case, row in candidates.items():
            if metadata(row) == metadata(origin[case]):
                continue
            difference = {f: (metadata(origin[case]).get(f), value) for f, value in metadata(row).items()
                          if metadata(origin[case]).get(f) != value}
            raise AssertionError(("native parity mismatch", build, order, case, difference,
                                  first_difference(all_rows, row | {"_work": build + "_" + order}, work)))

    def evidence(row):
        return {k: v for k, v in row.items() if k != "field_offset"}

    by_build = {variant: by_case(data) for variant, data in all_rows.items()}
    return [evidence(by_build[("fused", "forward")][k]) | {
        "original_work": evidence(row),
        "reverse_work": {build: evidence(by_build[(build, "reverse")][k]) for build in BUILDS},
    } for k, row in origin.items()]


def audit(cc, cache, result_path, expected_generated=None):
    baseline = json.loads(V1.read_text())
    if baseline["python_version"] != PYTHON_VERSION:
        raise ValueError("unexpected Python version in the frozen accuracy archive")
    frozen = {name: (ROOT / name).read_bytes() for name in PIPELINE}
    for name, checked in baseline["source_sha256"].items():
        if name not in frozen or digest(frozen[name]) != checked:
            raise ValueError(f"frozen accuracy input changed: {name}")
    if digest(frozen["benchmarks/lanyon/upstream.json"]) != baseline["manifest_sha256"]:
        raise ValueError("public pin manifest differs from the prior accuracy archive")
    pinned_accuracy_sha = sha(V1)
    generator_sha = sha(GENERATOR)
    wanted = expected_keys((*TRAIN, *HOLDOUT))
    original_training = index_rows(baseline["timing_input_checks"], expected_keys(TRAIN))
    with TemporaryDirectory(prefix="ck-ad3-fused-parity-") as temp:
        work = Path(temp).resolve()
        generated_file = work / "ck_ad3_fused.c"
        subprocess.run((sys.executable, "-B", str(GENERATOR), "--output", str(generated_file)), check=True)
        subprocess.run((sys.executable, "-B", str(GENERATOR), "--check", str(generated_file)), check=True)
        generated = generated_file.read_bytes()
        generated_sha = digest(generated)
        if generated == frozen[ORIGINAL] or (expected_generated and generated_sha != expected_generated):
            raise ValueError("emitted fused source did not match the requested build")
        all_rows = {}
        for build, order in product(BUILDS, LINK_ORDERS):
            case_dir = work / (build + "_" + order)
            mirror = case_dir / "repository"
            replacement = frozen[ORIGINAL] if build == "original" else generated
            stage(mirror, frozen, replacement)
            subprocess.run((sys.executable, "-B", str(Path(__file__).resolve()), "--worker", str(mirror),
                            "--cache", str(cache), "--cc", cc, "--order", order,
                            "--worker-dir", str(case_dir)), check=True)
            result = json.loads((case_dir / "worker.json").read_text())
            if result["effective_solver_sha256"] != digest(replacement):
                raise AssertionError("effective compiler input differs from the staged source")
            if result["manifest_sha256"] != baseline["manifest_sha256"]:
                raise AssertionError("pin manifest changed in a build")
            if result["compile_flags"] != list(baseline["compile_flags"]):
                raise AssertionError("untimed compiler flags differ from the frozen v1 flags")
            all_rows[(build, order)] = result
            print(f"Verified {build} {order} worker", flush=True)
        for build in BUILDS:
            reverse = all_rows[(build, "reverse")]["link_order"]
            forward = all_rows[(build, "forward")]["link_order"]
            if len(forward) < 2 or reverse != forward[::-1]:
                raise AssertionError(("objects were not reversed", build, forward, reverse))
        native_cases = compare_native(all_rows, work)
        replay = {pair: index_rows(result["cases"], wanted) for pair, result in all_rows.items()}
        training, holdout = [], []
        for k in sorted(wanted):
            original = replay[("original", "forward")][k]
            for pair, cases in replay.items():
                compare_case(cases[k], original, pair)
            if k in original_training:
                compare_case(original, original_training[k], "frozen_v1_accuracy")
            fused = replay[("fused", "forward")][k]
            row = fused | {"original_paths": original["paths"],
                           "reverse_paths": {build: replay[(build, "reverse")][k]["paths"] for build in BUILDS}}
            (training if k[1] in TRAIN else holdout).append(row)

    source_hashes = {name: digest(data) for name, data in frozen.items()}
    source_hashes |= {str(GENERATOR.relative_to(ROOT)): generator_sha,
                      str(Path(__file__).resolve().relative_to(ROOT)): sha(Path(__file__)),
                      "benchmarks/lanyon/ad3_fused/native_parity.c": sha(HERE / "native_parity.c")}
    if any(sha(ROOT / name) != checked for name, checked in source_hashes.items()) or sha(V1) != pinned_accuracy_sha:
        raise ValueError("a source changed during parity verification")
    report = {"format": 1, "status": "pass", "python_version": platform.python_version(),
              "original_accuracy_sha256": pinned_accuracy_sha, "source_sha256": source_hashes,
              "generated_sha256": generated_sha, "manifest_sha256": baseline["manifest_sha256"],
              "training": training, "holdout": holdout, "native_cases": native_cases,
              "native_coverage": {"cases_per_build_and_order": len(native_cases), "mixed_masks": list(range(8)),
                                  "mask_grids": [4, 5, 8, 9], "layouts": ["disjoint", "exact", "partial"]},
              "builds": {build: {order: {key: value for key, value in all_rows[(build, order)].items()
                                        if key not in ("cases", "native_cases")} for order in LINK_ORDERS}
                         for build in BUILDS}}
    target = result_path.with_suffix(".json.tmp")
    dump(target, report)
    target.replace(result_path)
    print(f"Wrote {len(training)} training, {len(holdout)} holdout, and {len(native_cases)} native cases to {result_path}")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", type=Path, default=ROOT.parents[1] / "work/public-pde")
    cli.add_argument("--cc", default="clang")
    cli.add_argument("--results", type=Path, default=HERE / "accuracy.json")
    cli.add_argument("--expected-generated-sha256")
    cli.add_argument("--worker", type=Path, help=argparse.SUPPRESS)
    cli.add_argument("--worker-dir", type=Path, help=argparse.SUPPRESS)
    cli.add_argument("--order", choices=LINK_ORDERS, help=argparse.SUPPRESS)
    args = cli.parse_args()
    check_version()
    executable = shutil.which(args.cc)
    if not executable:
        cli.error(f"compiler not found: {args.cc}")
    cc = str(Path(executable).absolute())
    if args.worker:
        worker(args.worker.resolve(), args.cache.resolve(), cc, args.order, args.worker_dir.resolve())
    else:
        audit(cc, args.cache.resolve(), args.results.resolve(), args.expected_generated_sha256)


if __name__ == "__main__":
    main()
