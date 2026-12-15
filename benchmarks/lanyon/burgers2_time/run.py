#!/usr/bin/env python3
"""Pair complete 2D Burgers DG solves on Apple M4 Max."""

import argparse
import ctypes as ct
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import runpy
import subprocess
import tempfile
import urllib.request

import numpy as np

from protocol import BLOCKS, SEEDS, balanced_orders, calibrate, configure_timer, require


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PROBE = HERE.parent / "burgers2_probe"
NUMERICS = HERE.parent / "burgers2"
FREEZE = HERE / "frozen-manifest.json"
FLAGS = ("-std=c11", "-O3", "-mcpu=apple-m4", "-fno-lto", "-ffp-contract=off", "-fno-fast-math", "-fPIC")
STRICT = ("-Wall", "-Wextra", "-Wpedantic", "-Werror")
PUBLIC_DIAGNOSTICS = ("-Wno-gnu-empty-struct", "-Wno-strict-prototypes", "-Wno-unused-parameter", "-Wno-unused-variable")
PROVIDERS = {"generated": 0, "gauss": 1, "public_faces": 2}
PROBLEMS = tuple((degree, name) for degree in (1, 2)
                 for name in ("single_mode", "signed_mixed", "stationary_transverse"))
GRID = 48
FINAL_TIME = 0.1
CFL = 0.08
FIELD_TOL = 1e-9
MASS_TOL = 1e-11
PAIR_LABELS = {"generated_vs_gauss": ("gauss", "generated"),
               "public_faces_vs_ck_faces": ("generated", "public_faces")}
BASE_LINK_ORDER = ["solver.o", "volume.o", "dispatch.o", "clock.o", "public_p1.o", "public_p2.o"]


class Config(ct.Structure):
    _fields_ = [("nx", ct.c_size_t), ("ny", ct.c_size_t), ("degree", ct.c_int),
                ("final_time", ct.c_double)]


class Stats(ct.Structure):
    _fields_ = [(name, ct.c_size_t) for name in ("steps", "rhs_evaluations", "x_face_nodes", "y_face_nodes")] + [
        (name, ct.c_double) for name in ("time", "dt", "max_stage_bound", "max_mass_drift")]


class Counts(ct.Structure):
    _fields_ = [(name, ct.c_size_t) for name in
                ("volume_calls", "x_trace_calls", "y_trace_calls", "x_flux_calls", "y_flux_calls")]


def utc():
    return datetime.now(timezone.utc).isoformat()


def sha(data):
    return hashlib.sha256(data).hexdigest()


def field_digest(array):
    return sha(memoryview(array))


def frozen_manifest():
    data = FREEZE.read_bytes()
    manifest = json.loads(data)
    require(manifest["format"] == "ck-burgers2-timing-freeze-v2" and manifest["flags"] == list(FLAGS + STRICT)
            and manifest["public_diagnostic_flags"] == list(PUBLIC_DIAGNOSTICS),
            "Frozen format or compiler flags differ from the runner")
    for name, expected in manifest["files"].items():
        require(sha((ROOT / name).read_bytes()) == expected, f"Frozen timing source changed: {name}")
    return manifest, sha(data)


def frozen_artifact(path, manifest, role):
    data = path.read_bytes()
    require(sha(data) == manifest["files"][manifest[role]], f"The {role} artifact does not match the frozen digest")
    return data


def evidence_digests(manifest, manifest_sha):
    return {"manifest_sha256": manifest_sha, **{key + "_sha256": manifest["files"][manifest[key]]
                                              for key in ("probe", "accuracy", "protocol")}}


def build_sources():
    paths = [HERE / "driver.c", HERE / "timer.c", HERE / "counter.c", HERE / "run.py", HERE / "protocol.py",
             NUMERICS / "reference.py", PROBE / "public_adapter.c", PROBE / "public_adapter.h"]
    paths.extend(sorted(path for path in (ROOT / "solver").glob("burgers2*") if path.is_file()))
    return {str(path.relative_to(ROOT)): sha(path.read_bytes()) for path in paths}


def work(stats):
    return {name: getattr(stats, name) for name, _ in Stats._fields_}


def matched_work(a, b):
    keys = ("steps", "rhs_evaluations", "x_face_nodes", "y_face_nodes", "time", "dt")
    return a is not None and b is not None and all(a[key] == b[key] for key in keys)


def public_pins(tmp, local, report):
    repository = "BurgersEquation"
    inventory = (HERE.parent / "upstream.json").read_bytes()
    require(report["manifest_sha256"] == sha(inventory), "Public probe manifest digest changed")
    require(report["adapter_sha256"] == sha((PROBE / "public_adapter.c").read_bytes()),
            "Public face adapter differs from the probed source")
    manifest = json.loads(inventory)[repository]
    revision = manifest["revision"]
    records = {item["degree"]: item for item in report["pins"]}
    require(set(records) == {1, 2}, "Public probe archive must record both degrees")
    pins = {}
    for degree in (1, 2):
        name = f"inviscid_burgers_2d_dg_p{degree}"
        filename = name + ".c"
        expected = manifest["variants"][name]["C"]
        url = f"https://raw.githubusercontent.com/lanyonai/{repository}/{revision}/implementations/{filename}"
        evidence = records[degree]
        require(evidence["revision"] == revision and evidence["variant"] == name and
                evidence["git_blob_sha1"] == evidence["observed_git_blob_sha1"] == expected,
                f"Public p{degree} probe does not match the frozen source identity")
        if local:
            data = (local / filename).read_bytes()
        else:
            with urllib.request.urlopen(url, timeout=30) as response:
                data = response.read()
        actual = hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
        require(actual == expected, f"Public p{degree} source Git blob mismatch")
        (tmp / filename).write_bytes(data)
        pins[degree] = {"path": filename, "url": url, "revision": revision, "git_blob_sha1": actual,
                        "sha256": sha(data), "adapted_faces_eligible": evidence["face_adapter_compatible"] is True,
                        "public_volume_compatible": evidence["volume_compatible"] is True}
        require(not pins[degree]["public_volume_compatible"], "A matching public volume requires its own provider")
    return pins


def build(tmp, args, probe, manifest):
    compiler = os.environ.get("CC", "clang")
    release = subprocess.check_output([compiler, "--version"], text=True).splitlines()[0]
    require("clang version" in release.lower() and release == manifest["compiler"],
            "The compiler must match the frozen Clang release")
    pins = public_pins(tmp, args.source_dir, probe)
    require({str(degree): pin for degree, pin in pins.items()} == manifest["pins"], "Pinned build inputs changed")
    commands = []
    source_record = build_sources()
    require(all(manifest["files"].get(name) == digest for name, digest in source_record.items()),
            "Build sources do not match the frozen manifest")

    def run(*parts):
        command = [compiler, *map(str, parts)]
        subprocess.run(command, cwd=ROOT, check=True)
        commands.append([item.replace(str(tmp), "$BUILD").replace(str(ROOT) + "/", "") for item in command])

    def obj(name, source, *options):
        target = tmp / f"{name}.o"
        run(*FLAGS, *STRICT, "-I", ROOT / "solver", "-I", PROBE,
            *options, "-c", source, "-o", target)
        return target

    objects = [obj("solver", ROOT / "solver/burgers2.c"), obj("volume", ROOT / "solver/burgers2_volume.c"),
               obj("dispatch", HERE / "driver.c"), obj("clock", HERE / "timer.c")]
    for degree, pin in pins.items():
        objects.append(obj(f"public_p{degree}", PROBE / "public_adapter.c", *PUBLIC_DIAGNOSTICS,
                           f"-DCK_BURGERS2_PUBLIC_ORDER={degree}",
                           f'-DCK_BURGERS2_PIN="{tmp / pin["path"]}"'))
    reverse = args.seed == SEEDS[1]
    if reverse:
        objects.reverse()
    library = tmp / "burgers2_timing.dylib"
    run("-dynamiclib", "-fno-lto", *objects, "-lm", "-o", library)
    counter_object = obj("counter", HERE / "counter.c")
    counted_library = tmp / "burgers2_counted.dylib"
    counter_objects = [item for item in objects if item.name != "clock.o"] + [counter_object]
    run("-dynamiclib", "-fno-lto", *counter_objects, "-lm", "-o", counted_library)
    require(build_sources() == source_record, "Timing input source changed during the build")
    lib = ct.CDLL(str(library))
    diagnostic = ct.CDLL(str(counted_library))
    configure_timer(lib)
    ptr = ct.c_void_p
    for image in (lib, diagnostic):
        image.ck_burgers2_time_prepare.argtypes = []
        image.ck_burgers2_time_prepare.restype = ct.c_int
        require(image.ck_burgers2_time_prepare() == 0, "Provider face or volume pointers differ outside the planned substitution")
    lib.ck_burgers2_time_dispatch.argtypes = [ct.c_int, ptr, ptr, ptr, ptr]
    lib.ck_burgers2_time_dispatch.restype = ct.c_int
    diagnostic.ck_burgers2_count_dispatch.argtypes = lib.ck_burgers2_time_dispatch.argtypes + [ct.POINTER(Counts)]
    diagnostic.ck_burgers2_count_dispatch.restype = ct.c_int
    record = {"pins": pins, "compiler": release, "flags": list(FLAGS + STRICT),
              "public_diagnostic_flags": list(PUBLIC_DIAGNOSTICS), "commands": commands,
              "sources": source_record,
              "link_order": [path.name for path in objects], "reverse_link_order": reverse,
              "validation_only_link_order": [path.name for path in counter_objects], "common_callback_pointer_gate": True}
    return lib, diagnostic, record


def complete(config, status, out, stats):
    return complete_work(config, status, stats) and bool(np.all(np.isfinite(out)))


def complete_work(config, status, stats):
    count = math.ceil((config.final_time / CFL) * (config.nx + config.ny))
    expected_face_work = 4 * config.nx * config.ny * 3 * count
    return (status == 0 and stats["time"] == config.final_time and stats["steps"] == count
            and stats["rhs_evaluations"] == 3 * count and stats["x_face_nodes"] == expected_face_work
            and stats["y_face_nodes"] == expected_face_work and stats["dt"] == config.final_time / count
            and 0 <= stats["max_stage_bound"] <= 1 and 0 <= stats["max_mass_drift"] <= MASS_TOL)


def call(lib, label, cfg, sample, out):
    stats = Stats()
    out.fill(np.nan)
    code = lib.ck_burgers2_time_dispatch(PROVIDERS[label], ct.byref(cfg), sample.ctypes.data,
                                        out.ctypes.data, ct.byref(stats))
    data = work(stats)
    return {"status": code, **data, "complete": complete(cfg, code, out, data), "sha256": field_digest(out)}


def expected_counts(cfg, stats):
    return {"volume_calls": cfg.nx * cfg.ny * stats["rhs_evaluations"],
            "x_trace_calls": 2 * stats["x_face_nodes"], "y_trace_calls": 2 * stats["y_face_nodes"],
            "x_flux_calls": stats["x_face_nodes"], "y_flux_calls": stats["y_face_nodes"]}


def counted_call(lib, label, cfg, sample, out, expected):
    stats, counts = Stats(), Counts()
    out.fill(np.nan)
    status = lib.ck_burgers2_count_dispatch(PROVIDERS[label], ct.byref(cfg), sample.ctypes.data,
                                           out.ctypes.data, ct.byref(stats), ct.byref(counts))
    values = work(stats)
    observed = {"status": status, **values, "complete": complete(cfg, status, out, values), "sha256": field_digest(out)}
    counters = {name: getattr(counts, name) for name, _ in Counts._fields_}
    return {"work": observed, "counts": counters,
            "pass": observed == expected and observed["complete"] and counters == expected_counts(cfg, expected)}


def gate_pair(cfg, a, b, trials, counted, gap, accuracy_pass, input_unchanged):
    complete_pair = all(complete_work(cfg, trials[label]["status"], trials[label]) and trials[label]["complete"] is True
                        for label in (a, b))
    gates = {"accuracy_pass": accuracy_pass, "complete_solves": complete_pair,
             "matching_stage_and_face_work": matched_work(trials[a], trials[b]),
             "output_agreement": gap is not None and 0 <= gap <= FIELD_TOL, "input_unchanged": input_unchanged,
             "counted_callbacks": all(counted[label]["pass"] is True for label in (a, b))}
    return {"control": a, "contender": b, "max_abs_field_gap": gap, "gates": gates,
            "eligible": all(gates.values())}


def validate_case(lib, diagnostic, cfg, initial, providers, accuracy_check):
    output = np.empty_like(initial)
    before = field_digest(initial)
    fields, trials = {}, {}
    for label in providers:
        trials[label] = call(lib, label, cfg, initial, output)
        fields[label] = output.copy()
    counted = {label: counted_call(diagnostic, label, cfg, initial, output, trials[label]) for label in providers}
    after = field_digest(initial)
    input_unchanged = after == before

    def gap(a, b):
        return float(np.max(np.abs(fields[a] - fields[b]))) if trials[a]["complete"] and trials[b]["complete"] else None

    accuracy = accuracy_check(before, trials, gap("gauss", "generated"))
    comparisons = {}
    for pair, (a, b) in PAIR_LABELS.items():
        if b in trials:
            comparisons[pair] = gate_pair(cfg, a, b, trials, counted, gap(a, b), accuracy["pass"], input_unchanged)
        else:
            comparisons[pair] = {"eligible": False, "available": False, "reason": "adapted public face component gate failed"}
    available_pairs_pass = all(pair["eligible"] for pair in comparisons.values() if pair.get("available", True))
    return {"initial_sha256": before, "input_after_validation_sha256": after, "validation": trials,
            "counted_validation": counted, "accuracy": accuracy, "pairs": comparisons,
            "input_unchanged": input_unchanged, "available_comparisons_pass": available_pairs_pass, "blocks": []}


def warmup_case(lib, cfg, initial, providers, record):
    output = np.empty_like(initial)
    warm = np.ascontiguousarray(0.75 * initial)
    warm_before = field_digest(warm)
    require(warm_before != record["initial_sha256"], "Warm-up input must differ from measured input")
    warmed = {name: call(lib, name, cfg, warm, output) for name in providers}
    warm_after = field_digest(warm)
    record["warmup"] = {"sha256": warm_before, "input_after_sha256": warm_after, "input_unchanged": warm_before == warm_after,
                        "providers": warmed}
    return warm_before == warm_after and all(trial["complete"] for trial in warmed.values())


def time_case(lib, cfg, initial, providers, rng, clock, record):
    output = np.empty_like(initial)
    before = record["initial_sha256"]
    solve = ct.cast(lib.ck_burgers2_time_dispatch, ct.c_void_p)
    orders = balanced_orders(providers, rng)
    for number, order in enumerate(orders, 1):
        calls = {}
        for label in order:
            stats, status = Stats(), ct.c_int()
            output.fill(np.nan)
            lib.ck_burgers2_touch(initial.ctypes.data, output.ctypes.data, initial.nbytes)
            ticks = lib.ck_burgers2_solve_ticks(solve, PROVIDERS[label], ct.byref(cfg), initial.ctypes.data,
                                                output.ctypes.data, ct.byref(stats), ct.byref(status))
            values = work(stats)
            actual_hash = field_digest(output)
            expected = record["validation"][label]
            after = field_digest(initial)
            valid = (ticks > 0 and status.value == expected["status"] and actual_hash == expected["sha256"]
                     and all(value == expected[key] for key, value in values.items())
                     and after == before)
            calls[label] = {"ticks": ticks, "elapsed_ns": ticks * clock["ns_per_tick"], "status": status.value,
                            "sha256": actual_hash, "input_after_sha256": after, "valid": valid, **values}
        record["blocks"].append({"number": number, "order": order, "calls": calls})


def archive_check(document, degree, name):
    cases = [case for case in document["cases"] if case["degree"] == degree and case["name"] == name
             and case["n"] == GRID]
    require(len(cases) == 1, "Expected a unique frozen accuracy case for each timing problem")
    case = cases[0]
    cfg = Config(GRID, GRID, degree, FINAL_TIME)
    require(case["time"] == FINAL_TIME and case["time_steps_expected"] == 120, "Accuracy archive uses different work")

    def check(projection, trials, volume_gap):
        matching_providers, provider_gates = {}, {}
        for label in ("generated", "gauss"):
            expected = case["providers"][label]
            matching_providers[label] = expected["field_sha256"] == trials[label]["sha256"] and all(
                value == trials[label][key] for key, value in expected["stats"].items())
            provider_gates[label] = (expected["passes"] is True and expected["complete"] is True
                                     and expected["expected_work"] is True
                                     and complete_work(cfg, expected["status"], expected["stats"])
                                     and 0 <= expected["reference_l2_gap"] <= 0.01 * expected["field_l2"])
        record = {"study_pass": document["passes"] is True, "case_pass": case["passes"] is True and
                  case["unchanged_input"] is True and 0 <= case["max_field_difference"] <= FIELD_TOL,
                  "projection_match": case["projection_sha256"] == projection,
                  "volume_pair_gap_match": case["max_field_difference"] == volume_gap,
                  "expected_fields_match": matching_providers, "provider_accuracy_gates": provider_gates}
        record["pass"] = (record["study_pass"] and record["case_pass"] and record["projection_match"] and record["volume_pair_gap_match"]
                          and all(matching_providers.values()) and all(provider_gates.values()))
        return record

    return check


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, help="use local copies of the two pinned C files")
    parser.add_argument("--probe", type=Path, default=PROBE / "results.json")
    parser.add_argument("--accuracy", type=Path, default=NUMERICS / "results-m4-max.json")
    parser.add_argument("--seed", type=int, choices=SEEDS, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--check-only", action="store_true", help="validate complete fields without measuring times")
    args = parser.parse_args()
    require(not args.output.exists(), f"Archive already exists: {args.output}")
    start = utc()
    machine = subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
    require(machine == "Apple M4 Max" and platform.machine() == "arm64", "Timing protocol requires Apple M4 Max arm64")
    manifest, manifest_sha = frozen_manifest()
    probe_data = frozen_artifact(args.probe, manifest, "probe")
    accuracy_data = frozen_artifact(args.accuracy, manifest, "accuracy")
    probe, accuracy = json.loads(probe_data), json.loads(accuracy_data)
    require(all(manifest["files"].get(name) == digest for name, digest in accuracy["source_sha256"].items()),
            "Accuracy study did not use the frozen sources")
    project = runpy.run_path(str(NUMERICS / "reference.py"))["modal_projection"]
    rng = np.random.default_rng(args.seed)
    with tempfile.TemporaryDirectory(prefix="ck-burgers2-time-") as tmp:
        lib, diagnostic, build_record = build(Path(tmp).resolve(), args, probe, manifest)
        clock = calibrate(lib)
        order = PROBLEMS[::-1] if args.seed == SEEDS[1] else PROBLEMS
        rows, jobs = [], []
        for degree, name in order:
            cfg = Config(GRID, GRID, degree, FINAL_TIME)
            initial = np.ascontiguousarray(project(name, GRID, GRID, degree, order=8), dtype=np.float64)
            require(initial.size == GRID * GRID * (degree + 1)**2, "Incorrect modal field size")
            providers = tuple(PROVIDERS) if build_record["pins"][degree]["adapted_faces_eligible"] else ("generated", "gauss")
            check = archive_check(accuracy, degree, name)
            case = {"degree": degree, "name": name, "nx": GRID, "ny": GRID, "time": FINAL_TIME, "providers": providers,
                    **validate_case(lib, diagnostic, cfg, initial, providers, check)}
            rows.append(case)
            jobs.append((cfg, initial, providers, case))
        preflight_pass = all(case["accuracy"]["pass"] and case["input_unchanged"] and case["available_comparisons_pass"]
                             and all(check["pass"] for check in case["counted_validation"].values()) for case in rows)
        # Run all warm-ups even if one fails. Keep the measured path entirely uninstrumented.
        warmup_pass = all([warmup_case(lib, *job) for job in jobs])
        preflight_pass = preflight_pass and warmup_pass and clock["pass"]
        if preflight_pass:
            if args.check_only:
                print(f"Verified {len(rows)} preflight cases", flush=True)
            else:
                for cfg, initial, providers, case in jobs:
                    time_case(lib, cfg, initial, providers, rng, clock, case)
                    print(f"p{case['degree']} {case['name']} completed {len(case['blocks'])} blocks", flush=True)
        else:
            print("Preflight failed", flush=True)
    report = {"seed": args.seed, "started_utc": start, "finished_utc": utc(), "process_id": os.getpid(),
              "mode": "validation" if args.check_only else ("timing" if any(case["blocks"] for case in rows)
                                                             else "timing-preflight-failed"),
              "clock": clock, "build": build_record,
              "host": {"chip": machine, "machine": platform.machine(), "platform": platform.platform(), "calling_threads": 1},
              "evidence": evidence_digests(manifest, manifest_sha),
              "cases": rows}
    require(frozen_manifest()[1] == manifest_sha, "Timing freeze changed during run")
    with args.output.open("x") as output:
        output.write(json.dumps(report, indent=2, allow_nan=False) + "\n")
    passed = preflight_pass
    if not args.check_only:
        passed = passed and clock["pass"] and all(len(case["blocks"]) == BLOCKS and
                    all(call["valid"] for block in case["blocks"] for call in block["calls"].values()) for case in rows)
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
