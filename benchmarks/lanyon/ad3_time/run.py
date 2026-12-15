#!/usr/bin/env python3
"""Run the frozen AD3 paired complete-solve benchmark."""

import argparse
import ctypes as ct
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import tempfile
import urllib.request

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
ANALYSIS = HERE.parent / "ad3"
B2 = HERE.parent / "burgers2_time"
FREEZE = HERE / "frozen-manifest.json"
SEEDS = (31159, 74177)
CASES = tuple((n, tensor, k) for n in (32, 64) for tensor in ("iso", "full") for k in (1, 4, 16, 64))
PROVIDERS = {"direct": 0, "fft": 1, "public_derived": 2}
TENSORS = {"iso": 0, "full": 1}
PAIRS = {"fft_vs_direct": ("direct", "fft"), "direct_vs_public_derived": ("public_derived", "direct"),
         "fft_vs_public_derived": ("public_derived", "fft")}
MASS_TOL = 1e-11
ERROR_TOL = 1e-9
IMPULSES = 27
FLAGS = ("-std=c11", "-O3", "-mcpu=apple-m4", "-fno-fast-math", "-ffp-contract=off", "-fno-lto", "-fPIC",
         "-Wall", "-Wextra", "-Wpedantic", "-Werror")
PUBLIC_DIAGNOSTICS = ("-Wno-gnu-empty-struct", "-Wno-strict-prototypes", "-Wno-unused-parameter", "-Wno-unused-variable")
AD3_SOLVER = "solver/ck_ad3.c"
AD3_FFT = "solver/ck_ad3_fourier.c"
TIMING_DIR = str(HERE.relative_to(ROOT))
ANALYSIS_DIR = str(ANALYSIS.relative_to(ROOT))
B2_DIR = str(B2.relative_to(ROOT))
ACCURACY_PATH = ANALYSIS_DIR + "/accuracy.json"
FREEZE_PATHS = frozenset((AD3_SOLVER, AD3_FFT, "solver/ck_ad3.h", "solver/ck_ad3_internal.h",
                          "benchmarks/lanyon/upstream.json", "docs/AD3-PRD.md", ACCURACY_PATH)) | {
    f"{directory}/{name}" for directory, names in (
        (TIMING_DIR, ("driver.c", "run.py", "review.py", "PLAN.md")),
        (ANALYSIS_DIR, ("fixture.py", "public_adapter.c", "public_adapter.h", "test_memory.c", "verify.py")),
        (B2_DIR, ("timer.c", "protocol.py")),
    ) for name in names
}


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


protocol = load_module("ck_frozen_burgers2_protocol", B2 / "protocol.py")
require = protocol.require


class Config(ct.Structure):
    _fields_ = [("n", ct.c_size_t), ("steps", ct.c_size_t), ("dt", ct.c_double),
                ("a", ct.c_double * 3), ("D", ct.c_double * 9)]


class TimingConfig(ct.Structure):
    _fields_ = [("solve", Config), ("tensor", ct.c_int)]


class Stats(ct.Structure):
    _fields_ = [(name, ct.c_size_t) for name in
                ("steps", "rhs_evaluations", "forward_ffts", "inverse_ffts", "powered_modes")] + [
        ("dt", ct.c_double), ("auto_threshold", ct.c_double), ("executed", ct.c_int), ("reason", ct.c_int)]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def digest(data):
    return sha(memoryview(data))


def utc():
    return datetime.now(timezone.utc).isoformat()


def freeze():
    data = FREEZE.read_bytes()
    manifest = json.loads(data)
    require(manifest["format"] == "ck-ad3-timing-freeze-v1" and manifest["flags"] == list(FLAGS)
            and manifest["public_diagnostic_flags"] == list(PUBLIC_DIAGNOSTICS), "Wrong benchmark freeze or flags")
    require(manifest["accuracy"] == manifest["public_probe"] == ACCURACY_PATH and set(manifest["files"]) == FREEZE_PATHS,
            "Frozen manifest must have exactly the prescribed sources and evidence files")
    for name, expected in manifest["files"].items():
        require(sha((ROOT / name).read_bytes()) == expected, f"Frozen sources changed: {name}")
    return manifest, sha(data)


def evidence(manifest, freeze_sha):
    return {"manifest_sha256": freeze_sha, "accuracy_sha256": manifest["files"][manifest["accuracy"]],
            "public_probe_sha256": manifest["files"][manifest["public_probe"]],
            "prd_sha256": manifest["files"]["docs/AD3-PRD.md"]}


def read_accuracy(manifest):
    records = json.loads((ROOT / manifest["accuracy"]).read_bytes())
    require(records["python_version"] == manifest["python_version"], "Accuracy fixture used a different Python version")
    require(all(manifest["files"].get(key) == expected for key, expected in records["source_sha256"].items()),
            "Independent accuracy study used different sources")
    require(records["manifest_sha256"] == manifest["files"]["benchmarks/lanyon/upstream.json"],
            "Public accuracy study used a different Git pin inventory")
    pins = {row["variant"]: row for row in records["pin_checks"]}
    for tensor, pin in manifest["pins"].items():
        observed = pins[pin["variant"]]
        require(observed["git_blob_sha1"] == pin["git_blob_sha1"] and observed["revision"] == pin["revision"]
                and observed["dimension"] == 3 and len(observed["face_axes"]) == 3, f"Public {tensor} pin probe is missing")
    public_rows = {(row["n"], row["tensor"]) for row in records["public_row_probes"]
                   if row["setup_impulses"] == IMPULSES and row["public_face_calls"] == IMPULSES * 6
                   and 0 <= row["max_coeff_error"] <= 1e-12}
    require({(n, tensor) for n, tensor, _ in CASES} <= public_rows, "An independent public row gate failed")
    timings = {(row["config"]["n"], row["tensor"], row["config"]["steps"]): row for row in records["timing_input_checks"]}
    require(len(timings) == len(CASES) == len(records["timing_input_checks"]) and set(timings) == set(CASES),
            "Independent accuracy study did not cover the timing cases exactly")
    return timings


def require_fixture_runtime(manifest):
    require(platform.python_version() == manifest["python_version"] and np.__version__ == manifest["numpy_version"],
            "Use the frozen Python and NumPy versions for bitwise fixture replay")


def independent_gate(case, accuracy):
    cfg = case["config"]
    row = accuracy[(cfg["n"], case["tensor"], cfg["steps"])]
    same_case = (row["config"] == cfg and row["initial_sha256"] == case["input_sha256"]
                 and row["reference_sha256"] == case["reference_sha256"])
    provider_pass = {}
    for provider in PROVIDERS:
        measured = case["validation"][provider]
        expected = row["paths"]["fourier" if provider == "fft" else provider]
        provider_pass[provider] = (complete(cfg, provider, expected["status"], expected)
                                   and all(expected[key] == value for key, value in measured["work"].items())
                                   and measured["output_sha256"] == expected["output_sha256"]
                                   and measured["metrics"]["max_abs_error"] == expected["max_final_error"]
                                   and 0 <= expected["max_final_error"] <= case["error_tolerance"]
                                   and 0 <= expected["mean_drift"] <= MASS_TOL)
    return {"fixture_match": same_case, "provider_output_and_work_match": provider_pass,
            "pass": same_case and all(provider_pass.values())}


def pinned_files(tmp, local, manifest):
    inventory = json.loads((HERE.parent / "upstream.json").read_bytes())["AdvectionDiffusion"]
    revision = inventory["revision"]
    pins = {}
    for tensor in TENSORS:
        variant = f"advection_diffusion_{tensor}_3d"
        filename = variant + ".c"
        url = f"https://raw.githubusercontent.com/lanyonai/AdvectionDiffusion/{revision}/implementations/{filename}"
        if local is None:
            with urllib.request.urlopen(url, timeout=30) as response:
                data = response.read()
        else:
            data = (local / filename).read_bytes()
        git_blob = hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
        require(git_blob == inventory["variants"][variant]["C"], f"{tensor} public C Git blob mismatch")
        pins[tensor] = {"variant": variant, "filename": filename, "url": url, "revision": revision,
                        "git_blob_sha1": git_blob, "sha256": sha(data)}
        (tmp / filename).write_bytes(data)
    if manifest is not None:
        require(pins == manifest["pins"], "Pinned build input differs from the timing freeze")
    return pins


def build_commands(seed, pins):
    """Describe actual compile and link commands with a portable build-directory marker."""
    recipe = [("repeated", AD3_SOLVER, []), ("fourier", AD3_FFT, []), ("dispatch", f"{TIMING_DIR}/driver.c", []),
              ("clock", f"{B2_DIR}/timer.c", [])]
    for tensor, kind in TENSORS.items():
        pin = pins[tensor]
        recipe.append((f"public_{tensor}", f"{ANALYSIS_DIR}/public_adapter.c",
                       [*PUBLIC_DIAGNOSTICS, f"-DCK_AD3_TAG={tensor}", f'-DCK_AD3_PIN_PREFIX={pin["variant"]}',
                        "-DCK_AD3_DIM=3", f"-DCK_AD3_ISOTROPIC={1 - kind}", f'-DCK_AD3_PIN="$BUILD/{pin["filename"]}"']))
    commands = [[*FLAGS, "-I", "solver", "-I", ANALYSIS_DIR, *options,
                 "-c", source, "-o", f"$BUILD/{obj}.o"] for obj, source, options in recipe]
    link_order = [obj + ".o" for obj, *_ in recipe]
    if seed == SEEDS[1]:
        link_order.reverse()
    commands.append(["-dynamiclib", "-fno-lto", *["$BUILD/" + name for name in link_order], "-lm",
                     "-o", "$BUILD/ad3_timing.dylib"])
    return commands, link_order


def build(tmp, source_dir, seed, manifest):
    cc = os.environ.get("CC", "clang")
    compiler = subprocess.check_output([cc, "--version"], text=True).strip()
    require("clang version" in compiler.splitlines()[0].lower() and compiler == manifest["compiler"],
            "Expected the frozen Clang release and target")
    pins = pinned_files(tmp, source_dir, manifest)
    commands, order = build_commands(seed, pins)
    for command in commands:
        subprocess.run([cc, *[part.replace("$BUILD", str(tmp)) for part in command]], cwd=ROOT, check=True)
    lib = ct.CDLL(str(tmp / "ad3_timing.dylib"))
    protocol.configure_timer(lib)
    args = [ct.c_int, ct.POINTER(TimingConfig), ct.c_void_p, ct.c_void_p, ct.POINTER(Stats)]
    lib.ck_ad3_timing_dispatch.argtypes = args
    lib.ck_ad3_timing_dispatch.restype = ct.c_int
    lib.ck_ad3_timing_count_public.argtypes = [*args[1:], ct.POINTER(ct.c_size_t)]
    lib.ck_ad3_timing_count_public.restype = ct.c_int
    return lib, {"compiler": compiler, "flags": list(FLAGS), "public_diagnostic_flags": list(PUBLIC_DIAGNOSTICS),
                 "commands": commands, "link_order": order, "pins": pins}


def sample(fixture, n, tensor, steps):
    config, initial_array, exact_array = fixture(n, steps, tensor)
    initial, exact = [np.frombuffer(value, dtype=np.float64) for value in (initial_array, exact_array)]
    config = {**config, "a": list(config["a"]), "D": list(config["D"])}
    require(initial.size == exact.size == n**3 and np.isfinite(initial).all() and np.isfinite(exact).all()
            and config["n"] == n and config["steps"] == steps and 0 < config["dt"] < 1
            and len(config["a"]) == 3 and len(config["D"]) == 9, "Malformed frozen timing fixture")
    return config, initial, exact


def native_config(config, tensor):
    return TimingConfig(Config(config["n"], config["steps"], config["dt"],
                               (ct.c_double * 3)(*config["a"]), (ct.c_double * 9)(*config["D"])), TENSORS[tensor])


def summarize_stats(stats):
    return {name: getattr(stats, name) for name, _ in Stats._fields_}


def complete(config, provider, status, work):
    transforms = provider == "fft"
    steps = config["steps"]
    return (status == 0 and work["steps"] == steps and work["dt"] == config["dt"] and work["reason"] == 1
            and work["executed"] == (2 if transforms else 1)
            and work["rhs_evaluations"] == (0 if transforms else 3 * steps)
            and work["forward_ffts"] == int(transforms) and work["inverse_ffts"] == int(transforms)
            and work["powered_modes"] == (config["n"]**3 if transforms else 0)
            and math.isfinite(work["auto_threshold"]) and work["auto_threshold"] >= 0)


def field_metrics(initial, exact, out):
    if not np.isfinite(out).all():
        return {"finite": False, "max_abs_error": None, "mean_drift": None}
    return {"finite": True, "max_abs_error": float(np.max(np.abs(out - exact))),
            "mean_drift": abs(float(np.mean(out)) - float(np.mean(initial)))}


def field_pass(value, tolerance):
    return (value["finite"] is True and value["max_abs_error"] is not None and value["mean_drift"] is not None
            and 0 <= value["max_abs_error"] <= tolerance and 0 <= value["mean_drift"] <= MASS_TOL)


def preflight_call(lib, provider, cfg, initial, exact, output, counted=False):
    output.fill(np.nan)
    stats, impulses = Stats(), ct.c_size_t()
    pointers = (ct.byref(cfg), initial.ctypes.data, output.ctypes.data, ct.byref(stats))
    if counted:
        status = lib.ck_ad3_timing_count_public(*pointers, ct.byref(impulses))
    else:
        status = lib.ck_ad3_timing_dispatch(PROVIDERS[provider], *pointers)
    return {"status": status, "work": summarize_stats(stats), "output_sha256": digest(output),
            "input_after_sha256": digest(initial), "metrics": field_metrics(initial, exact, output)}, impulses.value


def preflight_conditions(case):
    config = case["config"]
    tolerance = case["error_tolerance"]
    checks = {}
    for provider in PROVIDERS:
        trial, warm = case["validation"][provider], case["warmup"][provider]
        checks[provider] = {
            "complete": complete(config, provider, trial["status"], trial["work"]),
            "field_accuracy": field_pass(trial["metrics"], tolerance),
            "unchanged_input": trial["input_after_sha256"] == case["input_sha256"],
            "warmup_complete": complete(config, provider, warm["status"], warm["work"]),
            "warmup_field_accuracy": field_pass(warm["metrics"], tolerance),
            "warmup_distinct_unchanged_input": warm["input_after_sha256"] == case["warmup_input_sha256"]
                                               and case["warmup_input_sha256"] != case["input_sha256"],
        }
    counted = case["public_setup_validation"]
    checks["public_derived"]["fresh_impulse_count"] = counted["impulses"] == IMPULSES
    checks["public_derived"]["counted_matches_timed_path"] = counted["solve"] == case["validation"]["public_derived"]
    compare = {pair: value is not None and 0 <= value <= tolerance for pair, value in case["max_abs_pair_gap"].items()}
    return {"providers": checks, "pair_agreement": compare,
            "pass": all(compare.values()) and all(all(gates.values()) for gates in checks.values())}


def preflight_case(lib, fixture, n, tensor, steps):
    config, initial, exact = sample(fixture, n, tensor, steps)
    cfg = native_config(config, tensor)
    output = np.empty_like(initial)
    input_sha = digest(initial)
    warm, warm_exact = 0.75 * initial, 0.75 * exact
    warm_sha = digest(warm)
    validation, images = {}, {}
    for provider in PROVIDERS:
        validation[provider], _ = preflight_call(lib, provider, cfg, initial, exact, output)
        images[provider] = output.copy()
    counted, impulses = preflight_call(lib, "public_derived", cfg, initial, exact, output, counted=True)
    warmup = {provider: preflight_call(lib, provider, cfg, warm, warm_exact, output)[0] for provider in PROVIDERS}
    pair_gaps = {pair: float(np.max(np.abs(images[a] - images[b])))
                 if validation[a]["metrics"]["finite"] and validation[b]["metrics"]["finite"] else None
                 for pair, (a, b) in PAIRS.items()}
    input_norm = float(np.max(np.abs(initial)))
    case = {"tensor": tensor, "config": config, "input_sha256": input_sha, "reference_sha256": digest(exact),
            "warmup_input_sha256": warm_sha, "input_max_abs": input_norm, "error_tolerance": ERROR_TOL * max(1., input_norm),
            "validation": validation, "warmup": warmup, "public_setup_validation": {"solve": counted, "impulses": impulses},
            "max_abs_pair_gap": pair_gaps, "blocks": []}
    case["preflight"] = preflight_conditions(case)
    return case, cfg, initial


def measure_case(lib, clock, rng, case, cfg, initial):
    output = np.empty_like(initial)
    pointer = ct.cast(lib.ck_ad3_timing_dispatch, ct.c_void_p)
    for number, order in enumerate(protocol.balanced_orders(tuple(PROVIDERS), rng), 1):
        results = {}
        for provider in order:
            output.fill(np.nan)
            stats, status = Stats(), ct.c_int()
            lib.ck_burgers2_touch(initial.ctypes.data, output.ctypes.data, initial.nbytes)
            ticks = lib.ck_burgers2_solve_ticks(pointer, PROVIDERS[provider], ct.byref(cfg), initial.ctypes.data,
                                                output.ctypes.data, ct.byref(stats), ct.byref(status))
            actual = {"status": status.value, "work": summarize_stats(stats), "output_sha256": digest(output),
                      "input_after_sha256": digest(initial)}
            expected = case["validation"][provider]
            valid = ticks > 0 and all(actual[key] == expected[key] for key in actual)
            results[provider] = {"ticks": ticks, "elapsed_ns": ticks * clock["ns_per_tick"], "valid": valid, **actual}
        case["blocks"].append({"number": number, "order": order, "calls": results})


def write_archive(path, report):
    data = json.dumps(report, indent=2, allow_nan=False) + "\n"
    with path.open("x") as target:
        target.write(data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", choices=SEEDS, type=int, required=True)
    parser.add_argument("--source-dir", type=Path, help="directory containing the two pinned public C files")
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    require(not args.output.exists(), f"Archive already exists: {args.output}")
    started = utc()
    manifest, frozen_sha = freeze()
    require_fixture_runtime(manifest)
    accuracy = read_accuracy(manifest)
    chip = subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"], text=True).strip()
    require(chip == "Apple M4 Max" and platform.machine() == "arm64", "Timing scope requires Apple M4 Max arm64")
    fixture = load_module("ck_ad3_fixture", ANALYSIS / "fixture.py").timing_fixture
    with tempfile.TemporaryDirectory(prefix="ck-ad3-time-") as name:
        lib, build_record = build(Path(name).resolve(), args.source_dir, args.seed, manifest)
        clock = protocol.calibrate(lib)
        order = CASES[::-1] if args.seed == SEEDS[1] else CASES
        jobs = [preflight_case(lib, fixture, *params) for params in order]
        cases = [case for case, _, _ in jobs]
        for case in cases:
            case["accuracy_gate"] = independent_gate(case, accuracy)
        good_cases = sum(case["preflight"]["pass"] and case["accuracy_gate"]["pass"] for case in cases)
        passed = clock["pass"] and good_cases == len(cases)
        print(f"Validated {good_cases}/{len(cases)} cases", flush=True)
        if not args.check_only and passed:
            rng = np.random.default_rng(args.seed)
            for case, cfg, initial in jobs:
                measure_case(lib, clock, rng, case, cfg, initial)
                config = case["config"]
                print(f"{config['n']}³ {case['tensor']} K={config['steps']} completed {len(case['blocks'])} blocks",
                      flush=True)
    require(freeze()[1] == frozen_sha, "Freeze changed while the benchmark ran")
    mode = "validation" if args.check_only else ("timing" if passed else "timing-preflight-failed")
    report = {"mode": mode, "seed": args.seed, "started_utc": started, "finished_utc": utc(), "process_id": os.getpid(),
              "host": {"chip": chip, "machine": platform.machine(), "platform": platform.platform(), "calling_threads": 1,
                       "python_version": platform.python_version(), "numpy_version": np.__version__},
              "clock": clock, "evidence": evidence(manifest, frozen_sha), "build": build_record, "cases": cases}
    write_archive(args.output, report)
    if not args.check_only:
        passed = passed and all(len(case["blocks"]) == protocol.BLOCKS and
                                all(row["valid"] for block in case["blocks"] for row in block["calls"].values())
                                for case in cases)
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
