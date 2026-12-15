"""Run the rounded Orszag–Tang campaign without changing the native solver."""

import argparse
import ctypes as ct
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
import tempfile

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
RUNNER = HERE.parent / "mhd2/run.py"
PRIMARY = HERE.parent / "mhd2/results.json"
_spec = importlib.util.spec_from_file_location("ck_original_mhd2_run", RUNNER)
mhd2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(mhd2)

GRIDS = (128, 256, 512, 1024)
SEEDS = (2026121503, 2026121504)
WORKERS = 8
COMPONENTS = ("rho", "mx", "my", "mz", "Bx", "By", "Bz", "E", "psi")
ORIGINAL_GATES = ("stage positivity", "conserved integral", "half-turn symmetry", "normalized divergence at 1024²")
STATUS = ("ok", "invalid", "allocation_failed", "inadmissible", "nonfinite", "step_failed", "limit")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def file_digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def array_digest(state):
    return digest(memoryview(state).cast("B"))


def write_json(path, data):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(data, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")


def save_array(directory, name, array, files):
    path = directory / name
    with path.open("xb") as stream:
        np.save(stream, array, allow_pickle=False)
    files[name] = file_digest(path)


def half_turn(state):
    return np.max(np.abs(state - state[::-1, ::-1, :] * mhd2.HALF_TURN), axis=(0, 1)).tolist()


def differences(left, right):
    absolute = np.abs(left - right)
    return {"max_abs_by_component": np.max(absolute, axis=(0, 1)).tolist(),
            "mean_abs_by_component": np.mean(absolute, axis=(0, 1)).tolist()}


def perturb(reference, seed):
    """Consume one PCG64 word per cell in y, x order."""
    n = reference.shape[0]
    words = np.random.PCG64(seed).random_raw(n * n)
    positive = (words & np.uint64(1)).reshape(n, n).astype(np.bool_)
    state = reference.copy(order="C")
    energy = state[:, :, mhd2.ENERGY]
    moved = np.nextafter(energy, np.where(positive, np.inf, -np.inf))
    bits = energy.view(np.uint64)
    expected = np.where(positive, bits + np.uint64(1), bits - np.uint64(1))
    mhd2.require(np.isfinite(moved).all() and (energy > 0.0).all() and np.array_equal(moved.view(np.uint64), expected),
                 "Energy perturbation must move each positive value by one finite binary64 step")
    energy[:] = moved
    return state, {"method": "one_nextafter_step_per_energy_cell", "state_sha256": array_digest(state),
                   "bit_generator": "PCG64", "seed": seed, "words": int(words.size),
                   "uint64_words_sha256": array_digest(words), "direction_low_bits_sha256": array_digest(positive),
                   "positive_directions": int(np.count_nonzero(positive)),
                   "negative_directions": int(words.size - np.count_nonzero(positive)),
                   "reference_state_sha256": array_digest(reference)}


def solve(library, initial, steps_path):
    """Log accepted times and copy the final predecessor's GLM fields."""
    n = initial.shape[0]
    report = mhd2.Report()
    config = mhd2.Config(n, WORKERS, mhd2.FINAL)
    out = np.empty_like(initial)
    final_predecessor = None
    last_step, last_time = -1, None
    errors = []
    late_time = mhd2.FINAL - max(0.002, 0.35 / (2.0 * n * mhd2.CH))

    with steps_path.open("x", encoding="utf-8", buffering=1) as log:
        @mhd2.OBSERVER
        def observe(step, time, pointer, cells, _):
            nonlocal final_predecessor, last_step, last_time
            if errors:
                return
            try:
                mhd2.require(cells == n * n and step == last_step + 1 and math.isfinite(time),
                             "Native step index, time or grid mismatch")
                mhd2.require((step == 0 and time == 0.0) or
                             (last_time is not None and last_time < time <= mhd2.FINAL),
                             "Native observer times must increase through the target")
                log.write(json.dumps({"step": step, "time": time}, allow_nan=False) + "\n")
                last_step, last_time = step, time
                if late_time <= time < mhd2.FINAL:
                    data = np.ctypeslib.as_array((ct.c_double * (cells * 9)).from_address(pointer))
                    data = data.reshape(n, n, 9)
                    fields = np.ascontiguousarray(data[:, :, (mhd2.BX, mhd2.BY, mhd2.PSI)])
                    final_predecessor = time, fields
            except Exception as error:
                errors.append(error)

        ptr = mhd2.PTR
        status = library.ck_mhd2_solve_observed(ct.byref(config), ptr(initial.ctypes.data), ptr(out.ctypes.data),
                                               ct.byref(report), observe, None)

    if errors:
        raise RuntimeError("Native observer could not record the step sequence") from errors[0]
    observed = {"last_step": last_step if last_step >= 0 else None, "last_time": last_time}
    if status == 0:
        mhd2.require(last_step == report.steps and last_time == mhd2.FINAL and final_predecessor is not None,
                     "The observer lacks the final accepted step or its predecessor")
    return status, out, report, final_predecessor, observed


def evaluate_gates(record, metrics, observed, final_is_finite):
    gates = {
        "finite initial field": record["initial_finite"],
        "positive initial density and pressure": record["initial_min_density"] > 0.0
        and record["initial_min_pressure"] > 0.0,
        "initial half-turn": (max(record["initial_half_turn_by_component"]) == 0.0
                              if record["kind"] == "rounded" else
                              max(record["initial_half_turn_by_component"]) > 0.0),
        "native solve": record["native_status"] == 0,
        "finite final field": final_is_finite,
        "target and step count": metrics is not None and observed == {"last_step": metrics["steps"], "last_time": mhd2.FINAL},
        "eight partitions": metrics is not None and metrics["workers"] == WORKERS,
    }
    gates.update({key: metrics is not None and key not in metrics["gate_failures"] for key in ORIGINAL_GATES})
    return gates


def assess_case(record, metrics, reference_out, out):
    initial_defect = max(record["initial_half_turn_by_component"])
    final_defect = max(metrics["symmetry_by_component"]) if metrics is not None else None
    record["final_half_turn_max"] = final_defect
    if record["kind"] == "rounded":
        record["predictions"] = {"zero_initial_half_turn": initial_defect == 0.0,
                                 "zero_final_half_turn": final_defect == 0.0}
        return

    amplification = final_defect / initial_defect if initial_defect > 0.0 and final_defect is not None else None
    record["predictions"] = {"nonzero_initial_half_turn": initial_defect > 0.0,
                             "final_half_turn_above_1e-12": final_defect is not None and final_defect > 1e-12,
                             "amplification_in_1e4_to_1e11": amplification is not None and 1e4 <= amplification <= 1e11}
    record["comparison"].update(output_vs_rounded=differences(out, reference_out)
                                if out is not None and reference_out is not None else None,
                                half_turn_amplification=amplification,
                                exceeds_half_turn_gate=None if final_defect is None else final_defect > 1e-7)


def run_case(library, outdir, state, initialization, *, seed=None, reference=None, reference_out=None):
    n = state.shape[0]
    mhd2.require(state.shape == (n, n, 9) and state.dtype == np.float64 and state.flags.c_contiguous,
                 "Initial state must be a native float64 C-order (n,n,9) array")
    state_sha = array_digest(state)
    mhd2.require(initialization.get("state_sha256") == state_sha, "Initialization evidence state digest mismatch")
    kind = "rounded" if seed is None else "sensitivity"
    directory = outdir / (f"rounded-{n}" if seed is None else f"sensitivity-{seed}")
    directory.mkdir()
    files = {}
    save_array(directory, "initial.npy", state, files)
    if seed is None:
        direct = mhd2.initial_state(n, reflected=False)
        save_array(directory, "direct.npy", direct, files)
        comparison = {"input_vs_direct": differences(state, direct),
                      "direct_input_half_turn_by_component": half_turn(direct),
                      "direct_input_sha256": array_digest(direct)}
    else:
        comparison = {"input_vs_rounded": differences(state, reference)}

    initial_finite = bool(np.isfinite(state).all())
    with np.errstate(all="ignore"):
        initial_density = float(np.min(state[:, :, mhd2.RHO]))
        initial_pressure = float(np.min(mhd2.pressure(state)))
        initial_defect = half_turn(state)
    mhd2.require(initial_finite and math.isfinite(initial_pressure) and all(map(math.isfinite, initial_defect)),
                 "Initialization did not supply finite diagnostics")

    print(f"Starting {directory.name}, {n}², {WORKERS} partitions", flush=True)
    steps_path = directory / "steps.jsonl"
    status, out, report, previous, observed = solve(library, state, steps_path)
    mhd2.require(array_digest(state) == state_sha, "Native solve modified its input")
    files[steps_path.name] = file_digest(steps_path)
    metrics, final_sha, previous_time, final_finite = None, None, None, False
    if status == 0:
        save_array(directory, "final.npy", out, files)
        final_sha = array_digest(out)
        previous_time, penultimate = previous
        save_array(directory, "penultimate.npy", penultimate, files)
        final_finite = bool(np.isfinite(out).all())
        if final_finite:
            metrics = mhd2.calculate(state, out, report, None, previous)
            del metrics["solver_seconds"]
            glm_scale = mhd2.CH ** 2 * metrics["centered_div_b_l1"]
            metrics["glm_reference_scale"] = glm_scale
            metrics["glm_residual_ratio"] = metrics["glm_centered_residual_l1"] / glm_scale if glm_scale else None
            metrics["inactive_output_max"] = [float(np.abs(out[:, :, i]).max()) for i in (mhd2.MZ, mhd2.BZ)]
    record = {"format": 1, "kind": kind, "n": n, "seed": seed, "config": {"n": n, "workers": WORKERS, "final_time": mhd2.FINAL},
              "status": "complete" if status == 0 else "native_failure", "native_status": status,
              "native_status_name": STATUS[status] if 0 <= status < len(STATUS) else "unknown",
              "files": files, "initialization": initialization, "initial_sha256": state_sha, "final_sha256": final_sha,
              "initial_finite": initial_finite, "initial_min_density": initial_density, "initial_min_pressure": initial_pressure,
              "initial_half_turn_by_component": initial_defect, "penultimate_time": previous_time,
              "observed": observed, "metrics": metrics, "comparison": comparison}
    gates = evaluate_gates(record, metrics, observed, final_finite)
    record.update(gates=gates, gate_failures=[key for key, value in gates.items() if not value],
                  gates_pass=all(gates.values()))
    assess_case(record, metrics, reference_out, out if final_finite else None)
    write_json(directory / "record.json", record)
    print(f"{directory.name}: {observed['last_step']} accepted steps, failed gates {record['gate_failures']}", flush=True)
    return directory, record


def refinement(cases):
    results = []
    for (coarse, cr), (fine, fr) in zip(cases, cases[1:]):
        error = None
        if cr["metrics"] is not None and fr["metrics"] is not None:
            c = np.load(coarse / "final.npy", allow_pickle=False, mmap_mode="r")
            f = np.load(fine / "final.npy", allow_pickle=False, mmap_mode="r")
            reduced = mhd2.averaged_to(f[:, :, mhd2.RHO:mhd2.RHO + 1], cr["n"])[:, :, 0]
            error = float(np.mean(np.abs(c[:, :, mhd2.RHO] - reduced)))
        results.append({"coarse": cr["n"], "fine": fr["n"], "density_l1": error})
    errors = [row["density_l1"] for row in results]
    decreasing = bool(errors) and all(value is not None for value in errors) and all(
        coarse > fine for coarse, fine in zip(errors, errors[1:]))
    return results, decreasing


def provenance(build_dir):
    compiler = os.environ.get("CC", "clang")
    link = ("-dynamiclib",) if sys.platform == "darwin" else ("-shared", "-fPIC")
    paths = (ROOT / "solver/mhd2.c", ROOT / "solver/mhd2.h", ROOT / "solver/mhd2_flux.h",
             HERE / "initial.py", HERE / "study.py", RUNNER, ROOT / "docs/MHD-ROUNDING-PRD.md",
             ROOT / "docs/MHD-PRD.md", PRIMARY)
    sources = {str(path.relative_to(ROOT)): file_digest(path) for path in paths}
    return {"compiler_command": compiler,
            "compiler_version": subprocess.check_output([compiler, "--version"], text=True).splitlines(),
            "target": subprocess.check_output([compiler, "-dumpmachine"], text=True).strip(),
            "compiler_flags": list(mhd2.FLAGS), "link_flags": [*link, "-lm"],
            "library_sha256": file_digest(build_dir / "mhd2_shared"), "sources": sources,
            "system": platform.platform(), "machine": platform.machine(), "byteorder": sys.byteorder,
            "python_version": platform.python_version(), "numpy_version": np.__version__}


def run_study(library, outdir, initializer, grids, seeds):
    rounded = []
    for n in grids:
        state, evidence = initializer(n)
        rounded.append(run_case(library, outdir, state, evidence))
    del state
    baseline, rounded_result = rounded[-1]
    reference = np.load(baseline / "initial.npy", allow_pickle=False)
    reference_out = (np.load(baseline / "final.npy", allow_pickle=False, mmap_mode="r")
                     if rounded_result["metrics"] is not None else None)
    sensitivity = []
    for seed in seeds:
        state, evidence = perturb(reference, seed)
        sensitivity.append(run_case(library, outdir, state, evidence, seed=seed,
                                    reference=reference, reference_out=reference_out))
    comparisons, decreasing = refinement(rounded)
    return rounded, sensitivity, comparisons, decreasing


def summarize(rounded, sensitivity, comparisons, decreasing, outdir):
    def cases(entries):
        return [{"path": directory.name + "/record.json", "sha256": file_digest(directory / "record.json"),
                 "n": record["n"], "seed": record["seed"], "gates_pass": record["gates_pass"],
                 "gate_failures": record["gate_failures"], "predictions": record["predictions"]}
                for directory, record in entries]

    primary = json.loads(PRIMARY.read_text(encoding="utf-8"))
    original = next(case for case in primary["cases"] if case["n"] == GRIDS[-1])
    rounded_pass = all(record["gates_pass"] for _, record in rounded) and decreasing
    sensitivity_pass = len(sensitivity) == 2 and all(record["gates_pass"] for _, record in sensitivity)
    return {"format": 1, "build_sha256": file_digest(outdir / "build.json"), "components": list(COMPONENTS),
            "grids": list(GRIDS), "workers": WORKERS, "final_time": mhd2.FINAL, "seeds": list(SEEDS),
            "rounded": cases(rounded), "sensitivity": cases(sensitivity),
            "density_restriction": comparisons, "density_restriction_decreases": decreasing,
            "rounded_gates_pass": rounded_pass, "sensitivity_gates_pass": sensitivity_pass,
            "designate_rounded_reference_input": rounded_pass,
            "both_tested_perturbations_pass": sensitivity_pass,
            "historical_primary": {"sha256": file_digest(PRIMARY), "n": original["n"],
                                   "gate_failures": original["gate_failures"],
                                   "half_turn_max": max(original["symmetry_by_component"]),
                                   "gates_pass": primary["gates_pass"]}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="new directory for the six results and their replay data")
    args = parser.parse_args()
    from initial import initial_state

    args.out.mkdir()
    with tempfile.TemporaryDirectory(prefix="ck-mhd-rounding-") as folder:
        build_dir = Path(folder)
        library = mhd2.native(build_dir)
        build = provenance(build_dir)
        write_json(args.out / "build.json", build)
        rounded, sensitivity, comparisons, decreasing = run_study(library, args.out, initial_state, GRIDS, SEEDS)
    mhd2.require(all(file_digest(ROOT / path) == sha for path, sha in build["sources"].items()),
                 "A frozen source changed during the campaign")
    summary = summarize(rounded, sensitivity, comparisons, decreasing, args.out)
    write_json(args.out / "summary.json", summary)
    return 0 if summary["rounded_gates_pass"] and summary["sensitivity_gates_pass"] else 1


if __name__ == "__main__":
    sys.exit(main())
