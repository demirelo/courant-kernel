"""Verify the smooth higher-order PEC cavity with independent modal cell averages."""

import argparse
import ctypes as ct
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
BASELINE = HERE.parent / "pec"
sys.path.insert(0, str(BASELINE))
from reference import gaussian, gaussian_modal, mixed_modes
from run import (CFL, DOUBLE, FLAGS, GRIDS, INACTIVE, OBSERVER, PTR, SIZE, TIMES,
                 Info, digest, divergence, energy, l1, max_abs, pointer, require, symmetry)


CLEANING_FLOOR = 1e-12
ENERGY_LIMIT = 5e-13
FIELDS = ("Ex", "Ey", "Ez", "Bx", "By", "Bz", "phi", "psi")


def configure(library):
    library.ck_cavity3_plan_create.argtypes = [SIZE, DOUBLE, DOUBLE, ct.POINTER(PTR)]
    library.ck_cavity3_plan_create.restype = ct.c_int
    library.ck_cavity3_plan_info.argtypes = [PTR]
    library.ck_cavity3_plan_info.restype = Info
    library.ck_cavity3_plan_destroy.argtypes = [PTR]
    library.ck_cavity3_plan_destroy.restype = None
    library.ck_cavity3_solve.argtypes = [PTR, PTR, PTR, OBSERVER, PTR]
    library.ck_cavity3_solve.restype = ct.c_int


def build(folder, compiler):
    test = folder / "cavity3-test"
    library = folder / "cavity3-shared"
    shared = ("-dynamiclib",) if sys.platform == "darwin" else ("-shared", "-fPIC")
    subprocess.run([compiler, *FLAGS, str(ROOT / "solver/cavity3_test.c"), "-lm",
                    "-o", str(test)], check=True)
    subprocess.run([str(test)], check=True)
    subprocess.run([compiler, *FLAGS, *shared, str(ROOT / "solver/cavity3.c"), "-lm",
                    "-o", str(library)], check=True)
    dll = ct.CDLL(str(library))
    configure(dll)
    return dll


def solve(library, initial, time):
    n = initial.shape[0]
    out = np.empty_like(initial)
    plan = PTR()
    require(library.ck_cavity3_plan_create(n, time, CFL, ct.byref(plan)) == 0,
            "Cavity3 plan creation failed")
    history = []

    @OBSERVER
    def observe(_step, data, cells, _context):
        raw = (DOUBLE * (cells * len(FIELDS))).from_address(data)
        history.append(energy(np.ctypeslib.as_array(raw).reshape(initial.shape)))

    try:
        info = library.ck_cavity3_plan_info(plan)
        require(info.n == n and 0.0 < info.cfl <= CFL and
                abs(info.steps * info.dt - time) <= math.ulp(time), "Cavity3 schedule failed")
        initial_hash = digest(initial.tobytes())
        status = library.ck_cavity3_solve(plan, pointer(initial), pointer(out), observe, None)
        require(status == 0 and np.isfinite(out).all(), "Cavity3 solve failed")
        require(initial_hash == digest(initial.tobytes()), "Cavity3 changed the input field")
        require(len(history) == info.steps + 1 and np.isfinite(history).all(),
                "Missing or nonfinite Cavity3 completed-step energies")
        return out, {
            "steps": info.steps, "dt": info.dt, "cfl": info.cfl,
            "initial_field_sha256": initial_hash, "final_field_sha256": digest(out.tobytes()),
            "initial_energy": history[0], "final_energy": history[-1],
            "relative_energy_loss": (history[0] - history[-1]) / history[0],
            "maximum_relative_energy_increase": max(0.0, float(np.max(np.diff(history)))) / history[0],
        }
    finally:
        library.ck_cavity3_plan_destroy(plan)


def gaussian_checks(library, baseline, check):
    results = []
    for time, baseline_time in zip(TIMES, baseline, strict=True):
        require(time == baseline_time["time"], "Unexpected baseline Gaussian times")
        rows = []
        for n, baseline_row in zip(GRIDS, baseline_time["grids"], strict=True):
            require(n == baseline_row["n"], "Unexpected baseline Gaussian grids")
            initial = gaussian(n)
            exact = gaussian_modal(n, time, 160)
            initial_gap = max_abs(initial - gaussian_modal(n, 0.0, 160))
            modal_gap = max_abs(exact - gaussian_modal(n, time, 96))
            state, schedule = solve(library, initial, time)
            diff = state - exact
            bdiv = divergence(state, 3, 4, -1)
            ez_error = l1(diff[:, :, 2])
            row = {"n": n, "ez_l1": ez_error, "original_ez_l1": baseline_row["ez_l1"],
                   "original_over_cavity3_ez_l1": baseline_row["ez_l1"] / ez_error,
                   "component_l1": np.mean(np.abs(diff), axis=(0, 1)).tolist(),
                   "component_linf": np.max(np.abs(diff), axis=(0, 1)).tolist(),
                   "inactive_max": max_abs(state[:, :, INACTIVE]), "symmetry_max": symmetry(state),
                   "electric_div_l1": l1(divergence(state, 0, 1, 1)),
                   "magnetic_div_l1": l1(bdiv), "magnetic_div_linf": max_abs(bdiv),
                   "magnetic_div_error_l1": l1(bdiv - divergence(exact, 3, 4, -1)),
                   "psi_l1": l1(state[:, :, 7]), "psi_linf": max_abs(state[:, :, 7]),
                   "modal_initial_max": initial_gap, "modal_refine_max": modal_gap, **schedule}
            case = f"Gaussian t={time}, n={n}"
            check(initial_gap < 2e-11 and modal_gap < 2e-12, f"{case} modal convergence")
            check(all(schedule[key] == baseline_row[key] for key in ("steps", "dt", "cfl")),
                  f"{case} identical time schedule")
            check(row["inactive_max"] == 0.0, f"{case} inactive fields")
            check(row["symmetry_max"] < 1e-12, f"{case} symmetry")
            check(schedule["maximum_relative_energy_increase"] < ENERGY_LIMIT, f"{case} energy")
            check(ez_error < baseline_row["ez_l1"], f"{case} lower Ez error than original")
            if time == TIMES[-1]:
                even_wall = gaussian_modal(n, time, 160, even_wall=True)
                even_error = l1(state[:, :, 2] - even_wall[:, :, 2])
                row["even_wall_ez_l1"] = even_error
                row["even_wall_error_ratio"] = even_error / ez_error
                if n >= 100:
                    check(even_error >= 4 * ez_error, f"{case} rejects even-wall reference")
            rows.append(row)
            print(f"{case}, Ez L1 {ez_error:.6g}, psi L1 {row['psi_l1']:.6g}", flush=True)
        consecutive = list(zip(rows, rows[1:]))
        cleanup = {}
        for key in ("psi_l1", "magnetic_div_l1"):
            cleanup[key] = []
            for coarse, fine in consecutive:
                under_floor = max(coarse[key], fine[key]) < CLEANING_FLOOR
                cleanup[key].append({"coarse_n": coarse["n"], "fine_n": fine["n"],
                                     "both_under_floor": under_floor,
                                     "strict_decrease": coarse[key] > fine[key]})
                check(under_floor or coarse[key] > fine[key],
                      f"Gaussian t={time}, {coarse['n']} to {fine['n']} {key} decreases or meets floor")
        orders = [math.log2(coarse["ez_l1"] / fine["ez_l1"]) for coarse, fine in consecutive]
        check(min(orders) > 1.5, f"Gaussian t={time} both Ez orders above 1.5")
        results.append({"time": time, "ez_l1_orders": orders, "cleaning": cleanup, "grids": rows})
    return results


def manufactured_checks(library, check):
    time = 0.47
    rows = []
    for n in (64, 100, 200):
        initial, exact = mixed_modes(n, 0.0), mixed_modes(n, time)
        state, schedule = solve(library, initial, time)
        error = np.mean(np.abs(state - exact), axis=(0, 1))
        div_axes = ((0, 1, 1), (3, 4, -1))
        div_initial = [l1(divergence(initial, *axes)) for axes in div_axes]
        div_final = [l1(divergence(state, *axes)) for axes in div_axes]
        div_error = [l1(divergence(state, *axes) - divergence(exact, *axes)) for axes in div_axes]
        activation = np.max(np.abs(state), axis=(0, 1)).tolist()
        case = f"Manufactured t={time}, n={n}"
        check(min(activation) > 0.03, f"{case} activation of all fields")
        check(min(*div_initial, *div_final) > 0.1, f"{case} activation of both divergence waves")
        check(float(np.max(error)) < 0.02 and max(div_error) < 0.07, f"{case} error limits")
        check(schedule["maximum_relative_energy_increase"] < ENERGY_LIMIT, f"{case} energy")
        rows.append({"n": n, "component_l1": error.tolist(), "component_max_abs": activation,
                     "initial_div_l1": div_initial, "final_div_l1": div_final,
                     "div_error_l1": div_error, **schedule})
        print(f"{case}, largest component L1 {max(error):.6g}", flush=True)
    orders = [math.log2(coarse / fine) for coarse, fine in zip(rows[1]["component_l1"],
                                                             rows[2]["component_l1"], strict=True)]
    check(min(orders) > 2.5, "Manufactured 100 to 200 all eight L1 orders above 2.5")
    return {"time": time, "grids": rows, "orders_from_n100_to_n200": orders}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    compiler = os.environ.get("CC", "clang")
    archived = BASELINE / "results-m4-max.json"
    original = json.loads(archived.read_text(encoding="utf-8"))
    gates = {}

    def check(condition, label):
        require(label not in gates, f"Duplicate gate {label}")
        gates[label] = bool(condition)

    with tempfile.TemporaryDirectory(prefix="ck-cavity3-") as folder:
        library = build(Path(folder), compiler)
        check(True, "C11 operator, complete-step, and API tests")
        gaussian_results = gaussian_checks(library, original["gaussian"], check)
        manufactured_results = manufactured_checks(library, check)
    files = sorted([*ROOT.glob("solver/cavity3*"), ROOT / "solver/pec.h", ROOT / "solver/pec_internal.h",
                    HERE / "PLAN.md", Path(__file__).resolve(), BASELINE / "run.py", BASELINE / "reference.py"])
    report = {
        "scope": "Courant Kernel only. Public component and paired timing gates do not apply.",
        "fields": FIELDS, "platform": platform.platform(), "numpy": np.__version__,
        "cpu": (subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"],
                                        text=True).strip() if sys.platform == "darwin"
                else platform.processor()),
        "compiler": subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
        "flags": FLAGS, "cfl_limit": CFL, "cleaning_floor": CLEANING_FLOOR,
        "baseline": str(archived.relative_to(ROOT)), "baseline_sha256": digest(archived.read_bytes()),
        "source_hashes": {str(path.relative_to(ROOT)): digest(path.read_bytes()) for path in files},
        "gaussian": gaussian_results, "manufactured": manufactured_results, "gates": gates,
    }
    if args.output is not None:
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    failures = [label for label, passed in gates.items() if not passed]
    if failures:
        for label in failures:
            print(f"FAIL {label}", file=sys.stderr)
        raise SystemExit(1)
    print("Cavity3 wall, modal, energy, cleaning, and convergence checks passed.")


if __name__ == "__main__":
    main()
