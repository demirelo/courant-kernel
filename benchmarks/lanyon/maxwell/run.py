"""Check and time three periodic Maxwell component paths on a common driver."""

import argparse
import ctypes as ct
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import random
import statistics
import subprocess
import sys
import tempfile
import urllib.request

import numpy as np


HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
REV = "801558f7f5e5f47398f9be0b6365c0193dcb2691"
SOURCE = f"https://raw.githubusercontent.com/lanyonai/MaxwellEquations/{REV}/implementations/maxwell_2d.c"
SOURCE_SHA = "573049d0ac0edfeb0ac248bce071beda87d65b9b81643123fbbd1de593429f97"
TIME = 0.137
CFL = 0.4
NAMES = ("ck", "lanyon_characteristic_projected", "lanyon_unmodified_lf_components")
CONSTRUCTORS = ("ck_mx2_plan_create", "mx2_lanyon_plan_create", "mx2_lanyon_raw_plan_create")
FLAGS = ("-std=c11", "-O3", "-ffp-contract=off", "-fno-fast-math",
         "-Wall", "-Wextra", "-Wpedantic", "-Werror")
PTR = ct.c_void_p
SIZE = ct.c_size_t
DOUBLE = ct.c_double
OBSERVER = ct.CFUNCTYPE(None, SIZE, PTR, SIZE, PTR)


class Info(ct.Structure):
    _fields_ = [("n", SIZE), ("steps", SIZE), ("dt", DOUBLE), ("cfl", DOUBLE)]


def build(folder, source_dir, compiler):
    source = folder / "maxwell_2d.c"
    if source_dir is None:
        with urllib.request.urlopen(SOURCE, timeout=25) as response:
            source.write_bytes(response.read())
    else:
        source.write_bytes((source_dir / source.name).read_bytes())
    if hashlib.sha256(source.read_bytes()).hexdigest() != SOURCE_SHA:
        raise ValueError("Unexpected SHA-256 for the pinned Maxwell source")
    unit = folder / "maxwell_unity.c"
    unit.write_text("".join(f'#include "{path}"\n' for path in
                            (HERE / "timer.c", REPO / "solver/mx2.c", HERE / "adapter.c")),
                    encoding="utf-8")
    library = folder / "maxwell_shared"
    link = ("-dynamiclib",) if sys.platform == "darwin" else ("-shared", "-fPIC")
    subprocess.run([compiler, *FLAGS, *link, "-I", str(folder), str(unit), "-lm",
                    "-o", str(library)], check=True)
    return ct.CDLL(str(library))


def configure(library):
    for name in CONSTRUCTORS:
        function = getattr(library, name)
        function.argtypes = [SIZE, DOUBLE, DOUBLE, ct.POINTER(PTR)]
        function.restype = ct.c_int
    library.ck_mx2_plan_info.argtypes = [PTR]
    library.ck_mx2_plan_info.restype = Info
    library.ck_mx2_plan_destroy.argtypes = [PTR]
    library.ck_mx2_plan_destroy.restype = None
    library.ck_mx2_solve.argtypes = [PTR, PTR, PTR]
    library.ck_mx2_solve.restype = ct.c_int
    library.ck_mx2_solve_observed.argtypes = [PTR, PTR, PTR, OBSERVER, PTR]
    library.ck_mx2_solve_observed.restype = ct.c_int
    library.mx2_timed_solve.argtypes = [ct.c_int, ct.c_int, SIZE, DOUBLE, DOUBLE,
                                        PTR, PTR, PTR, ct.POINTER(ct.c_uint64)]
    library.mx2_timed_solve.restype = ct.c_int


def require(condition, description):
    if not condition:
        raise RuntimeError(description)


def address(array):
    return PTR(array.ctypes.data)


def field(n, time, waves):
    centers = (np.arange(n) + 0.5) / n
    x = centers[None, :]
    y = centers[:, None]
    state = np.zeros((n, n, 6), dtype=np.float64)
    for polarization, mx, my, scale, phase in waves:
        length = math.hypot(mx, my)
        values = (scale * np.sinc(mx / n) * np.sinc(my / n) *
                  np.cos(2.0 * math.pi * (mx * x + my * y - length * time) + phase))
        if polarization == "tm":
            state[:, :, 2] += values
            state[:, :, 3] += values * my / length
            state[:, :, 4] -= values * mx / length
        else:
            state[:, :, 0] -= values * my / length
            state[:, :, 1] += values * mx / length
            state[:, :, 5] += values
    return state


def energy(values):
    return float(0.5 * np.mean(np.sum(values * values, axis=-1)))


def centered_div(values, horizontal, vertical):
    dx = np.roll(values[:, :, horizontal], -1, axis=1) - np.roll(values[:, :, horizontal], 1, axis=1)
    dy = np.roll(values[:, :, vertical], -1, axis=0) - np.roll(values[:, :, vertical], 1, axis=0)
    return (dx + dy) * (values.shape[0] / 2)


def solve(library, provider, initial, observe=None):
    plan = PTR()
    n = initial.shape[0]
    out = np.empty_like(initial)
    constructor = getattr(library, CONSTRUCTORS[provider])
    require(constructor(n, TIME, CFL, ct.byref(plan)) == 0, "Maxwell plan creation failed")
    try:
        info = library.ck_mx2_plan_info(plan)
        require(info.cfl <= CFL and info.n == n, "Invalid Maxwell integration schedule")
        if observe is None:
            rc = library.ck_mx2_solve(plan, address(initial), address(out))
        else:
            @OBSERVER
            def callback(step, data, cells, _):
                view = np.ctypeslib.as_array((DOUBLE * (cells * 6)).from_address(data))
                observe(step, view.reshape(n, n, 6))

            rc = library.ck_mx2_solve_observed(plan, address(initial), address(out), callback, None)
        require(rc == 0 and np.isfinite(out).all(), "Maxwell solve failed")
        return out, {"steps": info.steps, "dt": info.dt, "cfl": info.cfl}
    finally:
        library.ck_mx2_plan_destroy(plan)


def metrics(initial, actual, exact):
    n = initial.shape[0]
    diff = actual - exact
    delta_sum = np.sum(actual, axis=(0, 1)) - np.sum(initial, axis=(0, 1))
    bdiv = centered_div(actual, 3, 4)
    reference_bdiv = centered_div(exact, 3, 4)
    ediv = centered_div(actual, 0, 1)
    e0, e1 = energy(initial), energy(actual)
    return {
        "component_l1": np.mean(np.abs(diff), axis=(0, 1)).tolist(),
        "component_l2": np.sqrt(np.mean(diff * diff, axis=(0, 1))).tolist(),
        "component_linf": np.max(np.abs(diff), axis=(0, 1)).tolist(),
        "relative_energy_loss": (e0 - e1) / e0,
        "initial_energy": e0,
        "final_energy": e1,
        "component_sum_drift": delta_sum.tolist(),
        "max_component_mean_drift": float(np.max(np.abs(delta_sum))) / (n * n),
        "div_b_l1": float(np.mean(np.abs(bdiv))),
        "div_b_linf": float(np.max(np.abs(bdiv))),
        "div_b_error_l1": float(np.mean(np.abs(bdiv - reference_bdiv))),
        "div_e_l1": float(np.mean(np.abs(ediv))),
    }


def diagonal_checks(library):
    waves = [("tm", 2, 2, 1.0, 0.0)]
    rows = []
    for n in (50, 100, 200):
        initial, exact = field(n, 0.0, waves), field(n, TIME, waves)
        history = []
        native, schedule = solve(library, 0, initial, lambda _k, q: history.append(energy(q)))
        projected, _ = solve(library, 1, initial)
        raw, _ = solve(library, 2, initial)
        require(len(history) == schedule["steps"] + 1, "Missing per-step energy measurements")
        largest_energy_increase = max(float(np.max(np.diff(history))), 0.0)
        require(largest_energy_increase < 2e-13, "Diagonal TM energy increased at a step")
        agreement = float(np.max(np.abs(native - projected)))
        require(agreement < 3e-13, "Matched Maxwell methods disagree")
        reverse = field(n, -TIME, waves)
        require(np.mean(np.abs(native[:, :, 2] - exact[:, :, 2])) <
                0.2 * np.mean(np.abs(native[:, :, 2] - reverse[:, :, 2])),
                "Diagonal phase does not distinguish the forward and reverse solutions")
        result = {}
        for name, values in zip(NAMES, (native, projected, raw)):
            inactive = float(np.max(np.abs(values[:, :, (0, 1, 5)])))
            require(inactive == 0.0, "Inactive Maxwell component became nonzero")
            result[name] = metrics(initial, values, exact)
            result[name]["inactive_linf"] = inactive
            require(result[name]["max_component_mean_drift"] < 3e-14, "Component sums drifted")
            require(result[name]["relative_energy_loss"] >= -2e-13, "Final TE/TM energy increased")
        row = {"n": n, **schedule, "matched_linf": agreement,
               "largest_native_energy_step_increase": largest_energy_increase, **result}
        if n == 100:
            row["center_row_ez"] = {
                "row": n // 2,
                "exact": exact[n // 2, :, 2].tolist(),
                "ck": native[n // 2, :, 2].tolist(),
                "lanyon_unmodified_lf_components": raw[n // 2, :, 2].tolist(),
            }
        rows.append(row)
    error = [row["ck"]["component_l1"][2] for row in rows]
    energy_loss = [row["ck"]["relative_energy_loss"] for row in rows]
    require(all(fine < coarse for coarse, fine in zip(energy_loss, energy_loss[1:])),
            "Diagonal energy loss did not decrease on refinement")
    order = [math.log2(coarse / fine) for coarse, fine in zip(error, error[1:])]
    require(min(order) > 1.5, "Diagonal TM L1 order is below the fixed threshold")
    return rows, order


def oblique_divergence_checks(library):
    waves = [("tm", 2, 1, 1.0, 0.29)]
    rows = []
    for n in (50, 100, 200):
        initial, exact = field(n, 0.0, waves), field(n, TIME, waves)
        native, _ = solve(library, 0, initial)
        rows.append({"n": n, **metrics(initial, native, exact)})
    norms = [row["div_b_l1"] for row in rows]
    require(all(fine < coarse for coarse, fine in zip(norms, norms[1:])),
            "Centered magnetic divergence did not decrease on refinement")
    return rows, [math.log2(coarse / fine) for coarse, fine in zip(norms, norms[1:])]


def axis_checks(library):
    rows = []
    for mx, my in ((2, 0), (-2, 0), (0, 2), (0, -2)):
        n = 64
        waves = [("tm", mx, my, 1.0, 0.19)]
        initial, exact = field(n, 0.0, waves), field(n, TIME, waves)
        history = []

        def observe(_k, state):
            if mx:
                characteristic = state[0, :, 2] - math.copysign(1, mx) * state[0, :, 4]
            else:
                characteristic = state[:, 0, 2] + math.copysign(1, my) * state[:, 0, 3]
            tv = np.sum(np.abs(np.roll(characteristic, 1) - characteristic))
            history.append((float(tv), float(np.min(characteristic)), float(np.max(characteristic))))

        native, schedule = solve(library, 0, initial, observe)
        projected, _ = solve(library, 1, initial)
        diff = metrics(initial, native, exact)
        require(float(np.max(np.abs(native - projected))) < 3e-13, "Matched axis methods disagree")
        require(diff["component_l1"][2] < 0.025, "Axis phase or amplitude error is too large")
        require(len(history) == schedule["steps"] + 1, "Missing axis TV history")
        increase = max(float(np.max(np.diff([entry[0] for entry in history]))), 0.0)
        lower, upper = min(entry[1] for entry in history), max(entry[2] for entry in history)
        require(increase < 1e-12, "Axis scalar characteristic TV increased")
        require(lower >= history[0][1] - 2e-13 and upper <= history[0][2] + 2e-13,
                "Axis scalar characteristic left its initial range")
        rows.append({"modes": [mx, my], **schedule, **diff, "largest_tv_increase": increase,
                     "observed_characteristic_range": [lower, upper]})
    return rows


def mixed_check(library):
    n = 64
    waves = [("tm", 2, 2, 1.0, 0.0), ("te", -1, 3, 0.7, 0.37)]
    initial, exact = field(n, 0.0, waves), field(n, TIME, waves)
    native, schedule = solve(library, 0, initial)
    projected, _ = solve(library, 1, initial)
    agreement = float(np.max(np.abs(native - projected)))
    require(agreement < 3e-13, "Matched TE/TM methods disagree")
    diff = metrics(initial, native, exact)
    require(max(diff["component_l1"]) < 0.04, "Mixed polarization accuracy gate failed")
    require(float(np.min(np.max(np.abs(native), axis=(0, 1)))) > 0.1,
            "Mixed test did not excite all six fields")
    require(diff["max_component_mean_drift"] < 3e-14, "Mixed component sums drifted")
    return {"matched_linf": agreement, **schedule, **diff}


def timed(library, pairs):
    n = 100
    wave = [("tm", 2, 2, 1.0, 0.0)]
    initial = field(n, 0.0, wave)
    digest = hashlib.sha256(initial.tobytes()).hexdigest()
    warm_input = field(n, 0.0, [("tm", 2, 2, 1.0, 0.47)])
    expected, _ = solve(library, 0, initial)
    out = np.empty_like(initial)
    generator = random.Random(324890)
    results = {}
    for mode, condition in enumerate(("fresh", "reused")):
        def run(provider):
            out.fill(np.nan)
            elapsed = ct.c_uint64()
            rc = library.mx2_timed_solve(provider, mode, n, TIME, CFL, address(initial),
                                        address(warm_input), address(out), ct.byref(elapsed))
            require(rc == 0 and elapsed.value > 0, "Maxwell timer failed")
            require(np.isfinite(out).all() and np.max(np.abs(out - expected)) < 3e-13,
                    "Timed Maxwell output failed the matched gate")
            require(hashlib.sha256(initial.tobytes()).hexdigest() == digest, "Input bytes changed")
            return elapsed.value

        run(0)
        run(1)
        order = [False] * (pairs // 2) + [True] * (pairs - pairs // 2)
        generator.shuffle(order)
        trials = []
        for swapped in order:
            first, second = (1, 0) if swapped else (0, 1)
            first_ns, second_ns = run(first), run(second)
            ck_ns, projected_ns = (second_ns, first_ns) if swapped else (first_ns, second_ns)
            trials.append({"first": NAMES[first], "ck_ns": ck_ns, "projected_ns": projected_ns,
                           "ratio": projected_ns / ck_ns})
        results[condition] = {
            "raw": trials,
            "ck_median_ns": statistics.median(t["ck_ns"] for t in trials),
            "projected_median_ns": statistics.median(t["projected_ns"] for t in trials),
            "paired_median_ratio": statistics.median(t["ratio"] for t in trials),
            "paired_ratio_range": [min(t["ratio"] for t in trials), max(t["ratio"] for t in trials)],
            "paired_median_ratio_by_first": {
                name: statistics.median(t["ratio"] for t in trials if t["first"] == name)
                for name in NAMES[:2]
            },
        }
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--pairs", type=int, default=12)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.pairs < 2 or args.pairs % 2:
        parser.error("--pairs must be even and at least two")
    compiler = os.environ.get("CC", "clang")
    processor = (subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"],
                                          text=True).strip()
                 if sys.platform == "darwin" else platform.processor())
    with tempfile.TemporaryDirectory(prefix="ck-maxwell-") as directory:
        library = build(Path(directory), args.source_dir, compiler)
        configure(library)
        diagonal, order = diagonal_checks(library)
        oblique, div_order = oblique_divergence_checks(library)
        result = {
            "machine": platform.platform(),
            "processor": processor,
            "numpy_version": np.__version__,
            "compiler": subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
            "flags": list(FLAGS) + ["one translation unit"],
            "source_revision": REV,
            "source_sha256": SOURCE_SHA,
            "source_hashes": {str(path.relative_to(REPO)): hashlib.sha256(path.read_bytes()).hexdigest()
                              for path in (*(REPO / "solver").glob("mx2*"),
                                           HERE / "adapter.c", HERE / "timer.c", Path(__file__).resolve())},
            "final_time": TIME,
            "cfl_limit": CFL,
            "diagonal": diagonal,
            "diagonal_ez_l1_order": order,
            "oblique": oblique,
            "oblique_div_b_l1_order": div_order,
            "axis": axis_checks(library),
            "mixed_polarization": mixed_check(library),
        }
        print("Diagonal Ez L1 orders:", ", ".join(f"{value:.4f}" for value in order))
        print("Oblique divB L1 orders:", ", ".join(f"{value:.4f}" for value in div_order))
        print("Maxwell analytic, component equivalence, TV and invariant checks passed.")
        if not args.check_only:
            result["timing"] = timed(library, args.pairs)
            for condition, record in result["timing"].items():
                print(f"{condition}: matched paired ratio {record['paired_median_ratio']:.4f}")
        if args.output is not None:
            args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n",
                                   encoding="utf-8")


if __name__ == "__main__":
    main()
