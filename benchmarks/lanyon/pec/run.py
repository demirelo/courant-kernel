"""Check the eight-field PEC cavity and optionally run paired timing trials."""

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

from reference import gaussian, gaussian_modal, mixed_modes


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
REVISION = "801558f7f5e5f47398f9be0b6365c0193dcb2691"
SOURCE = "hyperbolic_maxwell_2d.c"
URL = f"https://raw.githubusercontent.com/lanyonai/MaxwellEquations/{REVISION}/implementations/{SOURCE}"
SHA256 = "c530c78059e3d5dc73d10634a30adf9a2502b63ab4c634cd52c3f7ea4fe6ffb3"
CFL = 0.4
TIMES = (0.4, 1.5)
GRIDS = (50, 100, 200)
FLAGS = ("-std=c11", "-O3", "-ffp-contract=off", "-fno-fast-math",
         "-Wall", "-Wextra", "-Wpedantic", "-Werror")
CONSTRUCTORS = ("ck_pec_plan_create", "pec_upstream_plan_create")
SIZE, PTR, DOUBLE = ct.c_size_t, ct.c_void_p, ct.c_double
OBSERVER = ct.CFUNCTYPE(None, SIZE, PTR, SIZE, PTR)
INACTIVE = (0, 1, 5, 6)
MATCH_MAX = 3e-13


class Info(ct.Structure):
    _fields_ = [("n", SIZE), ("steps", SIZE), ("dt", DOUBLE), ("cfl", DOUBLE)]


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def pointer(array):
    return PTR(array.ctypes.data)


def build(folder, source_dir, compiler):
    pinned = folder / SOURCE
    if source_dir is None:
        with urllib.request.urlopen(URL, timeout=25) as response:
            pinned.write_bytes(response.read())
    else:
        pinned.write_bytes((source_dir / SOURCE).read_bytes())
    require(digest(pinned.read_bytes()) == SHA256, "Incorrect pinned PHM C digest")
    sources = (HERE / "timer.c", ROOT / "solver/pec.c", HERE / "adapter.c", HERE / "probe.c")
    unity = folder / "pec_unity.c"
    unity.write_text("".join(f'#include "{path}"\n' for path in sources), encoding="utf-8")
    library = folder / "pec_shared"
    link_flags = ("-dynamiclib",) if sys.platform == "darwin" else ("-shared", "-fPIC")
    subprocess.run([compiler, *FLAGS, *link_flags, "-I", str(folder), str(unity), "-lm",
                    "-o", str(library)], check=True)
    return ct.CDLL(str(library))


def configure(library):
    for name in CONSTRUCTORS:
        function = getattr(library, name)
        function.argtypes = [SIZE, DOUBLE, DOUBLE, ct.POINTER(PTR)]
        function.restype = ct.c_int
    library.ck_pec_plan_info.argtypes = [PTR]
    library.ck_pec_plan_info.restype = Info
    library.ck_pec_plan_destroy.argtypes = [PTR]
    library.ck_pec_plan_destroy.restype = None
    library.ck_pec_solve.argtypes = [PTR, PTR, PTR]
    library.ck_pec_solve.restype = ct.c_int
    library.ck_pec_solve_observed.argtypes = [PTR, PTR, PTR, OBSERVER, PTR]
    library.ck_pec_solve_observed.restype = ct.c_int
    library.pec_pinned_probe.argtypes = []
    library.pec_pinned_probe.restype = DOUBLE
    library.pec_timed.argtypes = [ct.c_int, ct.c_int, SIZE, DOUBLE, DOUBLE,
                                  PTR, PTR, PTR, ct.POINTER(ct.c_uint64)]
    library.pec_timed.restype = ct.c_int


def energy(state):
    return float(2.0 * np.mean(np.sum(state * state, axis=2)))


def solve(library, initial, time, upstream=False, observe=False):
    n = initial.shape[0]
    out = np.empty_like(initial)
    plan = PTR()
    constructor = getattr(library, CONSTRUCTORS[upstream])
    require(constructor(n, time, CFL, ct.byref(plan)) == 0, "PEC plan creation failed")
    history = []
    try:
        info = library.ck_pec_plan_info(plan)
        require(info.n == n and info.cfl <= CFL, "PEC CFL schedule failed")
        if observe:
            @OBSERVER
            def callback(_step, data, cells, _):
                raw = (DOUBLE * (cells * 8)).from_address(data)
                history.append(energy(np.ctypeslib.as_array(raw).reshape(n, n, 8)))

            status = library.ck_pec_solve_observed(plan, pointer(initial), pointer(out), callback, None)
        else:
            status = library.ck_pec_solve(plan, pointer(initial), pointer(out))
        require(status == 0 and np.isfinite(out).all(), "PEC solve failed")
        schedule = {"steps": info.steps, "dt": info.dt, "cfl": info.cfl}
        if observe:
            require(len(history) == info.steps + 1, "Missing completed PEC energy steps")
            largest = max(0.0, float(np.max(np.diff(history)))) / history[0]
            require(largest < 5e-13, f"PEC step energy increased at n={n}, t={time}: {largest}")
            schedule.update(initial_energy=history[0], final_energy=history[-1],
                            relative_energy_loss=(history[0] - history[-1]) / history[0],
                            maximum_relative_energy_increase=largest)
        return out, schedule
    finally:
        library.ck_pec_plan_destroy(plan)


def max_abs(values):
    return float(np.max(np.abs(values)))


def l1(values):
    return float(np.mean(np.abs(values)))


def derivative(field, axis, wall_parity):
    q = np.swapaxes(field, axis, 0)
    before = np.concatenate([wall_parity * q[0:1], q[:-1]])
    after = np.concatenate([q[1:], wall_parity * q[-1:]])
    return np.swapaxes((after - before) * (field.shape[0] / 4.0), axis, 0)


def divergence(field, x, y, wall_parity):
    return derivative(field[:, :, x], 1, wall_parity) + derivative(field[:, :, y], 0, wall_parity)


def symmetry(state):
    reflect_x = np.array([-1, 1, 1, 1, -1, -1, 1, -1])
    reflect_y = np.array([1, -1, 1, -1, 1, -1, 1, -1])
    diagonal_sign = np.array([1, 1, 1, -1, -1, -1, 1, -1])
    diagonal_order = (1, 0, 2, 4, 3, 5, 6, 7)
    reflected = state.transpose(1, 0, 2)[:, :, diagonal_order] * diagonal_sign
    return max(max_abs(state - state[:, ::-1] * reflect_x),
               max_abs(state - state[::-1, :] * reflect_y), max_abs(state - reflected))


def gaussian_checks(library, failures):
    results = []
    snapshots = []
    for time in TIMES:
        rows = []
        for n in GRIDS:
            initial = gaussian(n)
            exact = gaussian_modal(n, time, 160)
            initial_gap = max_abs(initial - gaussian_modal(n, 0.0, 160))
            modes_gap = max_abs(exact - gaussian_modal(n, time, 96))
            require(initial_gap < 2e-11 and modes_gap < 2e-12,
                    f"PEC reference convergence failed at n={n}, t={time}: {initial_gap}, {modes_gap}")
            native, result = solve(library, initial, time, observe=True)
            upstream, _ = solve(library, initial, time, upstream=True)
            matched = max_abs(native - upstream)
            require(matched < MATCH_MAX, f"PEC providers disagree at n={n}, t={time}: {matched}")
            inactive = max_abs(native[:, :, INACTIVE])
            require(inactive == 0.0, "Gaussian activated an inactive PHM field")
            sym_error = symmetry(native)
            require(sym_error < 1e-12, f"Gaussian PEC symmetry failed: {sym_error}")
            diff = native - exact
            bdiv = divergence(native, 3, 4, -1)
            exact_bdiv = divergence(exact, 3, 4, -1)
            ez_l1 = l1(diff[:, :, 2])
            row = {"n": n, "matched_max": matched, "ez_l1": ez_l1,
                   "component_l1": np.mean(np.abs(diff), axis=(0, 1)).tolist(),
                   "component_linf": np.max(np.abs(diff), axis=(0, 1)).tolist(),
                   "inactive_max": inactive, "symmetry_max": sym_error,
                   "electric_div_l1": l1(divergence(native, 0, 1, 1)),
                   "magnetic_div_l1": l1(bdiv), "magnetic_div_linf": max_abs(bdiv),
                   "magnetic_div_error_l1": l1(bdiv - exact_bdiv),
                   "psi_l1": l1(native[:, :, 7]), "psi_linf": max_abs(native[:, :, 7]),
                   "modal_initial_max": initial_gap, "modal_refine_max": modes_gap, **result}
            if time == TIMES[-1]:
                wrong = gaussian_modal(n, time, 160, even_wall=True)
                even_wall_gap = l1(native[:, :, 2] - wrong[:, :, 2])
                row["even_wall_ez_l1"] = even_wall_gap
                row["even_wall_error_ratio"] = even_wall_gap / ez_l1
                if n >= 100:
                    require(even_wall_gap >= 4.0 * ez_l1, "PEC failed the even-wall negative control")
            if n == 100:
                row["lineout"] = {"row": n // 2, "ez": native[n // 2, :, 2].tolist(),
                                  "exact_ez": exact[n // 2, :, 2].tolist()}
                snapshots.append((time, native[:, :, 2].copy(), exact[:, :, 2].copy()))
            rows.append(row)
            print(f"t={time}, n={n}: Ez L1 {ez_l1:.5g}, psi L1 {row['psi_l1']:.5g}", flush=True)
        for key in ("psi_l1", "magnetic_div_l1"):
            require(all(a[key] > b[key] for a, b in zip(rows, rows[1:])),
                    f"{key} did not decrease under refinement at t={time}")
        orders = [math.log2(a["ez_l1"] / b["ez_l1"]) for a, b in zip(rows, rows[1:])]
        if min(orders) <= 1.5:
            failures.append(f"PEC Ez convergence gate at t={time} requires both orders above 1.5; "
                            f"measured {orders}")
        results.append({"time": time, "ez_l1_orders": orders, "grids": rows})
    return results, snapshots


def mixed_check(library):
    n, time = 64, 0.47
    initial, reference = mixed_modes(n, 0.0), mixed_modes(n, time)
    native, schedule = solve(library, initial, time, observe=True)
    upstream, _ = solve(library, initial, time, upstream=True)
    matched = max_abs(native - upstream)
    error = np.mean(np.abs(native - reference), axis=(0, 1))
    l1_div_initial = [l1(divergence(initial, 0, 1, 1)), l1(divergence(initial, 3, 4, -1))]
    l1_div_final = [l1(divergence(native, 0, 1, 1)), l1(divergence(native, 3, 4, -1))]
    div_error = [l1(divergence(native, a, b, p) - divergence(reference, a, b, p))
                 for a, b, p in ((0, 1, 1), (3, 4, -1))]
    require(matched < MATCH_MAX, "Eight-field PEC providers disagree")
    require(float(np.min(np.max(np.abs(native), axis=(0, 1)))) > 0.03,
            "Manufactured modes failed to activate all eight fields")
    require(min(*l1_div_initial, *l1_div_final) > 0.1,
            "Manufactured case failed to excite both divergence waves")
    require(float(np.max(error)) < 0.02 and max(div_error) < 0.07,
            f"Manufactured PHM error gate failed: {error}, {div_error}")
    return {"n": n, "time": time, "matched_max": matched, "component_l1": error.tolist(),
            "initial_div_l1": l1_div_initial, "final_div_l1": l1_div_final,
            "div_error_l1": div_error, **schedule}


def fine_post_reflection(library, coarse):
    n, time = 400, TIMES[-1]
    native, schedule = solve(library, gaussian(n), time)
    exact = gaussian_modal(n, time, 160)
    modal_gap = max_abs(exact - gaussian_modal(n, time, 96))
    require(modal_gap < 2e-12, f"Separate 400-cell PEC reference failed: {modal_gap}")
    ez_l1 = l1(native[:, :, 2] - exact[:, :, 2])
    return {"n": n, "time": time, "ez_l1": ez_l1, "modal_refine_max": modal_gap,
            "ez_l1_order_from_n200": math.log2(coarse / ez_l1), **schedule}


def timings(library, pairs):
    n, time = 100, TIMES[-1]
    initial = gaussian(n)
    warm = mixed_modes(n, 0.0)
    expected, _ = solve(library, initial, time)
    original = digest(initial.tobytes()), digest(warm.tobytes())
    out = np.empty_like(initial)
    generator = random.Random(85190)
    names = ("ck", "lanyon_characteristic_adapter")
    records = {}
    for mode, condition in enumerate(("fresh", "reused")):
        def run(provider):
            out.fill(np.nan)
            elapsed = ct.c_uint64()
            status = library.pec_timed(provider, mode, n, time, CFL, pointer(initial),
                                       pointer(warm), pointer(out), ct.byref(elapsed))
            require(status == 0 and elapsed.value > 0, "PEC timing call failed")
            require(np.isfinite(out).all() and max_abs(out - expected) < MATCH_MAX,
                    "Timed PEC output failed the matched gate")
            require((digest(initial.tobytes()), digest(warm.tobytes())) == original,
                    "PEC timer changed input bytes")
            return elapsed.value

        run(0)
        run(1)
        order = [0] * (pairs // 2) + [1] * (pairs // 2)
        generator.shuffle(order)
        raw = []
        for first in order:
            values = [0, 0]
            values[first] = run(first)
            values[1 - first] = run(1 - first)
            raw.append({"first": names[first], "ck_ns": values[0], "lanyon_ns": values[1],
                        "ratio": values[1] / values[0]})
        records[condition] = {"raw": raw, "ck_median_ns": statistics.median(r["ck_ns"] for r in raw),
                              "lanyon_median_ns": statistics.median(r["lanyon_ns"] for r in raw),
                              "paired_median_ratio": statistics.median(r["ratio"] for r in raw),
                              "paired_ratio_range": [min(r["ratio"] for r in raw),
                                                     max(r["ratio"] for r in raw)]}
    return {"n": n, "time": time, "initial_sha256": original[0], "warm_sha256": original[1], **records}


def draw(path, snapshots):
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 3, layout="constrained", figsize=(10, 6.2))
    pulse_scale = max(max_abs(actual) for _, actual, _ in snapshots)
    error_scale = max(max_abs(actual - exact) for _, actual, exact in snapshots)
    for line, (time, actual, exact) in zip(axes, snapshots):
        for ax, data, title, scale in zip(line, (actual, exact, actual - exact),
                                          ("Courant Kernel", "Cavity modal solution", "Difference"),
                                          (pulse_scale, pulse_scale, error_scale)):
            plot = ax.imshow(data, origin="lower", extent=(-1, 1, -1, 1), cmap="RdBu_r",
                             vmin=-scale, vmax=scale)
            ax.set(title=f"{title}, t={time}", xlabel="x", ylabel="y")
            fig.colorbar(plot, ax=ax, shrink=0.8)
    fig.suptitle("Out-of-plane electric field in the conducting cavity (100² cells)")
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--plot", type=Path)
    parser.add_argument("--fine-post", action="store_true")
    parser.add_argument("--timings", action="store_true")
    parser.add_argument("--pairs", type=int, default=12)
    args = parser.parse_args()
    if args.pairs < 2 or args.pairs % 2:
        parser.error("--pairs must be even and at least two")
    compiler = os.environ.get("CC", "clang")
    with tempfile.TemporaryDirectory(prefix="ck-pec-") as folder:
        library = build(Path(folder), args.source_dir, compiler)
        configure(library)
        probe = library.pec_pinned_probe()
        require(probe < 1e-13, f"Pinned PHM component probe failed: {probe}")
        failures = []
        checked, snapshots = gaussian_checks(library, failures)
        paths = sorted([*(ROOT / "solver").glob("pec*"), *(HERE.glob("*.c")),
                        HERE / "reference.py", Path(__file__).resolve()])
        report = {
            "platform": platform.platform(), "numpy": np.__version__,
            "cpu": (subprocess.check_output(["sysctl", "-n", "machdep.cpu.brand_string"],
                                             text=True).strip() if sys.platform == "darwin"
                    else platform.processor()),
            "compiler": subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
            "flags": [*FLAGS, "one translation unit"], "source_revision": REVISION,
            "source_sha256": SHA256, "cfl_limit": CFL, "component_probe_max": probe,
            "source_hashes": {str(path.relative_to(ROOT)): digest(path.read_bytes()) for path in paths},
            "gaussian": checked, "mixed": mixed_check(library), "gate_failures": failures,
        }
        if args.fine_post:
            report["additional_ck_only_post_reflection"] = fine_post_reflection(
                library, checked[-1]["grids"][-1]["ez_l1"])
        if args.timings and not failures:
            report["timings"] = timings(library, args.pairs)
        if args.output is not None:
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        if args.plot is not None:
            draw(args.plot, snapshots)
        if failures:
            for failure in failures:
                print(failure, file=sys.stderr)
            raise SystemExit(1)
        print("PEC wall, modal, energy, cleaning and matched component checks passed.")


if __name__ == "__main__":
    main()
