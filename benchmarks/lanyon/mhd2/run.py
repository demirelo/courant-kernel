"""Advance and check the periodic Orszag–Tang MHD vortex."""

import argparse
import ctypes as ct
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
FLAGS = ("-std=c11", "-O3", "-flto", "-fno-fast-math", "-ffp-contract=off",
         "-Wall", "-Wextra", "-Wpedantic", "-Werror")
GRIDS = (128, 256, 512, 1024)
PLOT_GRID = 256
GAMMA = 5.0 / 3.0
CH = 3.0
FINAL = 0.5
RHO, MX, MY, MZ, BX, BY, BZ, ENERGY, PSI = range(9)
HALF_TURN = np.array([1, -1, -1, 1, -1, -1, 1, 1, 1])


class Config(ct.Structure):
    _fields_ = [("n", ct.c_size_t), ("workers", ct.c_size_t), ("final_time", ct.c_double)]


class Report(ct.Structure):
    _fields_ = [("steps", ct.c_size_t), ("retries", ct.c_size_t), ("flattened", ct.c_size_t),
                ("workers", ct.c_size_t), ("min_density", ct.c_double),
                ("min_pressure", ct.c_double), ("max_stage_cfl", ct.c_double)]


PTR = ct.c_void_p
OBSERVER = ct.CFUNCTYPE(None, ct.c_size_t, ct.c_double, PTR, ct.c_size_t, PTR)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def native(folder):
    compiler = os.environ.get("CC", "clang")
    link = ("-dynamiclib",) if sys.platform == "darwin" else ("-shared", "-fPIC")
    lib = folder / "mhd2_shared"
    subprocess.run([compiler, *FLAGS, *link, str(ROOT / "solver/mhd2.c"), "-lm", "-o", str(lib)],
                   check=True)
    return configure(ct.CDLL(str(lib)))


def configure(library):
    library.ck_mhd2_solve.argtypes = [ct.POINTER(Config), PTR, PTR, ct.POINTER(Report)]
    library.ck_mhd2_solve.restype = ct.c_int
    library.ck_mhd2_solve_observed.argtypes = [ct.POINTER(Config), PTR, PTR, ct.POINTER(Report),
                                              OBSERVER, PTR]
    library.ck_mhd2_solve_observed.restype = ct.c_int
    return library


def initial_state(n, reflected=False):
    x = (np.arange(n // 2 if reflected else n) + 0.5) / n

    def mirrored(a, center, sign):
        if not reflected:
            return a
        midpoint = [center] if n % 2 else []
        return np.concatenate((a, midpoint, sign * a[::-1]))

    def mean_sin(k):
        return mirrored(np.sin(2.0 * math.pi * k * x) * np.sinc(k / n), 0.0, -1.0)

    def mean_sin_squared(k):
        average = 0.5 * (1.0 - np.cos(4.0 * math.pi * k * x) * np.sinc(2 * k / n))
        return mirrored(average, 0.5 * (1.0 - np.sinc(2 * k / n)), 1.0)

    state = np.zeros((n, n, 9), dtype=np.float64)
    rho = 25.0 / (36.0 * math.pi)
    p = 5.0 / (12.0 * math.pi)
    b = 1.0 / math.sqrt(4.0 * math.pi)
    state[:, :, RHO] = rho
    state[:, :, MX] = -rho * mean_sin(1)[:, None]
    state[:, :, MY] = rho * mean_sin(1)[None, :]
    state[:, :, BX] = -b * mean_sin(1)[:, None]
    state[:, :, BY] = b * mean_sin(2)[None, :]
    state[:, :, ENERGY] = (p / (GAMMA - 1.0) +
                            0.5 * rho * (mean_sin_squared(1)[:, None] + mean_sin_squared(1)[None, :]) +
                            0.5 * b * b * (mean_sin_squared(1)[:, None] + mean_sin_squared(2)[None, :]))
    return state


def averaged_to(q, n):
    size = q.shape[0]
    require(size % n == 0, "Restriction needs an integer mesh ratio")
    block = size // n
    return np.mean(q.reshape(n, block, n, block, q.shape[2]), axis=(1, 3))


def energy_parts(state):
    kinetic = 0.5 * np.sum(state[:, :, MX:MZ + 1] ** 2, axis=2) / state[:, :, RHO]
    magnetic = 0.5 * np.sum(state[:, :, BX:BZ + 1] ** 2, axis=2)
    return kinetic, magnetic, state[:, :, ENERGY] - kinetic - magnetic


def pressure(state):
    return (GAMMA - 1.0) * energy_parts(state)[2]


def centered_div(bx, by):
    n = bx.shape[0]
    return (np.roll(bx, -1, axis=1) - np.roll(bx, 1, axis=1) +
            np.roll(by, -1, axis=0) - np.roll(by, 1, axis=0)) * (n / 2.0)


def calculate(initial, out, report, seconds, previous):
    n = initial.shape[0]
    qmean = np.mean(initial, axis=(0, 1))
    pmean = np.mean(out, axis=(0, 1))
    bdiv = centered_div(out[:, :, BX], out[:, :, BY])
    mean_abs_div = float(np.mean(np.abs(bdiv)))
    mean_field = float(np.mean(np.linalg.norm(out[:, :, BX:BZ + 1], axis=2)))
    symmetry = np.max(np.abs(out - out[::-1, ::-1, :] * HALF_TURN), axis=(0, 1))
    p = pressure(out)
    psi = out[:, :, PSI]
    prev_time, prev = previous
    dt = FINAL - prev_time
    require(dt > 0.0, "Missing GLM penultimate state")
    residual = ((psi - prev[:, :, 2]) / dt +
                0.5 * CH ** 2 * (bdiv + centered_div(prev[:, :, 0], prev[:, :, 1])))
    values = {name: getattr(report, name) for name, _type in report._fields_}
    slice_positions = (0.3125, 0.4277)
    lines = {}
    for y in slice_positions:
        center_index = y * n - 0.5
        low = math.floor(center_index)
        frac = center_index - low
        lines[str(y)] = ((1.0 - frac) * p[low % n] + frac * p[(low + 1) % n]).tolist()
    values.update(n=n, solver_seconds=seconds, conserved_initial=qmean.tolist(),
                  conserved_final=pmean.tolist(), conserved_abs_drift=np.abs(pmean - qmean).tolist(),
                  symmetry_by_component=symmetry.tolist(), pressure_min=float(p.min()),
                  pressure_max=float(p.max()), density_max=float(out[:, :, RHO].max()),
                  energy_initial=[float(np.mean(x)) for x in energy_parts(initial)],
                  energy_final=[float(np.mean(x)) for x in energy_parts(out)],
                  centered_div_b_l1=mean_abs_div, centered_div_b_linf=float(np.max(np.abs(bdiv))),
                  normalized_div_b=mean_abs_div / (n * mean_field),
                  psi_l1=float(np.mean(np.abs(psi))), psi_linf=float(np.max(np.abs(psi))),
                  glm_last_dt=dt, glm_centered_residual_l1=float(np.mean(np.abs(residual))),
                  glm_centered_residual_linf=float(np.max(np.abs(residual))), pressure_slices=lines)
    values["gate_failures"] = [name for less, name in (
        (values["min_density"] > 0.0 and values["min_pressure"] > 0.0, "stage positivity"),
        (max(values["conserved_abs_drift"]) <= 1e-9, "conserved integral"),
        (max(values["symmetry_by_component"]) <= 1e-7, "half-turn symmetry"),
        (n != 1024 or values["normalized_div_b"] < 0.1, "normalized divergence at 1024²"),
    ) if not less]
    return values


def solve(library, q, workers, observer_frames=False):
    n = q.shape[0]
    out = np.empty_like(q)
    info = Report()
    schedule = Config(n, workers, FINAL)
    frames, glm, exceptions = [], [], []
    targets = iter(np.linspace(0.0, FINAL, 31))
    target = next(targets, math.inf)
    glm_begin = FINAL - max(0.002, 0.35 / (2.0 * n * CH))

    @OBSERVER
    def observe(step, current_time, ptr, cells, _):
        nonlocal target
        try:
            if current_time >= glm_begin or (observer_frames and current_time >= target):
                array = np.ctypeslib.as_array((ct.c_double * (cells * 9)).from_address(ptr))
                state = array.reshape(n, n, 9)
                if current_time < FINAL and current_time >= glm_begin:
                    glm[:] = [(current_time, np.ascontiguousarray(state[:, :, (BX, BY, PSI)]))]
                if observer_frames and current_time >= target:
                    grid = min(PLOT_GRID, n)
                    small = averaged_to(state, grid)
                    frames.append((current_time, small[:, :, RHO].copy(), pressure(small)))
                    while current_time >= target:
                        target = next(targets, math.inf)
            if step != 0 and step % 1000 == 0:
                print(f"{n}²: {step} accepted steps, t={current_time:.6f}", flush=True)
        except Exception as error:
            exceptions.append(error)

    started = time.perf_counter()
    status = library.ck_mhd2_solve_observed(ct.byref(schedule), PTR(q.ctypes.data), PTR(out.ctypes.data),
                                           ct.byref(info), observe, None)
    seconds = time.perf_counter() - started
    if exceptions:
        raise exceptions[0]
    require(status == 0, f"MHD2 n={n} failed with status {status}")
    require(np.isfinite(out).all(), "Nonfinite Orszag–Tang output")
    return out, info, seconds, glm[0], frames


def save_run(library, n, workers, work, movie, reflected):
    print(f"Starting {n}², partitions={workers}", flush=True)
    q = initial_state(n, reflected)
    out, report, seconds, glm, frames = solve(library, q, workers, movie)
    result = calculate(q, out, report, seconds, glm)
    result["initial_averages"] = "reflected_half_samples" if reflected else "direct_cell_centers"
    result["initial_half_turn_max"] = float(np.max(np.abs(q - q[::-1, ::-1, :] * HALF_TURN)))
    source = ROOT / "solver"
    result["source_hashes"] = {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                               for p in sorted(source.glob("mhd2*")) if p.suffix in (".c", ".h")}
    np.save(work / f"state-{n}.npy", out)
    if frames:
        times, density, thermal = zip(*frames)
        np.savez(work / f"frames-{n}.npz", times=times, density=density, pressure=thermal)
    (work / f"case-{n}.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n",
                                           encoding="utf-8")
    print(f"{n}²: {report.steps} steps, {seconds:.1f}s, divB {result['normalized_div_b']:.4g}, "
          f"failed gates: {result['gate_failures']}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--grids", type=int, nargs="+", default=GRIDS)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--frames", type=int, nargs="*", default=[1024])
    parser.add_argument("--reflected-averages", action="store_true")
    options = parser.parse_args()
    options.work.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="ck-mhd2-") as folder:
        library = native(Path(folder))
        for n in options.grids:
            require(n >= 3, "Orszag–Tang needs at least three cells per side")
            save_run(library, n, options.workers, options.work, n in options.frames,
                     options.reflected_averages)


if __name__ == "__main__":
    main()
