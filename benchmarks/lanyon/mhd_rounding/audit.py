"""Audit saved Orszag–Tang fields and decisions without invoking the solver."""

import argparse
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path
from random import Random
import re
import struct
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
GRIDS = (128, 256, 512, 1024)
SEEDS = (2026121503, 2026121504)
FINAL_TIME = 0.5
WORKERS = 8
HALF_TURN_LIMIT = 1e-7
INTEGRAL_LIMIT = 1e-9
DIVERGENCE_LIMIT = 0.1
CLEANING_SPEED = 3.0
RHO, MX, MY, MZ, BX, BY, BZ, ENERGY, PSI = range(9)
PARITY = np.array([1., -1., -1., 1., -1., -1., 1., 1., 1.])
# The independent 85-digit replay uses these first 110 decimal digits of pi.
PI = Decimal("3.14159265358979323846264338327950288419716939937510582097494459230781640628620899862803482534211706798214808651328")
SHA = re.compile(r"[0-9a-f]{64}")
STATUS_NAMES = ("ok", "invalid", "allocation_failed", "inadmissible", "nonfinite", "step_failed", "limit")
COMPONENTS = ("rho", "mx", "my", "mz", "Bx", "By", "Bz", "E", "psi")
PRIOR = "benchmarks/lanyon/mhd2/results.json"
PRIOR_SHA256 = "bfffa5394e3844afe0a27bab49225902e051ab7245cba3b7c73c37932e8a1b46"
BUILD_SOURCES = {
    "solver/mhd2.c", "solver/mhd2.h", "solver/mhd2_flux.h", PRIOR,
    "benchmarks/lanyon/mhd_rounding/initial.py", "benchmarks/lanyon/mhd_rounding/study.py",
    "benchmarks/lanyon/mhd2/run.py", "docs/MHD-ROUNDING-PRD.md", "docs/MHD-PRD.md",
}
AUDIT_ERRORS = (OSError, ValueError, TypeError, AttributeError, KeyError, OverflowError, IndexError, EOFError)


class Contradiction(ValueError):
    def __init__(self, message, **observed):
        super().__init__(message)
        self.observed = observed
        self.case_path = None


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def array_digest(a):
    return hashlib.sha256(memoryview(a).cast("B")).hexdigest()


def load_array(path, shape, *, finite=True):
    a = np.load(path, mmap_mode="r", allow_pickle=False)
    require(a.shape == shape and a.dtype == np.dtype(np.float64) and a.flags.c_contiguous,
            f"Wrong array shape, type or layout in {path.name}")
    require(a.offset + a.nbytes == path.stat().st_size, f"Trailing bytes in {path.name}")
    require(not finite or np.isfinite(a).all(), f"Nonfinite raw field in {path.name}")
    return a


def trig_turns(k, n):
    """Return sine and cosine at the exact rational turn k/n by Taylor series."""
    phase = k % n
    if phase == 0:
        return Decimal(0), Decimal(1)
    if 2 * phase == n:
        return Decimal(0), Decimal(-1)
    if 4 * phase == n:
        return Decimal(1), Decimal(0)
    if 4 * phase == 3 * n:
        return Decimal(-1), Decimal(0)
    phase = phase - n if 2 * phase > n else phase
    z = (2 * PI * phase) / n
    minus_z2 = -z * z
    s = s_term = z
    c = c_term = Decimal(1)
    # At |z| <= pi both next terms have magnitude less than 10^-130.
    for j in range(1, 66):
        s_term *= minus_z2 / ((2 * j) * (2 * j + 1))
        c_term *= minus_z2 / ((2 * j - 1) * (2 * j))
        s += s_term
        c += c_term
    return s, c


def factors(n, frequency):
    """Integrate sin and sin squared at both separate endpoints of each cell."""
    cosines = [trig_turns(frequency * i, n)[1] for i in range(n + 1)]
    doubled_sines = [trig_turns(2 * frequency * i, n)[0] for i in range(n + 1)]
    waves = [Decimal(n) * (low - high) / (2 * PI * frequency)
             for low, high in zip(cosines[:-1], cosines[1:])]
    squares = [Decimal("0.5") - (high - low) * n / (8 * PI * frequency)
               for low, high in zip(doubled_sines[:-1], doubled_sines[1:])]
    return waves, squares


def analytic_initial(n):
    """Compute a binary64 comparison by independent high-precision antiderivatives."""
    with localcontext() as context:
        context.prec = 85
        rho = Decimal(25) / (36 * PI)
        inv_four_pi = Decimal(1) / (4 * PI)
        b = inv_four_pi.sqrt()
        thermal = Decimal(5) / (8 * PI)
        wave1, square1 = factors(n, 1)
        wave2, square2 = factors(n, 2)
        # A cell's energy is the sum of two independently evaluated axis terms.
        energy_y = [(rho + inv_four_pi) * s / 2 for s in square1]
        energy_x = [thermal + (rho * s + inv_four_pi * t) / 2
                    for s, t in zip(square1, square2, strict=True)]
        out = np.zeros((n, n, 9), dtype=np.float64)
        out[..., RHO] = float(rho)
        out[..., MX] = np.array([float(-rho * x) for x in wave1])[:, None]
        out[..., MY] = [float(rho * x) for x in wave1]
        out[..., BX] = np.array([float(-b * x) for x in wave1])[:, None]
        out[..., BY] = [float(b * x) for x in wave2]
        out[..., ENERGY] = np.fromiter((float(y + x) for y in energy_y for x in energy_x),
                                      dtype=np.float64, count=n * n).reshape(n, n)
    # Exact analytic zeros round to +0, including near the periodic seam.
    out[out == 0.0] = 0.0
    return out


def bits_equal(a, b):
    return np.array_equal(a.view(np.uint64), b.view(np.uint64))


def check_initial(a):
    """Reject a change in even one stored binary64 component."""
    expected = analytic_initial(len(a))
    changed = np.count_nonzero(a.view(np.uint64) != expected.view(np.uint64), axis=(0, 1))
    require(not np.any(changed), f"Independent analytic cell mean bits differ by component {changed.tolist()}")
    exact_global = np.zeros(9)
    with localcontext() as context:
        context.prec = 85
        exact_global[[RHO, ENERGY]] = [float(Decimal(25) / (36 * PI)), float(Decimal(79) / (72 * PI))]
    qmean = stable_integral(a)
    gap = np.abs(exact_global - qmean)
    require(np.max(gap) <= 2 * np.finfo(float).eps, "Independent global analytic means differ")
    require(max(half_turn(a)) == 0, "Independent initial field has a nonzero half-turn defect")
    return {"binary64_components_checked": int(a.size), "decimal_digits": 85,
            "analytic_integrals": exact_global.tolist(), "stable_integrals": qmean.tolist(),
            "analytic_integral_abs_gap": gap.tolist()}


def half_turn(a):
    return np.max(np.abs(a - a[::-1, ::-1, :] * PARITY), axis=(0, 1)).tolist()


def stable_integral(a):
    return np.array([math.fsum(a[..., k].flat) / (a.shape[0] * a.shape[1]) for k in range(9)])


def deltas(a, b):
    difference = np.abs(a - b)
    return {"max_abs_by_component": difference.max(axis=(0, 1)).tolist(),
            "mean_abs_by_component": difference.mean(axis=(0, 1)).tolist()}


def check_perturbation(initial, original, seed):
    n = len(initial)
    unchanged = (RHO, MX, MY, MZ, BX, BY, BZ, PSI)
    require(bits_equal(initial[..., unchanged], original[..., unchanged]),
            "Energy perturbation changed a non-energy component")
    require(np.all(original[..., ENERGY] > 0), "The bitwise ULP check needs positive reference energy")
    raw = np.random.PCG64(seed).random_raw(n * n).reshape(n, n)
    toward_positive = (raw & 1).astype(bool)
    before = original[..., ENERGY].view(np.uint64)
    expected_bits = np.where(toward_positive, before + 1, before - 1)
    require(np.array_equal(expected_bits, initial[..., ENERGY].view(np.uint64)),
            "Wrong seed, traversal order, direction or ULP count in energy perturbation")
    require(max(half_turn(initial)) > 0, "Energy perturbation left no initial half-turn defect")
    up = int(np.count_nonzero(toward_positive))
    return {"seed": seed, "one_ulp_cells": n * n, "up_cells": up, "down_cells": n * n - up,
            "non_energy_bits_identical": True, "uint64_words_sha256": array_digest(raw),
            "direction_low_bits_sha256": array_digest(toward_positive), **deltas(initial, original)}


def direct_initial(n):
    """Replay the original binary64 formulas independently on each cell center."""
    center = (np.arange(n) + 0.5) / n
    angle = 2.0 * math.pi
    wave = {k: np.sin(angle * k * center) * np.sinc(k / n) for k in (1, 2)}
    square = {k: 0.5 * (1.0 - np.cos(2 * angle * k * center) * np.sinc(2 * k / n)) for k in (1, 2)}
    rho = 25.0 / (36.0 * math.pi)
    p = 5.0 / (12.0 * math.pi)
    b = 1.0 / math.sqrt(4.0 * math.pi)
    result = np.zeros((n, n, 9))
    result[..., RHO] = rho
    result[..., MX] = -rho * wave[1][:, None]
    result[..., MY] = rho * wave[1]
    result[..., BX] = -b * wave[1][:, None]
    result[..., BY] = b * wave[2]
    result[..., ENERGY] = (p / (5.0 / 3.0 - 1.0) + 0.5 * rho * (square[1][:, None] + square[1])
                           + 0.5 * b * b * (square[1][:, None] + square[2]))
    return result


def energies(q):
    rho = q[..., RHO]
    minimum = float(rho.min())
    if minimum <= 0.0:
        raise Contradiction("Raw state has nonpositive density", minimum_density=minimum)
    kinetic = (q[..., MX] ** 2 + q[..., MY] ** 2 + q[..., MZ] ** 2) / (2.0 * rho)
    magnetic = (q[..., BX] ** 2 + q[..., BY] ** 2 + q[..., BZ] ** 2) * 0.5
    return kinetic, magnetic, q[..., ENERGY] - kinetic - magnetic


def centered_div(bx, by):
    # Axes are y (0) and x (1) in the raw storage order.
    dx = np.concatenate((bx[:, 1:], bx[:, :1]), axis=1) - np.concatenate((bx[:, -1:], bx[:, :-1]), axis=1)
    dy = np.concatenate((by[1:, :], by[:1, :]), axis=0) - np.concatenate((by[-1:, :], by[:-1, :]), axis=0)
    return (dx + dy) * (len(bx) / 2)


def final_metrics(initial, output, penultimate, previous_time):
    """Recompute spatial diagnostics directly from the retained binary64 arrays."""
    n = len(initial)
    initial_energy = energies(initial)
    final_energy = energies(output)
    initial_pressure = (5.0 / 3.0 - 1.0) * initial_energy[-1]
    p = (5.0 / 3.0 - 1.0) * final_energy[-1]
    slices = {}
    for y in (0.3125, 0.4277):
        position = y * n - 0.5
        row = math.floor(position)
        weight = position - row
        slices[str(y)] = ((1 - weight) * p[row % n] + weight * p[(row + 1) % n]).tolist()

    d = centered_div(output[..., BX], output[..., BY])
    d_l1 = float(np.mean(np.abs(d)))
    magnetic = np.sqrt(2 * final_energy[1])
    mean_field = float(magnetic.mean())
    require(mean_field > 0, "The normalized divergence requires nonzero mean magnetic field")
    psi = output[..., PSI]
    prev_bx, prev_by, prev_psi = (penultimate[..., k] for k in range(3))
    dt = FINAL_TIME - previous_time
    require(0 < dt <= FINAL_TIME, "Invalid GLM diagnostic step length")
    resid = (psi - prev_psi) / dt + (CLEANING_SPEED ** 2 / 2) * (d + centered_div(prev_bx, prev_by))
    start = initial.mean(axis=(0, 1))
    stop = output.mean(axis=(0, 1))
    stable_start, stable_stop = stable_integral(initial), stable_integral(output)
    metrics = {
        "conserved_initial": start.tolist(), "conserved_final": stop.tolist(),
        "conserved_abs_drift": np.abs(stop - start).tolist(),
        "symmetry_by_component": half_turn(output), "pressure_min": float(p.min()),
        "pressure_max": float(p.max()), "density_max": float(output[..., RHO].max()),
        "energy_initial": [float(a.mean()) for a in initial_energy],
        "energy_final": [float(a.mean()) for a in final_energy],
        "centered_div_b_l1": d_l1, "centered_div_b_linf": float(np.abs(d).max()),
        "normalized_div_b": d_l1 / (n * mean_field),
        "psi_l1": float(np.abs(psi).mean()), "psi_linf": float(np.abs(psi).max()),
        "glm_last_dt": dt, "glm_centered_residual_l1": float(np.abs(resid).mean()),
        "glm_centered_residual_linf": float(np.abs(resid).max()), "pressure_slices": slices,
        "glm_reference_scale": CLEANING_SPEED ** 2 * d_l1,
        "glm_residual_ratio": float(np.abs(resid).mean()) / (CLEANING_SPEED ** 2 * d_l1) if d_l1 else None,
        "inactive_output_max": [float(np.abs(output[..., i]).max()) for i in (MZ, BZ)],
    }
    extra = {
        "stable_integral_initial": stable_start.tolist(), "stable_integral_final": stable_stop.tolist(),
        "stable_integral_abs_drift": np.abs(stable_stop - stable_start).tolist(),
        "initial_pressure_min": float(initial_pressure.min()), "final_density_min": float(output[..., RHO].min()),
        "raw_endpoint_min_density": float(min(initial[..., RHO].min(), output[..., RHO].min())),
        "raw_endpoint_min_pressure": float(min(initial_pressure.min(), p.min())),
    }
    return metrics, extra


def density_gap(coarse, fine):
    """Compare coarse density with conservative 2x2 restriction of the finer state."""
    require(len(fine) == 2 * len(coarse), "Refinement evidence requires a 2x mesh ratio")
    rho = fine[..., RHO]
    restricted = ((rho[::2, ::2] + rho[1::2, ::2]) + (rho[::2, 1::2] + rho[1::2, 1::2])) / 4
    return float(np.mean(np.abs(coarse[..., RHO] - restricted)))


def check_values(recorded, computed, path, *, rtol=5e-14, atol=5e-15):
    if isinstance(computed, dict):
        require(type(recorded) is dict and recorded.keys() == computed.keys(), f"Wrong keys in {path}")
        for key in computed:
            check_values(recorded[key], computed[key], f"{path}.{key}", rtol=rtol, atol=atol)
    elif isinstance(computed, list):
        require(type(recorded) is list and len(recorded) == len(computed), f"Wrong list length in {path}")
        for index, item in enumerate(computed):
            check_values(recorded[index], item, f"{path}[{index}]", rtol=rtol, atol=atol)
    elif isinstance(computed, float):
        require(type(recorded) in (float, int) and math.isclose(recorded, computed, rel_tol=rtol, abs_tol=atol),
                f"Different metric in {path}: recorded {recorded!r}, recomputed {computed!r}")
    else:
        require(type(recorded) is type(computed) and recorded == computed,
                f"Different value in {path}: recorded {recorded!r}, expected {computed!r}")


def json_parse(data):
    def mapping(pairs):
        result = dict(pairs)
        require(len(result) == len(pairs), "Duplicate JSON object key")
        return result

    def reject(value):
        raise ValueError(f"Nonfinite JSON number {value}")

    def finite_float(value):
        number = float(value)
        require(math.isfinite(number), f"Nonfinite JSON number {value}")
        return number

    return json.loads(data, object_pairs_hook=mapping, parse_constant=reject, parse_float=finite_float)


def read_json(path):
    return json_parse(path.read_text(encoding="utf-8"))


def schedule(path, complete):
    previous = -1.0
    last_before_final = None
    steps = 0
    for index, line in enumerate(path.read_text(encoding="utf-8").splitlines()):
        entry = json_parse(line)
        require(type(entry) is dict and set(entry) == {"step", "time"}, "Invalid accepted-step record")
        current = entry["time"]
        require(type(entry["step"]) is int and entry["step"] == index, "Missing or reordered accepted step")
        require(type(current) in (float, int) and previous < current <= FINAL_TIME,
                "Invalid accepted-step time")
        require(index > 0 or current == 0.0, "Accepted-step schedule did not start at zero")
        if current == FINAL_TIME:
            last_before_final = previous
        steps = index
        previous = current
    require(steps <= 200_000, "Accepted-step limit exceeded")
    if complete:
        require(steps > 0 and previous == FINAL_TIME, "Accepted-step schedule missed the final time")
    else:
        require(previous < FINAL_TIME, "A failed native run reports completion")
    return {"steps": steps, "observed_initial": previous >= 0, "last_time": previous if previous >= 0 else None,
            "penultimate_time": last_before_final}


def midpoint_contains(low, high, candidate):
    with localcontext() as context:
        context.prec = 85
        left, center, right = map(Decimal.from_float, (math.nextafter(candidate, -math.inf), candidate,
                                                        math.nextafter(candidate, math.inf)))
        return (left + center) / 2 < low <= high < (center + right) / 2


def verify_enclosure_record(record, initial, independent, initial_pressure):
    """Verify coverage and controls. Decimal checks are separate from the Arb certificate."""
    n = len(initial)
    cells = n * n
    witnesses = {(i, j) for i in (0, 1, n // 4, n // 2, 3 * n // 4, n - 2, n - 1)
                 for j in (0, 1, n // 4, n // 2, 3 * n // 4, n - 2, n - 1)}
    rng = Random(2026121505 + n)
    while len(witnesses) < min(256, cells):
        witnesses.add((rng.randrange(n), rng.randrange(n)))
    witness_bytes = b"".join(struct.pack("<QQ", i, j) for i, j in sorted(witnesses))
    zero = int(np.count_nonzero(initial == 0.0))
    rho = float(initial[0, 0, RHO])
    with localcontext() as context:
        context.prec = 85
        density = Decimal(25) / (36 * PI)
        analytic_pressure = float(Decimal(5) / (12 * PI))
    low_neighbor, high_neighbor = (math.nextafter(rho, direction) for direction in (-math.inf, math.inf))
    require(midpoint_contains(density, density, rho), "Independent density midpoint check failed")
    wrong_wave = -initial[..., BX].T
    controls = {
        "one_ulp_rejected": all(not midpoint_contains(density, density, k) for k in (low_neighbor, high_neighbor)),
        "wide_interval_rejected": not midpoint_contains(Decimal.from_float(rho), Decimal.from_float(high_neighbor), rho),
        "wrong_frequency_rejected": not bits_equal(wrong_wave, initial[..., BY]),
    }
    require(all(controls.values()), "Independent initialization negative control failed")
    require(initial_pressure > 0 and initial_pressure >= analytic_pressure - 8 * math.ulp(analytic_pressure),
            "Initial recovered pressure violates the analytic check")
    known = {
        "n": n, "precision_bits": 160, "gamma_exact": "5/3", "dtype": initial.dtype.str,
        "byte_order": sys.byteorder, "state_sha256": array_digest(initial),
        "enclosure_checks": 9 * cells, "strict_midpoint_checks": 9 * cells - zero,
        "exact_zero_checks": zero, "primary_rounding_evaluations": cells + 4 * n + 2,
        "factor_checks": 8 * n, "factor_mean_checks": 16, "witness_cells": len(witnesses),
        "witness_component_checks": 9 * len(witnesses), "witness_seed_base": 2026121505,
        "witness_index_sha256": hashlib.sha256(witness_bytes).hexdigest(), "controls": controls,
        "rounded_means": independent["stable_integrals"], "analytic_means_binary64": independent["analytic_integrals"],
        "mean_abs_error": independent["analytic_integral_abs_gap"], "half_turn_by_component": half_turn(initial),
        "half_turn_max": 0.0, "min_density": rho, "min_pressure": initial_pressure,
        "analytic_pressure_binary64": analytic_pressure,
    }
    check_values(record, known, "rounded initialization", rtol=2e-15, atol=0.0)
    return controls


def verify_build(build):
    require(set(build["sources"]) == BUILD_SOURCES, "Wrong build source coverage")
    for name, expected in build["sources"].items():
        require(digest(ROOT / name) == expected, f"Frozen source digest differs for {name}")
    flags = ["-std=c11", "-O3", "-flto", "-fno-fast-math", "-ffp-contract=off", "-Wall", "-Wextra",
             "-Wpedantic", "-Werror"]
    require(build["compiler_flags"] == flags, "Native compiler flags differ")
    require(build["link_flags"] == ["-dynamiclib", "-lm"], "Eight native partitions require an Apple build")
    require(build["byteorder"] == sys.byteorder, "Native byte order differs from the audit host")
    require(type(build["library_sha256"]) is str and SHA.fullmatch(build["library_sha256"]),
            "Missing valid native build digest")
    for field in ("compiler_command", "target", "system", "machine", "python_version", "numpy_version"):
        require(type(build[field]) is str and build[field], f"Incomplete build identity field {field}")
    require(type(build["compiler_version"]) is list and build["compiler_version"]
            and all(type(line) is str and line for line in build["compiler_version"]), "Missing compiler version")


def verify_native_metrics(record, n, step_count, extra):
    for key in ("steps", "workers", "retries", "flattened"):
        require(type(record[key]) is int and record[key] >= 0, f"Invalid native value for {key}")
    require(type(record["n"]) is int and record["n"] == n and record["steps"] == step_count,
            "Native work report differs from observed schedule")
    require(record["retries"] <= 12 * step_count, "Native retry limit exceeded")
    cfl = record["max_stage_cfl"]
    if type(cfl) not in (float, int) or not 0 < cfl <= 0.45:
        raise Contradiction("Reported accepted stage Courant sum exceeds the limit", recorded_max_stage_cfl=cfl)
    for kind in ("density", "pressure"):
        minimum = record[f"min_{kind}"]
        bound = extra[f"raw_endpoint_min_{kind}"]
        require(type(minimum) in (float, int) and math.isfinite(minimum) and minimum <= bound + 2e-15,
                f"Reported stage {kind} minimum exceeds a raw endpoint value")


def original_gates(n, values, extra):
    if values is None:
        return dict.fromkeys(("stage positivity", "conserved integral", "half-turn symmetry",
                              "normalized divergence at 1024²"), False)
    integral_pass = max(values["conserved_abs_drift"]) <= INTEGRAL_LIMIT
    stable_pass = max(extra["stable_integral_abs_drift"]) <= INTEGRAL_LIMIT
    if integral_pass != stable_pass:
        raise Contradiction("Stable summation and original integral gate disagree",
                            original_integral_abs_drift=values["conserved_abs_drift"],
                            stable_integral_abs_drift=extra["stable_integral_abs_drift"],
                            original_gate=integral_pass, stable_gate=stable_pass)
    return {"stage positivity": values["min_density"] > 0 and values["min_pressure"] > 0
            and extra["raw_endpoint_min_density"] > 0 and extra["raw_endpoint_min_pressure"] > 0,
            "conserved integral": integral_pass,
            "half-turn symmetry": max(values["symmetry_by_component"]) <= HALF_TURN_LIMIT,
            "normalized divergence at 1024²": n != 1024 or values["normalized_div_b"] < DIVERGENCE_LIMIT}


def load_case(directory, n, seed, reference=None, reference_final=None):
    archived = read_json(directory / "record.json")
    rounded = seed is None
    kind = "rounded" if rounded else "sensitivity"
    spec = {"format": 1, "n": n, "seed": seed, "kind": kind,
            "config": {"n": n, "workers": WORKERS, "final_time": FINAL_TIME}}
    for key, expected in spec.items():
        check_values(archived[key], expected, key, rtol=0.0, atol=0.0)
    status = archived["native_status"]
    require(type(status) is int and 0 <= status < len(STATUS_NAMES), "Invalid native status")
    complete = status == 0
    require(archived["status"] == ("complete" if complete else "native_failure")
            and archived["native_status_name"] == STATUS_NAMES[status], "Native status mismatch")
    files = {"initial.npy", "steps.jsonl"}
    if rounded:
        files.add("direct.npy")
    if complete:
        files.update(("final.npy", "penultimate.npy"))
    require(set(archived["files"]) == files, "Missing or unexpected raw evidence file")
    require({entry.name for entry in directory.iterdir()} == files | {"record.json"},
            "Case directory contains missing or extra files")
    for name in sorted(files):
        require(digest(directory / name) == archived["files"][name], f"Changed file bytes in {directory.name}/{name}")
    shape = (n, n, 9)
    initial = load_array(directory / "initial.npy", shape)
    require(array_digest(initial) == archived["initial_sha256"], "Changed raw initial array digest")
    initial_density = float(initial[..., RHO].min())
    initial_pressure = float(((5.0 / 3.0 - 1.0) * energies(initial)[-1]).min())
    initial_by_component = half_turn(initial)
    initial_defect = max(initial_by_component)
    for key, expected in (("initial_finite", True), ("initial_min_density", initial_density),
                          ("initial_min_pressure", initial_pressure), ("initial_half_turn_by_component", initial_by_component)):
        check_values(archived[key], expected, key, rtol=2e-15, atol=0.0)
    if rounded:
        initial_check = check_initial(initial)
        initial_check["independent_controls"] = verify_enclosure_record(archived["initialization"], initial,
                                                                       initial_check, initial_pressure)
        direct = load_array(directory / "direct.npy", shape)
        require(bits_equal(direct_initial(n), direct), "Saved direct input differs from the frozen center formulas")
        comparison = {"input_vs_direct": deltas(initial, direct), "direct_input_half_turn_by_component": half_turn(direct),
                      "direct_input_sha256": array_digest(direct)}
    else:
        require(reference is not None, "Missing rounded baseline for sensitivity replay")
        initial_check = check_perturbation(initial, reference, seed)
        method = {"method": "one_nextafter_step_per_energy_cell", "state_sha256": array_digest(initial),
                  "bit_generator": "PCG64", "seed": seed, "words": n * n,
                  "uint64_words_sha256": initial_check["uint64_words_sha256"],
                  "direction_low_bits_sha256": initial_check["direction_low_bits_sha256"],
                  "positive_directions": initial_check["up_cells"], "negative_directions": initial_check["down_cells"],
                  "reference_state_sha256": array_digest(reference)}
        check_values(archived["initialization"], method, "sensitivity initialization", rtol=0.0, atol=0.0)
        comparison = {"input_vs_rounded": deltas(initial, reference)}

    trace = schedule(directory / "steps.jsonl", complete)
    observed = {"last_step": trace["steps"] if trace["observed_initial"] else None, "last_time": trace["last_time"]}
    check_values(archived["observed"], observed, "accepted schedule", rtol=0.0, atol=0.0)
    check_values(archived["penultimate_time"], trace["penultimate_time"], "penultimate time", rtol=0.0, atol=0.0)
    output = load_array(directory / "final.npy", shape, finite=False) if complete else None
    final_sha = array_digest(output) if output is not None else None
    require(final_sha == archived["final_sha256"], "Changed raw final array digest")
    final_finite = complete and bool(np.isfinite(output).all())
    diagnostics, extra, final_defect = None, None, None
    if complete:
        penultimate = load_array(directory / "penultimate.npy", (n, n, 3))
    if final_finite:
        diagnostics, extra = final_metrics(initial, output, penultimate, trace["penultimate_time"])
        logged = archived["metrics"]
        verify_native_metrics(logged, n, trace["steps"], extra)
        diagnostics.update({key: logged[key] for key in ("steps", "workers", "flattened", "retries", "max_stage_cfl",
                                                          "min_density", "min_pressure", "n")})
        originals = original_gates(n, diagnostics, extra)
        diagnostics["gate_failures"] = [key for key, value in originals.items() if not value]
        claimed_drift = logged.get("conserved_abs_drift")
        recomputed_drift = diagnostics["conserved_abs_drift"]
        try:
            check_values(claimed_drift, recomputed_drift, "conserved_abs_drift", rtol=0.0, atol=0.0)
        except ValueError as error:
            raise Contradiction(str(error), claimed_conserved_abs_drift=claimed_drift,
                                recomputed_conserved_abs_drift=recomputed_drift) from error
        check_values(logged, diagnostics, "raw final diagnostics")
        for key in ("symmetry_by_component", "glm_last_dt"):
            check_values(logged[key], diagnostics[key], key, rtol=0.0, atol=0.0)
        final_defect = max(diagnostics["symmetry_by_component"])
    else:
        require(archived["metrics"] is None, "Missing finite output cannot have spatial diagnostics")
        originals = original_gates(n, None, None)
        output = None
    gates = {"finite initial field": True, "positive initial density and pressure": initial_density > 0 and initial_pressure > 0,
             "initial half-turn": initial_defect == 0.0 if rounded else initial_defect > 0.0,
             "native solve": complete, "finite final field": final_finite, "target and step count": final_finite,
             "eight partitions": diagnostics is not None and diagnostics["workers"] == WORKERS, **originals}
    gate_failures = [key for key, value in gates.items() if not value]
    passed = all(gates.values())
    if rounded:
        predictions = {"zero_initial_half_turn": initial_defect == 0.0, "zero_final_half_turn": final_defect == 0.0}
    else:
        amplification = final_defect / initial_defect if final_defect is not None and initial_defect > 0.0 else None
        comparison.update(output_vs_rounded=deltas(output, reference_final)
                          if output is not None and reference_final is not None else None,
                          half_turn_amplification=amplification,
                          exceeds_half_turn_gate=None if final_defect is None else final_defect > HALF_TURN_LIMIT)
        predictions = {"nonzero_initial_half_turn": initial_defect > 0.0,
                       "final_half_turn_above_1e-12": final_defect is not None and final_defect > 1e-12,
                       "amplification_in_1e4_to_1e11": amplification is not None and 1e4 <= amplification <= 1e11}
    checks = {"gates": gates, "gate_failures": gate_failures, "gates_pass": passed, "comparison": comparison,
              "predictions": predictions, "final_half_turn_max": final_defect}
    for key, expected in checks.items():
        check_values(archived[key], expected, key, rtol=2e-15, atol=0.0)
    evidence = {"n": n, "seed": seed, "kind": kind, "native_status": status, "initial_sha256": array_digest(initial),
                "final_sha256": final_sha, "initial_half_turn_by_component": initial_by_component,
                "initial_half_turn_max": initial_defect, "observed": observed,
                "independent_initial_checks": initial_check, "raw_metrics": diagnostics, "raw_checks": extra, **checks}
    if not rounded:
        direct = load_array(directory.parent / f"rounded-{n}" / "direct.npy", shape)
        evidence["sensitivity_input_vs_direct"] = deltas(initial, direct)
    return evidence, initial, output


def historical_primary(build):
    path = ROOT / PRIOR
    require(digest(path) == PRIOR_SHA256, "Historical primary archive changed")
    primary = read_json(path)
    require([row["n"] for row in primary["cases"]] == [128, 256, 512, 1024], "Historical primary grid coverage changed")
    for case in primary["cases"]:
        failures = [name for name, passed in (
            ("stage positivity", case["min_density"] > 0 and case["min_pressure"] > 0),
            ("conserved integral", max(case["conserved_abs_drift"]) <= INTEGRAL_LIMIT),
            ("half-turn symmetry", max(case["symmetry_by_component"]) <= HALF_TURN_LIMIT),
            ("normalized divergence at 1024²", case["n"] != 1024 or case["normalized_div_b"] < DIVERGENCE_LIMIT),
        ) if not passed]
        check_values(case["gate_failures"], failures, f"historical {case['n']}² gates")
    original = primary["cases"][-1]
    require(primary["gates_pass"] is False and original["gate_failures"] == ["half-turn symmetry"],
            "Historical primary symmetry failure changed")
    for name, expected in original["source_hashes"].items():
        require(build["sources"][f"solver/{name}"] == expected, f"Native solver {name} differs from historical primary")
    return {"sha256": PRIOR_SHA256, "n": 1024, "gate_failures": original["gate_failures"],
            "half_turn_max": max(original["symmetry_by_component"]), "gates_pass": False}


def case_entry(root, directory, case):
    file = directory / "record.json"
    return {"path": file.relative_to(root).as_posix(), "sha256": digest(file),
            **{key: case[key] for key in ("n", "seed", "gates_pass", "gate_failures", "predictions")}}


def refinement_orders(gaps):
    return [{"coarse": left["coarse"], "middle": left["fine"], "fine": right["fine"],
             "observed_density_order": math.log2(left["density_l1"] / right["density_l1"])
             if (left["density_l1"] is not None and right["density_l1"] is not None
                 and left["density_l1"] > 0 and right["density_l1"] > 0) else None}
            for left, right in zip(gaps[:-1], gaps[1:])]


def case_specs():
    return [(f"rounded-{n}", n, None) for n in GRIDS] + [(f"sensitivity-{seed}", GRIDS[-1], seed) for seed in SEEDS]


def unverified_evidence(study_dir):
    """Keep raw provenance even when a contradiction prevents a valid audit."""
    def safe_digest(path):
        try:
            return digest(path)
        except OSError:
            return None

    try:
        summary = read_json(study_dir / "summary.json")
        summary_hashes = {entry["path"]: entry["sha256"] for kind in ("rounded", "sensitivity") for entry in summary[kind]}
    except AUDIT_ERRORS:
        summary_hashes = {}
    records = []
    for name, n, seed in case_specs():
        relative = f"{name}/record.json"
        entry = {"path": relative, "sha256": safe_digest(study_dir / relative),
                 "summary_sha256_claim": summary_hashes.get(relative), "n": n, "seed": seed}
        try:
            saved = read_json(study_dir / relative)
            claims = saved.get("files", {})
            entry["recorded"] = {key: saved.get(key) for key in ("status", "native_status", "gates_pass", "gate_failures",
                                                                  "initial_sha256", "final_sha256")}
        except AUDIT_ERRORS as error:
            claims = {}
            entry["record_error"] = str(error)
        if not isinstance(claims, dict):
            claims = {}
        entry["raw_files"] = {}
        for filename in ("initial.npy", "direct.npy", "final.npy", "penultimate.npy", "steps.jsonl"):
            path = f"{name}/{filename}"
            entry["raw_files"][filename] = {"path": path, "sha256": safe_digest(study_dir / path),
                                            "record_sha256_claim": claims.get(filename)}
        records.append(entry)
    return {"study_summary_sha256": safe_digest(study_dir / "summary.json"), "unverified_cases": records}


def audit(study_dir):
    build_path = study_dir / "build.json"
    build = read_json(build_path)
    verify_build(build)
    original = historical_primary(build)
    saved = read_json(study_dir / "summary.json")
    specs = case_specs()
    for kind, selected in (("rounded", specs[:len(GRIDS)]), ("sensitivity", specs[len(GRIDS):])):
        entries = saved[kind]
        require(type(entries) is list and len(entries) == len(selected), f"Wrong number of {kind} cases")
        for entry, (name, n, seed) in zip(entries, selected, strict=True):
            expected_path = f"{name}/record.json"
            require(entry["path"] == expected_path and entry["n"] == n and entry["seed"] == seed,
                    "Case path, grid, seed or order differs")
            require(digest(study_dir / expected_path) == entry["sha256"], f"Changed raw record in {name}")
    require({path.name for path in study_dir.iterdir() if path.is_dir()} == {name for name, _, _ in specs},
            "Study directory contains missing or unexpected case directories")

    rounded, sensitivity, refinement, cases = [], [], [], []
    reference, reference_final = None, None
    for name, n, seed in specs:
        path = study_dir / name
        try:
            case, initial, final = load_case(path, n, seed, reference=reference, reference_final=reference_final)
        except AUDIT_ERRORS as error:
            problem = error if isinstance(error, Contradiction) else Contradiction(str(error))
            problem.case_path = f"{name}/record.json"
            if problem is error:
                raise
            raise problem from error
        cases.append(case)
        entry = case_entry(study_dir, path, case)
        if seed is None:
            if rounded:
                coarse_n = rounded[-1]["n"]
                refinement.append({"coarse": coarse_n, "fine": n,
                                   "density_l1": density_gap(reference_final, final)
                                   if reference_final is not None and final is not None else None})
            rounded.append(entry)
            reference, reference_final = initial, final
        else:
            sensitivity.append(entry)
    gaps = [item["density_l1"] for item in refinement]
    decreasing = (len(gaps) == len(GRIDS) - 1 and all(gap is not None for gap in gaps)
                  and all(left > right for left, right in zip(gaps[:-1], gaps[1:])))
    rounded_pass = decreasing and all(entry["gates_pass"] for entry in rounded)
    sensitivity_pass = all(entry["gates_pass"] for entry in sensitivity)
    summary = {"format": 1, "build_sha256": digest(build_path), "components": list(COMPONENTS),
               "grids": list(GRIDS), "workers": WORKERS, "final_time": FINAL_TIME, "seeds": list(SEEDS),
               "rounded": rounded, "sensitivity": sensitivity, "density_restriction": refinement,
               "density_restriction_decreases": decreasing, "rounded_gates_pass": rounded_pass,
               "sensitivity_gates_pass": sensitivity_pass, "designate_rounded_reference_input": rounded_pass,
               "both_tested_perturbations_pass": sensitivity_pass, "historical_primary": original}
    check_values(saved, summary, "study summary", rtol=2e-15, atol=0.0)
    return {"format": 1, "audit_pass": True, "study_summary_sha256": digest(study_dir / "summary.json"),
            "auditor_sha256": digest(Path(__file__)), "recomputed_summary": summary, "cases": cases,
            "density_refinement_orders": refinement_orders(refinement),
            "evidence_limits": ["Stage extrema, maximum Courant sum, retries and flattening counts are native report values.",
                                "Binary64 initial fields were replayed independently. Arb containment is archived coverage.",
                                "Source and build metadata are checked. The linked library is not an archived file."]}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("study_dir", type=Path)
    parser.add_argument("--out", type=Path, required=True, help="new JSON audit file")
    args = parser.parse_args(argv)
    with args.out.open("x", encoding="utf-8") as output:
        try:
            result = audit(args.study_dir)
        except AUDIT_ERRORS as error:
            result = {"format": 1, "audit_pass": False, "error_type": type(error).__name__, "error": str(error),
                      "error_case": getattr(error, "case_path", None), "observed_error_values": getattr(error, "observed", {}),
                      **unverified_evidence(args.study_dir)}
        json.dump(result, output, indent=2, sort_keys=True, allow_nan=False)
        output.write("\n")
    if result["audit_pass"]:
        print(f"Verified all saved cases in {args.study_dir}")
    else:
        print(f"Saved-output audit failed ({result['error']})", file=sys.stderr)
    return 0 if result["audit_pass"] else 2


if __name__ == "__main__":
    raise SystemExit(main())
