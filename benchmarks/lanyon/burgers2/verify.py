"""Build and test both CK 2D Burgers DG solvers against independent oracles."""

import argparse
import ctypes as ct
import hashlib
import itertools
import json
import math
import platform
import subprocess
import tempfile
from pathlib import Path

import numpy as np

import oracle
import reference

ROOT = Path(__file__).resolve().parents[3]
SOURCES = (
    "solver/burgers2.c", "solver/burgers2.h", "solver/burgers2_internal.h",
    "solver/burgers2_volume.c", "solver/burgers2_volume_generated.h", "solver/burgers2_quadrature.h",
    "tools/synthesize_burgers2.py", "tools/synthesize_burgers.py",
    "benchmarks/lanyon/burgers2/oracle.py", "benchmarks/lanyon/burgers2/reference.py",
    "benchmarks/lanyon/burgers2/verify.py",
)
PROVIDERS = ("generated", "gauss")
GRIDS = (12, 24, 48)
PTR = ct.POINTER(ct.c_double)
VOLUME = ct.CFUNCTYPE(None, PTR, PTR, PTR)
TRACE = ct.CFUNCTYPE(ct.c_double, PTR, ct.c_int, ct.c_int, ct.c_double)
FLUX = ct.CFUNCTYPE(ct.c_double, ct.c_int, ct.c_double, ct.c_double)
FLAGS = (
    "-std=c11", "-O3", "-fno-lto", "-fno-fast-math", "-ffp-contract=off",
    "-Wall", "-Wextra", "-Wpedantic", "-Werror",
)


class Config(ct.Structure):
    _fields_ = [("nx", ct.c_size_t), ("ny", ct.c_size_t), ("degree", ct.c_int), ("final_time", ct.c_double)]


class Stats(ct.Structure):
    _fields_ = [(key, ct.c_size_t) for key in ("steps", "rhs_evaluations", "x_face_nodes", "y_face_nodes")] + [
        (key, ct.c_double) for key in ("time", "dt", "max_stage_bound", "max_mass_drift")
    ]

    def as_dict(self):
        return {key: getattr(self, key) for key, _ in self._fields_}


class Ops(ct.Structure):
    _fields_ = [("volume", VOLUME), ("trace", TRACE), ("face_flux", FLUX)]


def ptr(array):
    return array.ctypes.data_as(PTR)


def digest(array):
    return hashlib.sha256(array.tobytes()).hexdigest()


class Kernel:
    def __init__(self, compiler, target, destination):
        self.flags = [*FLAGS, *target, "-shared", "-fPIC"]
        sources = ("solver/burgers2.c", "solver/burgers2_volume.c")
        subprocess.run([compiler, *self.flags, *sources, "-lm", "-o", destination], cwd=ROOT, check=True)
        lib = ct.CDLL(str(destination))
        lib.ck_burgers2_rhs.argtypes = [Config, ct.POINTER(Ops), PTR, PTR]
        lib.ck_burgers2_rhs.restype = ct.c_int
        lib.ck_burgers2_solve_with.argtypes = [Config, ct.POINTER(Ops), PTR, PTR, ct.POINTER(Stats)]
        lib.ck_burgers2_solve_with.restype = ct.c_int
        lib.ck_burgers2_solve.argtypes = [Config, PTR, PTR, ct.POINTER(Stats)]
        lib.ck_burgers2_solve.restype = ct.c_int
        self.lib = lib

    def ops(self, provider, degree):
        return Ops.in_dll(self.lib, f"ck_burgers2_ops_{provider}_p{degree}")

    def solve(self, provider, degree, field, final_time, output=None):
        ny, nx, _ = field.shape
        config = Config(nx, ny, degree, final_time)
        stats = Stats()
        output = np.full_like(field, np.nan) if output is None else output
        if provider == "default":
            status = self.lib.ck_burgers2_solve(config, ptr(field), ptr(output), ct.byref(stats))
        else:
            ops = self.ops(provider, degree)
            status = self.lib.ck_burgers2_solve_with(config, ct.byref(ops), ptr(field), ptr(output), ct.byref(stats))
        return status, output, stats.as_dict()

    def rhs(self, provider, degree, field):
        ny, nx, _ = field.shape
        output = np.full_like(field, np.nan)
        status = self.lib.ck_burgers2_rhs(Config(nx, ny, degree, 0), ct.byref(self.ops(provider, degree)),
                                        ptr(field), ptr(output))
        if status:
            raise AssertionError(f"RHS status {status} on {provider} p{degree}")
        return output


def scaled_difference(actual, expected):
    return float(np.max(np.abs(actual - expected) / np.maximum(1, np.abs(expected))))


def volume_probes(kernel, degree):
    modes = (degree + 1) ** 2
    individual = np.eye(modes)
    pairs = np.stack([individual[i] + individual[j] for i, j in itertools.combinations(range(modes), 2)])
    draws = np.random.default_rng(20261215 + degree).uniform(-1, 1, (256, modes))
    states = np.concatenate((individual, pairs, draws))
    target = oracle.volume_oracle(states, degree)
    scale = oracle.volume_contribution_scale(states, degree)
    results = {}
    for provider in PROVIDERS:
        output = np.full_like(target, np.nan)
        volume = kernel.ops(provider, degree).volume
        for q, (vx, vy) in zip(states, output, strict=True):
            volume(ptr(q), ptr(vx), ptr(vy))
        errors = np.abs(output - target) / scale
        results[provider] = {
            "scaled_max": float(np.max(errors)), "passes": bool(np.all(errors <= 1e-12)),
            "per_axis_mode_max": np.max(errors, axis=0).tolist(),
        }
    return {"degree": degree, "basis_cases": modes, "pair_cases": len(pairs), "random_cases": len(draws),
            "providers": results, "passes": all(data["passes"] for data in results.values())}


def transpose(field, width):
    ny, nx, _ = field.shape
    return np.ascontiguousarray(field.reshape(ny, nx, width, width).transpose(1, 0, 3, 2).reshape(nx, ny, -1))


def api_checks(kernel, config, degree, field, expected, dt):
    status, out, _ = kernel.solve("default", degree, field, dt)
    alias = field.copy()
    alias_status, alias, _ = kernel.solve("default", degree, alias, dt, alias)
    adjacent = np.zeros(field.size + 1)
    adjacent[:-1] = field.ravel()
    partial_initial = adjacent[:-1].reshape(field.shape)
    partial_out = adjacent[1:].reshape(field.shape)
    partial_status, partial_out, _ = kernel.solve("default", degree, partial_initial, dt, partial_out)
    raw_status = kernel.lib.ck_burgers2_rhs(config, ct.byref(kernel.ops("generated", degree)),
                                          ptr(partial_initial), ptr(partial_out))
    raw_exact_status = kernel.lib.ck_burgers2_rhs(config, ct.byref(kernel.ops("generated", degree)),
                                                ptr(partial_initial), ptr(partial_initial))
    invalid = []
    bound, nonfinite, stage = field.copy(), field.copy(), np.zeros((1, 2, (degree + 1)**2))
    bound[0, 0, 0] = 1.001
    nonfinite[0, 0, 0] = np.nan
    stage[0, :, :2] = [[-1, 0], [-0.5, -0.5]]
    stage_config = Config(2, 1, degree, dt)
    stage_actual = np.full_like(stage, -749)
    stage_stats = Stats()
    stage_status = kernel.lib.ck_burgers2_solve(stage_config, ptr(stage), ptr(stage_actual), ct.byref(stage_stats))
    stage_bound = float(np.max(np.sum(np.abs(stage + dt * oracle.rhs(stage, degree)), axis=-1)))
    valid_stage = (stage_status == 4 and stage_stats.rhs_evaluations == 1 and stage_stats.steps == 0
                   and stage_bound > 1 and abs(stage_stats.max_stage_bound - stage_bound) <= 1e-11
                   and bool(np.all(stage_actual == -749)))
    for bad_config, initial, expected_code in [
        (Config(0, config.ny, degree, dt), field, 1), (Config(config.nx, 0, degree, dt), field, 1),
        (Config(config.nx, config.ny, 0, dt), field, 1), (Config(config.nx, config.ny, 3, dt), field, 1),
        (Config(config.nx, config.ny, degree, 0), field, 1), (Config(config.nx, config.ny, degree, -dt), field, 1),
        (Config(config.nx, config.ny, degree, np.nan), field, 1),
        (Config(config.nx, config.ny, degree, np.inf), field, 1),
        (Config(config.nx, config.ny, degree, 1e30), field, 1),
        (Config(ct.c_size_t(-1).value, config.ny, degree, dt), field, 1),
        (Config(config.nx, config.ny, degree, dt), None, 1),
        (config, nonfinite, 3), (config, bound, 4),
    ]:
        sentinel = np.full_like(field, -749)
        actual = kernel.lib.ck_burgers2_solve(bad_config, ptr(initial) if initial is not None else None,
                                             ptr(sentinel), ct.byref(Stats()))
        invalid.append({"status": actual, "expected": expected_code, "unchanged_output": bool(np.all(sentinel == -749))})
    valid_default = status == 0 and scaled_difference(out, expected) <= 1e-11
    valid_alias = alias_status == 0 and raw_exact_status == 1 and np.array_equal(alias, out)
    valid_partial = partial_status == 0 and raw_status == 1 and np.array_equal(partial_out, out)
    valid_rejection = all(row["status"] == row["expected"] and row["unchanged_output"] for row in invalid)
    return {
        "default": valid_default, "in_place_solve": bool(valid_alias), "partial_overlap_solve": bool(valid_partial),
        "invalid_inputs": invalid, "stage_rejection": {"passes": valid_stage, "status": stage_status,
                                                       "independent_stage_bound": stage_bound,
                                                       "stats": stage_stats.as_dict()},
        "passes": bool(valid_default and valid_alias and valid_partial and valid_rejection and valid_stage),
    }


def stencil_checks(kernel, degree):
    nx, ny, width, dt = 5, 3, degree + 1, 0.004
    modes = width * width
    config = Config(nx, ny, degree, dt)
    field = np.random.default_rng(8281 + degree).uniform(-0.05, 0.05, (ny, nx, modes))
    field[:, :, 0] += np.linspace(-0.2, 0.2, nx)
    field_hash = digest(field)
    expected_rhs = oracle.rhs(field, degree)
    expected_step = oracle.one_step(field, degree, dt)
    reduced = np.zeros_like(field)
    reduced[:, :, :width] = field[0, :, :width]
    expected_reduced = np.zeros_like(field)
    expected_reduced[:, :, :width] = oracle.rhs_1d(field[0, :, :width], degree)
    results = {}
    for provider in PROVIDERS:
        got_rhs = kernel.rhs(provider, degree, field)
        status, got_step, stats = kernel.solve(provider, degree, field, dt)
        constant_errors = []
        for value in (-0.625, 0, 0.75):
            constant = np.zeros_like(field)
            constant[:, :, 0] = value
            c_status, c_out, c_stats = kernel.solve(provider, degree, constant, 0.1)
            constant_errors.append({
                "value": value, "rhs_scaled": scaled_difference(kernel.rhs(provider, degree, constant), 0),
                "solve_scaled": scaled_difference(c_out, constant), "status": c_status,
                "max_mass_drift": c_stats["max_mass_drift"], "max_stage_bound": c_stats["max_stage_bound"],
            })
        degenerate = field[:1, :1].copy()
        axis_status, axis_step, _ = kernel.solve(provider, degree, transpose(field, width), dt)
        differences = {
            "mixed_rectangular_rhs": scaled_difference(got_rhs, expected_rhs),
            "independent_one_step": scaled_difference(got_step, expected_step),
            "axis_exchange_rhs": scaled_difference(kernel.rhs(provider, degree, transpose(field, width)),
                                                   transpose(got_rhs, width)),
            "axis_exchange_solve": scaled_difference(axis_step, transpose(got_step, width)),
            "reduce_1d_x": scaled_difference(kernel.rhs(provider, degree, reduced), expected_reduced),
            "reduce_1d_y": scaled_difference(kernel.rhs(provider, degree, transpose(reduced, width)),
                                              transpose(expected_reduced, width)),
            "periodic_1x1": scaled_difference(kernel.rhs(provider, degree, degenerate), oracle.rhs(degenerate, degree)),
        }
        constants_pass = all(row["status"] == 0 and row["max_mass_drift"] <= 1e-11 and
                             row["max_stage_bound"] <= 1 and max(row["rhs_scaled"], row["solve_scaled"]) <= 1e-11
                             for row in constant_errors)
        results[provider] = {
            "scaled_differences": differences, "constant_errors": constant_errors, "one_step_stats": stats,
            "passes": status == axis_status == 0 and stats["steps"] == 1 and stats["time"] == dt and
            stats["max_mass_drift"] <= 1e-11 and stats["max_stage_bound"] <= 1 and constants_pass and
            all(value <= 1e-11 for value in differences.values()),
        }
    api = api_checks(kernel, config, degree, field, expected_step, dt)
    unchanged = digest(field) == field_hash
    return {"degree": degree, "nx": nx, "ny": ny, "providers": results, "api": api, "unchanged_input": unchanged,
            "passes": unchanged and api["passes"] and all(data["passes"] for data in results.values())}


def convergence_case(kernel, name, degree, n):
    time = reference.FINAL_TIME
    planned = math.ceil((time / 0.08) * (2 * n))
    initial = reference.modal_projection(name, n, n, degree)
    projection_hash = digest(initial)
    projection_gap = reference.modal_l2(initial - reference.modal_projection(name, n, n, degree, order=12), degree)
    references, info = [], []
    for order in (8, 12):
        x, y, weights, basis = reference.sample_grid(n, n, degree, order)
        values, residual, contraction = reference.reference_values(name, x, y, time)
        modes = reference.project(values, weights, basis)
        references.append((values, weights, basis, modes))
        info.append({"order": order, "implicit_residual": residual, "contraction_bound": contraction})
    reference_gap = reference.modal_l2(references[0][-1] - references[1][-1], degree)
    results, fields = {}, {}
    for provider in PROVIDERS:
        status, field, stats = kernel.solve(provider, degree, initial, time)
        low_order_errors = reference.field_errors(field, *references[0])
        errors = reference.field_errors(field, *references[1])
        gap = max(reference_gap, abs(errors["field_l2"] - low_order_errors["field_l2"]))
        complete = status == 0 and stats["time"] == time and stats["dt"] == time / planned
        same_work = (stats["steps"], stats["rhs_evaluations"], stats["x_face_nodes"], stats["y_face_nodes"]) == (
            planned, 3 * planned, 12 * n * n * planned, 12 * n * n * planned,
        )
        results[provider] = {
            **errors, "reference_l2_gap": gap, "low_order_errors": low_order_errors, "stats": stats,
            "field_sha256": digest(field), "status": status, "complete": complete, "expected_work": same_work,
            "passes": complete and same_work and stats["max_stage_bound"] <= 1 and stats["max_mass_drift"] <= 1e-11
            and gap <= 0.01 * errors["field_l2"] and projection_gap <= 0.01 * errors["field_l2"],
        }
        fields[provider] = field
    agreement = float(np.max(np.abs(fields["generated"] - fields["gauss"])))
    unchanged = projection_hash == digest(initial)
    return {
        "name": name, "degree": degree, "n": n, "time": time, "projection_sha256": projection_hash,
        "time_steps_expected": planned, "references": info, "projection_l2_gap": projection_gap,
        "unchanged_input": unchanged, "providers": results, "max_field_difference": agreement,
        "passes": unchanged and agreement <= 1e-9 and all(data["passes"] for data in results.values()),
    }


def convergence_rates(cases):
    results = []
    for name, degree in itertools.product(reference.NAMES, (1, 2)):
        rows = {row["n"]: row for row in cases if row["name"] == name and row["degree"] == degree}
        providers = {}
        for provider in PROVIDERS:
            errors = [rows[n]["providers"][provider]["field_l2"] for n in GRIDS]
            rates = [math.log2(a / b) for a, b in zip(errors[:-1], errors[1:], strict=True)]
            minimum = {1: 1.7, 2: 2.5}[degree]
            providers[provider] = {"field_l2_rates": rates, "minimum": minimum,
                                   "passes": all(rate >= minimum for rate in rates)}
        results.append({"name": name, "degree": degree, "providers": providers,
                        "passes": all(data["passes"] for data in providers.values())})
    return results


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output", required=True, type=Path, help="write the complete verification result")
    cli.add_argument("--cc", default="clang")
    cli.add_argument("--target", default="apple-m4" if platform.system() == "Darwin" and
                     platform.machine() == "arm64" else "", help="pass this -mcpu target, or empty to omit")
    args = cli.parse_args()
    with tempfile.TemporaryDirectory(prefix="ck-burgers2-") as scratch:
        kernel = Kernel(args.cc, [f"-mcpu={args.target}"] if args.target else [], Path(scratch) / "solver.so")
        volume = [volume_probes(kernel, degree) for degree in (1, 2)]
        stencil = [stencil_checks(kernel, degree) for degree in (1, 2)]
        cases = [convergence_case(kernel, name, degree, n)
                 for name, degree, n in itertools.product(reference.NAMES, (1, 2), GRIDS)]
        rates = convergence_rates(cases)
    passed = all(row["passes"] for row in (*volume, *stencil, *cases, *rates))
    result = {
        "compiler": subprocess.check_output([args.cc, "--version"], text=True).strip(),
        "flags": kernel.flags, "platform": platform.platform(), "numpy": np.__version__,
        "source_sha256": {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest() for name in SOURCES},
        "volume": volume, "stencil": stencil, "cases": cases, "rates": rates, "passes": passed,
    }
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    for row in rates:
        values = ", ".join(f"{rate:.3f}" for rate in row["providers"]["generated"]["field_l2_rates"])
        print(f'{row["name"]} p{row["degree"]} L2 rates {values}, passes={row["passes"]}')
    print("PASS" if passed else "FAIL")
    return not passed


if __name__ == "__main__":
    raise SystemExit(main())
