#!/usr/bin/env python3
"""Verify the AD3 scalar pins, assembled operators, and native solver paths."""
from array import array
import argparse
import ctypes
import hashlib
from itertools import product
import json
import math
import os
from pathlib import Path
import platform
import random
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

from fixture import (AXIS_PAIRS, CONVERGENCE_TIME, TIMING_CAP, amplification, coefficient_bound,
                     continuous_amplification, convergence_fixture, make_config, sampled_fields, timing_fixture)

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent))
from inventory import CACHE, atomic_write, blob_hash, read_manifest

AXES = "xyz"
DOUBLE = ctypes.c_double
SIZE = ctypes.c_size_t
PTR = ctypes.POINTER(DOUBLE)
FLAGS = ("-std=c11", "-O3", "-fno-lto", "-ffp-contract=off", "-fno-fast-math")
POLICIES = {"auto": 0, "direct": 1, "fourier": 2}
OK, INVALID, OVERFLOW, TENSOR, STABILITY, INELIGIBLE, ALLOC, NONFINITE, WORK_LIMIT = range(9)


class Config(ctypes.Structure):
    _fields_ = [("n", SIZE), ("steps", SIZE), ("dt", DOUBLE), ("a", DOUBLE * 3), ("D", DOUBLE * 9)]


class Stats(ctypes.Structure):
    _fields_ = [(name, SIZE) for name in ("steps", "rhs_evaluations", "forward_ffts", "inverse_ffts", "powered_modes")]
    _fields_ += [("dt", DOUBLE), ("auto_threshold", DOUBLE), ("executed", ctypes.c_int), ("reason", ctypes.c_int)]


class Row(ctypes.Structure):
    _fields_ = [("center", DOUBLE), ("minus", DOUBLE * 3), ("plus", DOUBLE * 3), ("cross", DOUBLE * 3)]


def native_config(c):
    return Config(c["n"], c["steps"], c["dt"], (DOUBLE * 3)(*c["a"]), (DOUBLE * 9)(*c["D"]))


def set_function(lib, name, args, result=ctypes.c_int):
    f = getattr(lib, name)
    f.argtypes, f.restype = args, result
    return f


def dimensions(variant):
    prefix = re.sub(r"_dg_p[12]$", "", variant)
    return prefix, int(prefix[-2]), "iso" if "_iso_" in prefix else "full"


def expected_variants():
    return {f"advection_diffusion_{kind}_{n}d{suffix}" for kind in ("iso", "full")
            for n in (1, 2, 3) for suffix in (("", "_dg_p1", "_dg_p2") if n < 3 else ("",))}


class Native:
    def __init__(self, cc, cache, build):
        pins, self.manifest_digest = read_manifest()
        relevant = [e for e in pins if e.kind == "C" and e.repository == "AdvectionDiffusion"
                    and e.variant.startswith("advection_diffusion_")]
        if {e.variant for e in relevant} != expected_variants() or len(relevant) != len(expected_variants()):
            raise ValueError("incorrect pinned AD3 inventory")
        self.entries = sorted(relevant, key=lambda e: e.variant)
        flags = FLAGS + (("-mcpu=apple-m4",) if platform.system() == "Darwin" and platform.machine() == "arm64" else ())
        self.cc_version = subprocess.check_output((cc, "--version"), text=True).splitlines()
        self.flags = flags
        objects = []
        for entry in self.entries:
            pre, dim, kind = dimensions(entry.variant)
            raw = entry.cache_path(cache).read_bytes()
            if blob_hash(raw) != entry.expected_blob:
                raise ValueError(f"incorrect C pin digest for {entry.variant}")
            source = build / (entry.variant + ".c")
            source.write_bytes(raw)
            obj = build / (entry.variant + ".o")
            tag = kind if dim == 3 else entry.variant
            macros = (f"-DCK_AD3_TAG={tag}", f"-DCK_AD3_PIN_PREFIX={pre}", f"-DCK_AD3_DIM={dim}",
                      f"-DCK_AD3_ISOTROPIC={int(kind == 'iso')}", f'-DCK_AD3_PIN="{source}"')
            subprocess.run((cc, *flags, *macros, "-I", str(ROOT / "solver"), "-c",
                            str(HERE / "public_adapter.c"), "-o", str(obj)), check=True)
            objects.append(str(obj))
        for module in (ROOT / "solver/ck_ad3.c", ROOT / "solver/ck_ad3_fourier.c", HERE / "test_memory.c"):
            obj = build / (module.stem + ".o")
            overrides = ("-Dmalloc=ck_ad3_test_malloc", "-Dfree=ck_ad3_test_free") if module.parent.name == "solver" else ()
            subprocess.run((cc, *flags, *overrides, "-c", str(module), "-o", str(obj)), check=True)
            objects.append(str(obj))
        libpath = build / "ad3.so"
        link = "-dynamiclib" if platform.system() == "Darwin" else "-shared"
        subprocess.run((cc, link, *objects, "-lm", "-o", str(libpath)), check=True)
        self.lib = ctypes.CDLL(str(libpath))
        self.solve = set_function(self.lib, "ck_ad3_solve", (ctypes.POINTER(Config), ctypes.c_int, PTR, PTR,
                                                           ctypes.POINTER(Stats)))
        self.reset = set_function(self.lib, "ck_ad3_test_memory_reset", (SIZE,), None)
        self.peak = set_function(self.lib, "ck_ad3_test_peak_bytes", (), SIZE)
        self.live = set_function(self.lib, "ck_ad3_test_live_bytes", (), SIZE)
        self.allocations = set_function(self.lib, "ck_ad3_test_allocations", (), SIZE)

    def public(self, kind, name, args):
        return set_function(self.lib, f"ck_ad3_public_{kind}_{name}", (ctypes.POINTER(Config), *args))

    def apply(self, provider, cfg, initial, kind, out=None, source=None, fail_allocation=0):
        if source is None:
            source = (DOUBLE * len(initial)).from_buffer(initial)
        if out is None:
            out = array("d", [19.375]) * len(initial)
        target = (DOUBLE * len(out)).from_buffer(out) if isinstance(out, array) else out
        cfg_c = native_config(cfg)
        stats = Stats()
        impulse_count = SIZE()
        self.reset(fail_allocation)
        if provider in POLICIES:
            status = self.solve(ctypes.byref(cfg_c), POLICIES[provider], source, target, ctypes.byref(stats))
        elif provider == "public_derived":
            fn = self.public(kind, "solve_counted", (PTR, PTR, ctypes.POINTER(Stats), ctypes.POINTER(SIZE)))
            status = fn(ctypes.byref(cfg_c), source, target, ctypes.byref(stats), ctypes.byref(impulse_count))
        else:
            fn = self.public(kind, "raw_solve", (PTR, PTR, ctypes.POINTER(Stats)))
            status = fn(ctypes.byref(cfg_c), source, target, ctypes.byref(stats))
        meta = {key: getattr(stats, key) for key, _ in Stats._fields_}
        meta.update(status=status, public_setup_impulses=impulse_count.value, peak_heap_bytes=self.peak(),
                    live_heap_bytes_after=self.live(), allocation_attempts=self.allocations())
        return out, meta


def cell_index(point, n):
    return sum((coordinate % n) * n ** axis for axis, coordinate in enumerate(point))


def grid_index(index, n, dimension):
    return tuple(index // n ** axis % n for axis in range(dimension))


def shift(point, axis, amount):
    return tuple(value + (amount if axis == i else 0) for i, value in enumerate(point))


def take(values, n, point):
    return values[cell_index(point, n)]


def face_inputs(values, n, dimension, axis, left):
    right = shift(left, axis, 1)
    neighbors = tuple(take(values, n, shift(side, t, step))
                      for t in range(dimension) if t != axis for side in (left, right) for step in (-1, 1))
    return (take(values, n, left), take(values, n, right), *neighbors)


def public_face_expected(s, n, a, D, dimension, axis):
    gradient = []
    idx = 2
    for t in range(dimension):
        if axis == t:
            gradient.append(n * (s[1] - s[0]))
        else:
            gradient.append((n / 4) * math.fsum((s[idx + 1], -s[idx], s[idx + 3], -s[idx + 2])))
            idx += 4
    diffusive = math.fsum(D[3 * axis + j] * grad for j, grad in enumerate(gradient))
    return (*gradient, a[axis] * s[0], a[axis] * s[1], diffusive)


def row_delta(cfg, values, dimension):
    """Independent cell stencil from centered difference definitions."""
    n, D, a, dt = (cfg[k] for k in ("n", "D", "a", "dt"))
    result = array("d")
    for index, center in enumerate(values):
        point = grid_index(index, n, dimension)
        terms = []
        for i in range(dimension):
            lower = take(values, n, shift(point, i, -1))
            upper = take(values, n, shift(point, i, 1))
            terms.append(D[4 * i] * n * n * math.fsum((lower, upper, -2 * center)))
            terms.append(-a[i] * n * (upper - lower) / 2)
        for i, j in AXIS_PAIRS:
            if j < dimension and (weight := D[3 * i + j] + D[3 * j + i]):
                terms.append(weight * n * n * math.fsum(
                    si * sj * take(values, n, shift(shift(point, i, si), j, sj))
                    for si, sj in product((-1, 1), repeat=2)) / 4)
        result.append(dt * math.fsum(terms))
    return result


def independent_repeat(cfg, state):
    u = state
    for _ in range(cfg["steps"]):
        raw = row_delta(cfg, u, 3)
        q1 = array("d", (v + d for v, d in zip(u, raw, strict=True)))
        raw = row_delta(cfg, q1, 3)
        q2 = array("d", (math.fsum((0.75 * z, 0.25 * v, 0.25 * d))
                         for z, v, d in zip(u, q1, raw, strict=True)))
        raw = row_delta(cfg, q2, 3)
        u = array("d", (math.fsum((z / 3, (2 / 3) * v, (2 / 3) * d))
                        for z, v, d in zip(u, q2, raw, strict=True)))
    return u


def max_error(a, b):
    return max(abs(x - y) for x, y in zip(a, b, strict=True))


def output_finite(values):
    return all(map(math.isfinite, values))


def grid_cases(n, d):
    count = n ** d
    impulse = array("d", [0.0]) * count
    impulse[cell_index((0,) * d, n)] = 1.0
    rng = random.Random(60787 + d)
    dense = array("d", (rng.randint(-1024, 1024) / 1024 for _ in range(count)))
    modal = array("d", (0.25 * math.cos(math.tau * sum(k * (x + 0.5)
                                                     for k, x in zip((1, -1, 2), grid_index(i, n, d))) / n)
                        for i in range(count)))
    return {"seam_impulse": impulse, "dense_signed": dense, "mixed_mode": modal}


def pin_checks(native):
    output = []
    for entry in native.entries:
        _, d, kind = dimensions(entry.variant)
        cfg = make_config(8, 1, kind)
        n = cfg["n"]
        tag = kind if d == 3 else entry.variant
        pin = native.public(tag, "face", (ctypes.c_int, PTR, PTR))
        c_cfg = native_config(cfg)
        face_slots = 4 * d - 2
        s_array = DOUBLE * face_slots
        raw = (DOUBLE * (d + 3))()
        axis_records = [{"axis": AXES[axis], "face_calls": 0, "seam_calls": 0, "basis_impulses": face_slots,
                         "max_field_error": [0.0] * (d + 3)} for axis in range(d)]

        def compare_face(axis, states, seam):
            status = pin(ctypes.byref(c_cfg), axis, s_array(*states), raw)
            want = public_face_expected(states, n, cfg["a"], cfg["D"], d, axis)
            if status != OK or not output_finite(raw):
                raise AssertionError((entry.variant, axis, states, status))
            details = axis_records[axis]
            details["face_calls"] += 1
            details["seam_calls"] += int(seam)
            for k, (got, ref) in enumerate(zip(raw, want, strict=True)):
                difference = abs(got - ref)
                if difference > 1e-12 * max(1, abs(ref)):
                    raise AssertionError((entry.variant, axis, states, k, got, ref))
                details["max_field_error"][k] = max(difference, details["max_field_error"][k])
            return (raw[d + 2] - 0.5 * raw[d] - 0.5 * raw[d + 1]) * cfg["dt"] * n

        for axis in range(d):
            for slot in range(face_slots):
                compare_face(axis, tuple(float(i == slot) for i in range(face_slots)), False)
        case_rows = []
        for sample, values in grid_cases(n, d).items():
            assembled = array("d", [0.0]) * len(values)
            for i in range(len(values)):
                left = grid_index(i, n, d)
                for axis in range(d):
                    j = cell_index(shift(left, axis, 1), n)
                    given = face_inputs(values, n, d, axis, left)
                    term = compare_face(axis, given, left[axis] == n - 1)
                    assembled[i] += term
                    assembled[j] -= term
            expected = row_delta(cfg, values, d)
            err = max_error(assembled, expected)
            if d == 3:
                native_rhs = native.public(tag, "raw_delta", (PTR, PTR))
                raw_assembled = array("d", [0]) * len(values)
                status = native_rhs(ctypes.byref(c_cfg), (DOUBLE * len(values)).from_buffer(values),
                                    (DOUBLE * len(values)).from_buffer(raw_assembled))
                if status or max_error(raw_assembled, expected) > 1e-12:
                    raise AssertionError((entry.variant, sample, status))
            if err > 1e-12:
                raise AssertionError((entry.variant, sample, err))
            case_rows.append({"case": sample, "cells": len(values), "max_scaled_row_error": err})
        output.append({"variant": entry.variant, "revision": entry.revision, "git_blob_sha1": entry.expected_blob,
                       "dimension": d, "face_axes": axis_records, "row_cases": case_rows})
    return output


def require_solve(data, meta, cfg, original, expected, provider):
    if meta["status"] or meta["steps"] != cfg["steps"] or meta["dt"] != cfg["dt"]:
        raise AssertionError((provider, cfg, meta))
    if meta["executed"] == 1:
        if meta["rhs_evaluations"] != 3 * cfg["steps"] or any(meta[k] for k in ("forward_ffts", "inverse_ffts", "powered_modes")):
            raise AssertionError((provider, meta))
    elif meta["executed"] == 2:
        if (meta["forward_ffts"], meta["inverse_ffts"], meta["powered_modes"], meta["rhs_evaluations"]) != (
                1, 1, len(original), 0):
            raise AssertionError((provider, meta))
    else:
        raise AssertionError((provider, meta))
    if provider == "public_derived" and meta["public_setup_impulses"] != 27:
        raise AssertionError(("public row was not rebuilt", meta))
    if provider in ("direct", "fourier") and meta["executed"] != POLICIES[provider]:
        raise AssertionError((provider, meta))
    if meta["live_heap_bytes_after"] or meta["peak_heap_bytes"] > 128 * len(original) + 65536:
        raise AssertionError((provider, "workspace", meta))
    if not output_finite(data):
        raise AssertionError((provider, "nonfinite values"))
    mean = abs(math.fsum(data) - math.fsum(original)) / len(original)
    error = max_error(data, expected)
    if error > 1e-9 * max(1, max(map(abs, original))) or mean > 1e-11:
        raise AssertionError((provider, cfg, error, mean))
    return meta | {"max_final_error": error, "mean_drift": mean}


def solve_series(native, name, cfg, original, expected, kind, providers):
    before = hashlib.sha256(original.tobytes()).hexdigest()
    results = {}
    for provider in providers:
        data, meta = native.apply(provider, cfg, original, kind)
        results[provider] = require_solve(data, meta, cfg, original, expected, provider) | {
            "output_sha256": hashlib.sha256(data.tobytes()).hexdigest()}
        if hashlib.sha256(original.tobytes()).hexdigest() != before:
            raise AssertionError((name, provider, "input changed"))
    return {"case": name, "tensor": kind, "config": cfg, "initial_sha256": before,
            "reference_sha256": hashlib.sha256(expected.tobytes()).hexdigest(), "paths": results}


def small_solve_suite(native):
    results = []
    for kind in ("iso", "full"):
        cfg = make_config(8, 5, kind)
        n = cfg["n"]
        choices = grid_cases(n, 3)
        original = array("d", [0.25]) * (n ** 3)
        choices["constant"] = original
        for label, original in choices.items():
            expected = independent_repeat(cfg, original)
            results.append(solve_series(native, label, cfg, original, expected, kind,
                                        ("direct", "fourier", "public_raw", "public_derived")))
        cfg, original, expected = timing_fixture(8, 5, kind)
        results.append(solve_series(native, "independent_fourier_modes", cfg, original, expected, kind,
                                    ("direct", "fourier", "public_raw", "public_derived")))
        high = array("d", ((-1.0) ** sum(grid_index(i, n, 3)) for i in range(n ** 3)))
        high_gain = amplification(cfg, (n // 2,) * 3).real
        expected = array("d", (x * high_gain for x in high))
        results.append(solve_series(native, "high_frequency", cfg, high, expected, kind,
                                    ("direct", "fourier", "public_raw", "public_derived")))
    for n, k, want in ((8, 1, 1), (8, 48, 2), (10, 48, 1)):
        cfg, original, expected = timing_fixture(n, k, "full")
        result = solve_series(native, "auto_policy", cfg, original, expected, "full", ("auto",))
        if result["paths"]["auto"]["executed"] != want:
            raise AssertionError(("wrong auto policy", n, k))
        results.append(result)
    cfg, original, expected = timing_fixture(8, 5, "full")
    D = cfg["D"]
    transposed = tuple(D[3 * j + i] for i, j in product(range(3), repeat=2))
    skewed = list(D)
    skewed[1] += 1 / 128
    skewed[3] -= 1 / 128
    for label, changed in (("transpose_invariance", transposed), ("skew_invariance", tuple(skewed))):
        results.append(solve_series(native, label, cfg | {"D": changed}, original, expected, "full",
                                    ("direct", "fourier", "public_raw", "public_derived")))
    return results


def diffusion_fixture(n, kind):
    cfg = make_config(n, 1, kind)
    cfg["a"] = (0.0, 0.0, 0.0)
    cfg["steps"] = math.ceil(CONVERGENCE_TIME * coefficient_bound(n, cfg["a"], cfg["D"]) / TIMING_CAP)
    cfg["dt"] = CONVERGENCE_TIME / cfg["steps"]
    mode = (1, 1, 1)
    x = math.pi / n
    amplitude = -1j * (math.sin(x) / x) ** 3
    solved = amplitude * continuous_amplification(cfg, mode, CONVERGENCE_TIME)
    first, last = sampled_fields(n, [(mode, amplitude, solved)], 0.0)
    return cfg, first, last


def convergence(native):
    rows = []
    for kind in ("iso", "full"):
        for name, fixture in (("advection_diffusion", convergence_fixture), ("diffusion_only", diffusion_fixture)):
            prev = {}
            for n in (8, 16, 32):
                cfg, original, exact = fixture(n, kind)
                mode = (1, -1, 1) if name == "advection_diffusion" else (1, 1, 1)
                width = math.pi / n
                amp = -1j * (math.sin(width) / width) ** 3
                _, discrete = sampled_fields(n, [(mode, amp, amp * amplification(cfg, mode))], 0.0)
                result = {"tensor": kind, "case": name, "n": n, "steps": cfg["steps"], "dt": cfg["dt"],
                          "paths": {}}
                for provider in ("direct", "fourier", "public_raw", "public_derived"):
                    data, meta = native.apply(provider, cfg, original, kind)
                    previous = prev.get(provider)
                    l2 = math.sqrt(math.fsum((x - y) ** 2 for x, y in zip(data, exact, strict=True)) / len(data))
                    order = math.log2(previous / l2) if previous is not None else None
                    prev[provider] = l2
                    stats = require_solve(data, meta, cfg, original, discrete, provider)
                    if order is not None and order < 1.7:
                        raise AssertionError((kind, name, provider, n, order))
                    result["paths"][provider] = stats | {"l2": l2, "order": order}
                rows.append(result)
    return rows


def invalid_controls(native):
    cfg, data, _ = timing_fixture(8, 1, "full")
    zero_diag = list(cfg["D"])
    zero_diag[0] = 0.0
    indefinite = list(cfg["D"])
    indefinite[1] = indefinite[3] = 2.0
    sizes = (1 << (8 * ctypes.sizeof(SIZE))) - 1
    cases = [
        ("zero_steps", cfg | {"steps": 0}, data, INVALID),
        ("nonpositive_dt", cfg | {"dt": -cfg["dt"]}, data, INVALID),
        ("nonfinite_dt", cfg | {"dt": math.inf}, data, NONFINITE),
        ("zero_tensor_diagonal", cfg | {"D": zero_diag}, data, TENSOR),
        ("indefinite_symmetric_part", cfg | {"D": indefinite}, data, TENSOR),
        ("stability_limit", cfg | {"dt": 2 * cfg["dt"]}, data, STABILITY),
        ("grid_too_small", cfg | {"n": 3}, data, INVALID),
        ("excess_steps", cfg | {"steps": (1 << 24) + 1}, data, WORK_LIMIT),
        ("size_overflow", cfg | {"n": sizes}, data, OVERFLOW),
        ("cell_count_cap", cfg | {"n": 257}, data, WORK_LIMIT),
    ]
    for label, bad in (("max_double", sys.float_info.max), ("nan_input", math.nan), ("infinite_input", math.inf)):
        bad_data = array("d", data)
        bad_data[0] = bad
        cases.append((label, cfg, bad_data, NONFINITE))
    results = []
    for name, bad_cfg, original, expected in cases:
        paths = {}
        for provider in ("direct", "fourier", "public_derived", "public_raw"):
            out, meta = native.apply(provider, bad_cfg, original, "full")
            unchanged = all(v == 19.375 for v in out)
            if meta["status"] != expected or not unchanged or meta["allocation_attempts"]:
                raise AssertionError((provider, name, expected, meta, unchanged))
            paths[provider] = meta | {"untouched_output": unchanged}
        results.append({"case": name, "paths": paths})
    out, meta = native.apply("fourier", make_config(10, 1, "full"), data, "full")
    if meta["status"] != INELIGIBLE or not all(v == 19.375 for v in out):
        raise AssertionError(("forced ineligible grid", meta))
    results.append({"case": "forced_ineligible_grid", "paths": {"fourier": meta | {"untouched_output": True}}})
    big_cfg = make_config(128, (1 << 11) + 1, "full")
    for provider in ("direct", "public_raw", "public_derived"):
        out, status = native.apply(provider, big_cfg, data, "full")
        if status["status"] != WORK_LIMIT or any(v != 19.375 for v in out):
            raise AssertionError(("repeated work cap", provider, status))
        results.append({"case": "repeated_work_cap", "paths": {provider: status | {"untouched_output": True}}})
    return results


def alias_and_fallback(native):
    results = []
    cfg, initial, expected = timing_fixture(8, 48, "full")
    for provider in ("direct", "fourier", "public_derived", "public_raw"):
        size = len(initial)
        buffer = (DOUBLE * (size + 1))(*initial)
        partially_overlapping_output = ctypes.cast(ctypes.byref(buffer, ctypes.sizeof(DOUBLE)), PTR)
        data, meta = native.apply(provider, cfg, initial, "full", out=partially_overlapping_output, source=buffer)
        actual = array("d", data[:size])
        stats = require_solve(actual, meta, cfg, initial, expected, provider)
        results.append({"case": "partially_overlapping_buffers", "provider": provider, **stats})
    data, meta = native.apply("auto", cfg, initial, "full", fail_allocation=1)
    stats = require_solve(data, meta, cfg, initial, expected, "auto")
    if meta["reason"] != 5 or meta["executed"] != 1 or meta["allocation_attempts"] != 2:
        raise AssertionError(("wrong fallback", meta))
    results.append({"case": "injected_first_allocation_failure", "provider": "auto", **stats})
    data, meta = native.apply("fourier", cfg, initial, "full", fail_allocation=1)
    untouched = all(v == 19.375 for v in data)
    if meta["status"] != ALLOC or not untouched or meta["live_heap_bytes_after"]:
        raise AssertionError(("forced allocation failure", meta))
    results.append({"case": "injected_first_allocation_failure", "provider": "fourier",
                    "untouched_output": untouched, **meta})
    return results


def probe_rows(native):
    rows = []
    for kind, n in product(("iso", "full"), (8, 10, 32, 64)):
        cfg = make_config(n, 1, kind)
        cc = native_config(cfg)
        fn = native.public(kind, "probe", (ctypes.POINTER(Row), ctypes.POINTER(SIZE)))
        row, count = Row(), SIZE()
        status = fn(ctypes.byref(cc), ctypes.byref(row), ctypes.byref(count))
        D, a, dt = cfg["D"], cfg["a"], cfg["dt"]
        expected = (-2 * dt * n * n * sum(D[4 * i] for i in range(3)),
                    *(dt * (n * n * D[4 * i] + n * a[i] / 2) for i in range(3)),
                    *(dt * (n * n * D[4 * i] - n * a[i] / 2) for i in range(3)),
                    *(dt * n * n * (D[3 * i + j] + D[3 * j + i]) / 4 for i, j in AXIS_PAIRS))
        got = (row.center, *row.minus, *row.plus, *row.cross)
        error = max_error(got, expected)
        if status or count.value != 27 or error > 1e-12:
            raise AssertionError(("probe_row", kind, n, status, count.value, error))
        rows.append({"tensor": kind, "n": n, "setup_impulses": count.value, "public_face_calls": 6 * count.value,
                     "max_coeff_error": error})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=CACHE)
    parser.add_argument("--cc", default=os.environ.get("CC", "clang"))
    parser.add_argument("--results", type=Path, default=HERE / "accuracy.json")
    parser.add_argument("--timing-fixtures", action="store_true",
                        help="also verify all 16 timing inputs without measuring elapsed time")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="ck-ad3-audit-") as temp:
        native = Native(args.cc, args.cache, Path(temp).resolve())
        result = {"format": 1, "manifest_sha256": native.manifest_digest, "compile_flags": native.flags,
                  "compiler_version": native.cc_version, "python_version": platform.python_version(),
                  "pin_checks": pin_checks(native),
                  "public_row_probes": probe_rows(native), "small_solve_suite": small_solve_suite(native),
                  "invalid_controls": invalid_controls(native), "alias_and_fallback": alias_and_fallback(native),
                  "convergence": convergence(native)}
        if args.timing_fixtures:
            result["timing_input_checks"] = []
            for n, k, kind in product((32, 64), (1, 4, 16, 64), ("iso", "full")):
                cfg, initial, expected = timing_fixture(n, k, kind)
                result["timing_input_checks"].append(
                    solve_series(native, "frozen_timing_fixture", cfg, initial, expected, kind,
                                 ("direct", "fourier", "public_derived")))
    result["source_sha256"] = {
        name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
        for name in ("solver/ck_ad3.c", "solver/ck_ad3.h", "solver/ck_ad3_internal.h", "solver/ck_ad3_fourier.c",
                     "benchmarks/lanyon/ad3/fixture.py", "benchmarks/lanyon/ad3/public_adapter.c",
                     "benchmarks/lanyon/ad3/public_adapter.h", "benchmarks/lanyon/ad3/test_memory.c",
                     "benchmarks/lanyon/ad3/verify.py")
    }
    atomic_write(args.results, (json.dumps(result, allow_nan=False, indent=2, sort_keys=True) + "\n").encode())
    print(f"{len(result['pin_checks'])} pins, {len(result['convergence'])} convergence rows, wrote {args.results}")


if __name__ == "__main__":
    main()
