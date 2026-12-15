"""Read and compare complete native and Lean Maxwell trace records."""

from fractions import Fraction
import hashlib
import math
import struct

import numpy as np

from fixtures import COMPONENTS


ZERO_MAGNITUDE = np.uint64(0x7fffffffffffffff)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def file_digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def bits(value):
    return struct.unpack("<Q", struct.pack("<d", value))[0]


def field_bytes(values):
    return np.ascontiguousarray(values, dtype="<f8").tobytes()


def schedule(report, n, time_text, cfl_text):
    actual_time, actual_cfl = float(time_text), float(cfl_text)
    ideal = 2 * n * Fraction(time_text) / Fraction(cfl_text)
    steps = math.ceil(ideal)
    dt = actual_time / steps
    scale = dt * n
    require(0 < 2 * scale <= actual_cfl, "Fixture's mathematical step count violates the binary64 CFL limit")
    expected = {"n": n, "steps": steps, "observer_frames": steps + 1, "dt_bits": f"{bits(dt):016x}",
                "scale_bits": f"{bits(scale):016x}", "cfl_bits": f"{bits(2 * scale):016x}",
                "time_bits": f"{bits(actual_time):016x}", "cfl_limit_bits": f"{bits(actual_cfl):016x}"}
    require(report == expected, f"Observed time plan differs from the checked schedule: {report}")
    return steps, scale


def finite_bound(initial, steps):
    require(np.all(np.isfinite(initial)), "Fixture is nonfinite")
    # For a stage starting with max(1, |q|) <= M, characteristic values
    # are bounded by 2M and decoded traces by 4M. Each fluctuation and
    # within-cell term is bounded by 8M. With scale <= 0.2, an unsplit
    # Euler stage is bounded by 16M after allowing for binary64 rounding.
    # Two stages and the half-weighted blend fit within a factor 256.
    exponent = math.frexp(max(1., float(np.max(np.abs(initial)))))[1] + 8 * steps
    require(exponent <= 990, "Fixture exceeded the conservative intermediate exponent bound")
    return {"starting_max_abs": float(np.max(np.abs(initial))), "euler_growth_bound": 16,
            "upper_bound_binary_exponent": exponent}


def load(path, n, steps):
    dtype = np.dtype([("step", "<u8"), ("field", "<f8", (n, n, len(COMPONENTS)))])
    require(path.stat().st_size == (steps + 1) * dtype.itemsize, f"Incomplete or trailing trace data: {path.name}")
    frames = np.memmap(path, dtype=dtype, mode="r", shape=(steps + 1,))
    require(np.array_equal(frames["step"], np.arange(steps + 1)), f"Missing, repeated or altered step ordinal: {path.name}")
    require(np.isfinite(frames["field"]).all(), f"Nonfinite comparison state: {path.name}")
    return frames["field"]


def compare(native, lean, initial):
    require(native.shape == lean.shape and native.shape[1:] == initial.shape, "Trace field shapes differ")
    require(field_bytes(native[0]) == field_bytes(initial) == field_bytes(lean[0]), "Step zero differs from the fixture")
    by_step = []
    for step, (c, l) in enumerate(zip(native, lean, strict=True)):
        c_words, l_words = c.view("<u8"), l.view("<u8")
        differs = c_words != l_words
        zeros = ((c_words & ZERO_MAGNITUDE) == 0) & ((l_words & ZERO_MAGNITUDE) == 0)
        mismatch = differs & ~zeros
        if mismatch.any():
            y, x, component = tuple(np.argwhere(mismatch)[0])
            index = y, x, component
            raise ValueError(f"Nonzero bit mismatch at step {step}, y={y}, x={x}, {COMPONENTS[component]} "
                             f"(native 0x{int(c_words[index]):016x}, Lean 0x{int(l_words[index]):016x})")
        zero_diffs = differs & zeros
        native_negative = int(np.count_nonzero(zero_diffs & (c_words != 0)))
        by_step.append({"step": step, "native_negative_lean_positive": native_negative,
                        "native_positive_lean_negative": int(np.count_nonzero(zero_diffs)) - native_negative,
                        "native_field_sha256": digest(field_bytes(c)), "lean_field_sha256": digest(field_bytes(l))})
    return {"frames_compared": len(by_step), "words_compared": int(native.size), "nonzero_bit_mismatches": 0,
            "zero_sign_differences": sum(row["native_negative_lean_positive"] + row["native_positive_lean_negative"]
                                         for row in by_step), "frames": by_step}
