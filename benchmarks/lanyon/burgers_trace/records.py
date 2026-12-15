"""Check Burgers replay schedules and binary trace records."""

from fractions import Fraction
import hashlib
import math
import struct

import numpy as np


QUANTITIES = ("field", "transfer", "cumulative")
ZERO_MAGNITUDE = np.uint64(0x7fffffffffffffff)
CFL = "0.3"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def bits(value):
    return f"{struct.unpack('<Q', struct.pack('<d', value))[0]:016x}"


def decode(word):
    return struct.unpack("<d", struct.pack("<Q", int(word, 16)))[0]


def field_bytes(field):
    return np.asarray(field, dtype="<f8").tobytes()


def schedule(case, report):
    length, speed, time, cfl = map(float, (case.length, case.speed, case.time, CFL))
    n = case.initial.size
    ideal = Fraction(case.speed) * Fraction(case.time) * n / (Fraction(case.length) * Fraction(CFL))
    steps = max(1, math.ceil(ideal))
    dx, dt = length / n, time / steps
    report_expected = dict(cells=n, steps=steps, periodic=int(case.periodic), length_bits=bits(length),
                           speed_bound_bits=bits(speed), time_bits=bits(time), cfl_bits=bits(cfl),
                           dx_bits=bits(dx), dt_bits=bits(dt), scale_bits=bits(dt / dx))
    expected_keys = set(report_expected) | {"native_solve_transfer_bits", "native_rejection_checks"}
    require(set(report) == expected_keys and all(report[k] == v for k, v in report_expected.items()),
            f"Native schedule for {case.name}/{n} differs from the independently reconstructed plan")
    require(report["native_rejection_checks"] == 8, "Native unchanged-output rejection coverage differs")
    scale = decode(report["scale_bits"])
    ratio = Fraction.from_float(scale) * Fraction.from_float(decode(report["speed_bound_bits"]))
    require(0 < ratio <= Fraction(1, 3), f"{case.name}/{n} exceeds the exact 1/3 CFL bound")
    require(0 < speed <= 1 and 0 < scale < 1 and 0 < dt <= 1, "Fixture outside the stage bounds")
    return {"numerator": ratio.numerator, "denominator": ratio.denominator,
            "above_nominal_decimal": ratio > Fraction(CFL),
            "above_nominal_binary64": ratio > Fraction.from_float(cfl)}


def load(path, n, steps):
    dtype = np.dtype([("step", "<u8"), ("transfer", "<f8"), ("cumulative", "<f8"), ("field", "<f8", n)])
    require(path.stat().st_size == (steps + 1) * dtype.itemsize, "Incomplete or trailing trace data")
    rows = np.memmap(path, dtype=dtype, mode="r", shape=(steps + 1,))
    require(np.array_equal(rows["step"], np.arange(steps + 1)), "Missing, repeated or altered step ordinal")
    for quantity in QUANTITIES:
        require(np.isfinite(rows[quantity]).all(), f"Nonfinite comparison data for {quantity}")
    return rows


def compare(native, lean, initial):
    require(native.shape == lean.shape and native["field"].shape[1:] == initial.shape,
            "Native and Lean trace shapes differ")
    expected_zero = struct.pack("<dd", 0.0, 0.0)
    for trace in (native, lean):
        require(trace[0].tobytes()[8:] == expected_zero + field_bytes(initial), "Invalid step zero payload")
    signs = {}
    for quantity in QUANTITIES:
        a, b = native[quantity].view("<u8"), lean[quantity].view("<u8")
        unequal = a != b
        zeros = ((a & ZERO_MAGNITUDE) == 0) & ((b & ZERO_MAGNITUDE) == 0)
        mismatches = unequal & ~zeros
        if mismatches.any():
            index = tuple(np.argwhere(mismatches)[0])
            raise ValueError(f"Nonzero bit mismatch for {quantity} at {index}: "
                             f"native 0x{int(a[index]):016x}, Lean 0x{int(b[index]):016x}")
        signs[quantity] = {
            "differences": int(np.count_nonzero(unequal)),
            "native_negative_lean_positive": int(np.count_nonzero(unequal & (a != 0))),
            "native_positive_lean_negative": int(np.count_nonzero(unequal & (b != 0))),
        }
    return {"frames": len(native), "field_words": int(native["field"].size),
            "transfer_words": 2 * len(native), "zero_signs": signs, "nonzero_bit_mismatches": 0}
