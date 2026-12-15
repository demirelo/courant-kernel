#!/usr/bin/env python3
"""Check the two pinned Burgers DG components without advancing a time step."""

import argparse
import ctypes
from dataclasses import dataclass
from fractions import Fraction as Q
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import random
import subprocess
import sys
from tempfile import TemporaryDirectory

from reference import GL2, GL3, GL4, GL8, exact, exact_table, llf, modes, point, quadrature, quadrature_table, trace

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from inventory import CACHE, atomic_write, blob_hash, read_manifest

TOLERANCE = 1e-12
RANDOM_STATE_COUNT = 256
FLAGS = ("-std=c11", "-O3", "-fno-lto", "-ffp-contract=off", "-fno-fast-math")
AXES = ("x", "y")
POINTER = ctypes.POINTER(ctypes.c_double)
DOUBLE = ctypes.c_double
RAW_NAMES = ("physical_left", "physical_right", "speed_minus", "speed_plus",
             "wave_minus", "wave_plus", "fluctuation_minus", "fluctuation_plus")


@dataclass
class Check:
    tests: int = 0
    failures: int = 0
    worst_absolute: float = 0.0
    worst_scaled: float = 0.0
    first_failure: dict | None = None

    def add(self, got, expected, scale, sample):
        self.tests += 1
        limit_scale = max(1.0, float(scale))
        if math.isfinite(got):
            error = abs(got - float(expected))
            self.worst_absolute = max(self.worst_absolute, error)
            self.worst_scaled = max(self.worst_scaled, error / limit_scale)
            failed = error > TOLERANCE * limit_scale
        else:
            failed = True
        if failed:
            self.failures += 1
            if self.first_failure is None:
                self.first_failure = {"sample": sample, "actual": float(got).hex(), "expected": str(expected)}

    def result(self):
        return vars(self) | {"status": "pass" if self.tests and not self.failures else "mismatch"}


class PublicPin:
    def __init__(self, cc, entry, cache, directory, p):
        original = entry.cache_path(cache)
        data = original.read_bytes()
        self.digest = blob_hash(data)
        if self.digest != entry.expected_blob:
            raise ValueError(f"wrong C blob for {entry.variant}")
        # Compile these exact bytes after verification. The adapter includes
        # the pin in an isolated translation unit for this degree.
        source = directory / f"pin_p{p}.c"
        source.write_bytes(data)
        library = directory / f"p{p}.so"
        link = ("-dynamiclib",) if platform.system() == "Darwin" else ("-shared", "-fPIC")
        subprocess.run(
            [cc, *FLAGS, *link, f"-DCK_BURGERS2_PUBLIC_ORDER={p}",
             f'-DCK_BURGERS2_PIN="{source}"', str(HERE / "public_adapter.c"),
             "-lm", "-o", str(library)], check=True, timeout=60,
        )
        mod = ctypes.CDLL(str(library))
        axis = ctypes.c_int
        self.n = (p + 1) ** 2
        for name, result, arguments in (
            ("trace", DOUBLE, (POINTER, axis, axis, DOUBLE)),
            ("face_flux", DOUBLE, (axis, DOUBLE, DOUBLE)),
            ("raw", None, (axis, DOUBLE, DOUBLE, POINTER)),
            ("volume", None, (axis, POINTER, POINTER)),
            ("value", DOUBLE, (POINTER, DOUBLE, DOUBLE)),
        ):
            fn = getattr(mod, f"ck_burgers2_public_p{p}_{name}")
            fn.argtypes = arguments
            fn.restype = result
            setattr(self, name, fn)

    def raw_vector(self, axis, left, right):
        values = (DOUBLE * len(RAW_NAMES))()
        self.raw(axis, left, right, values)
        return tuple(values)

    def volume_vector(self, axis, q):
        out = (DOUBLE * self.n)(*([math.nan] * self.n))
        self.volume(axis, (DOUBLE * self.n)(*q), out)
        return tuple(out)


def states(p):
    count = (p + 1) ** 2
    singles = [(f"mode_{i}", tuple(float(i == j) for j in range(count))) for i in range(count)]
    pairs = [(f"pair_{i}_{j}", tuple(float(k == i or k == j) for k in range(count)))
             for i in range(count) for j in range(i + 1, count)]
    rng = random.Random(8393 + p)
    samples = [(f"random_{i}", tuple(rng.randrange(-128, 129) / 128 for _ in range(count)))
               for i in range(RANDOM_STATE_COUNT)]
    return [("zero", (0.0,) * count), ("negative_constant", (-0.75,) + (0.0,) * (count - 1)),
            *singles, *pairs, *samples]


def point_and_trace_checks(p, public, samples):
    face_nodes = (*[node for node, _ in GL4], -0.75, -0.125, 0.375)
    value_nodes = ((0.25, -0.5), (-0.75, 0.125), (0.1875, 0.875))
    raw = Check()
    transposed = Check()
    faces = {f"{axis}_{side:+}": Check() for axis in AXES for side in (-1, 1)}
    for label, q in samples:
        c_q = (DOUBLE * public.n)(*q)
        scale = sum(abs(x) for x in q)
        for x, y in value_nodes:
            got = public.value(c_q, x, y)
            raw.add(got, point(p, q, x, y), scale, (label, x, y))
            transposed.add(got, point(p, q, y, x), scale, (label, x, y))
        for axis, axis_name in enumerate(AXES):
            for side in (-1, 1):
                for tangent in face_nodes:
                    faces[f"{axis_name}_{side:+}"].add(public.trace(c_q, axis, side, tangent),
                                                        trace(p, q, axis, side, tangent),
                                                        scale, (label, tangent))
    first_mode = samples[3][1]
    c_q = (DOUBLE * public.n)(*first_mode)
    return {"raw_point": raw.result(), "transposed_point": transposed.result(),
            "traces": {face: check.result() for face, check in faces.items()},
            "point_transposition_witness": {"q_1": 1, "xi": "1/4", "eta": "-1/2",
                                            "raw": public.value(c_q, 0.25, -0.5), "expected": "1/4"}}


def face_checks(p, public, samples):
    rng = random.Random(28299 + p)
    couples = [(0.0, 0.0), (0.0, -0.25), (0.5, 0.0), (-1.0, -1.0), (0.75, 0.75),
               (-0.25, 0.5), (0.5, -0.25), (-0.5, 0.5), (0.5, -0.5),
               (-0.5, -0.25), (0.25, 0.5)]
    couples.extend((rng.randrange(-128, 129) / 128, rng.randrange(-128, 129) / 128)
                   for _ in range(256))
    raw = {f"{axis}_{component}": Check() for axis in AXES for component in RAW_NAMES}
    guarded = Check()
    combined = Check()
    zero_cases = []
    for axis, axis_name in enumerate(AXES):
        for k, (left, right) in enumerate(couples):
            want_flux, want_raw = llf(left, right)
            got_raw = public.raw_vector(axis, left, right)
            if left == right == 0.0:
                zero_cases.append({"axis": axis_name, "raw": dict(zip(RAW_NAMES,
                                   (value.hex() for value in got_raw), strict=True)),
                                   "guarded": public.face_flux(axis, left, right)})
            for name, got, expected in zip(RAW_NAMES, got_raw, want_raw, strict=True):
                if expected is not None:
                    raw[f"{axis_name}_{name}"].add(got, expected, abs(expected), (k, left, right))
            guarded.add(public.face_flux(axis, left, right), want_flux,
                        max(abs(left), abs(right)) ** 2, (axis_name, k, left, right))
        for index, (label, left) in enumerate(samples):
            right = samples[(index + 1) % len(samples)][1]
            left_c = (DOUBLE * public.n)(*left)
            right_c = (DOUBLE * public.n)(*right)
            for tangent, _ in GL4:
                want_left = trace(p, left, axis, 1, tangent)
                want_right = trace(p, right, axis, -1, tangent)
                want, _ = llf(want_left, want_right)
                got = public.face_flux(axis, public.trace(left_c, axis, 1, tangent),
                                       public.trace(right_c, axis, -1, tangent))
                scale = max(sum(abs(u) for u in left), sum(abs(u) for u in right)) ** 2
                combined.add(got, want, scale, (axis_name, label, tangent))
    zero_guard_ok = all(record["guarded"] == 0.0 for record in zero_cases)
    zero_raw_ok = all(all(record["raw"][component] not in ("nan", "inf", "-inf")
                          for component in RAW_NAMES) for record in zero_cases)
    return {"raw_nonzero_defined_fields": {name: check.result() for name, check in raw.items()},
            "raw_simultaneous_zero": zero_cases, "raw_riemann_compatible": zero_raw_ok
            and all(not check.failures for check in raw.values()),
            "exact_zero_guard_ok": zero_guard_ok,
            "guarded_flux": guarded.result(), "composed_trace_and_flux": combined.result()}


def fitted_factor(actual, nominal):
    indices = [i for i, (value, _) in enumerate(nominal) if abs(value) > 1e-8]
    if not indices:
        return "inactive" if all(math.isfinite(got) and abs(got) <= TOLERANCE for got in actual) else None
    largest = max(indices, key=lambda i: abs(nominal[i][0]))
    if not math.isfinite(actual[largest]):
        return None
    factor = Q(actual[largest] / nominal[largest][0]).limit_denominator(100)
    if all(math.isfinite(got) and abs(got - float(factor) * value)
           <= TOLERANCE * max(1.0, scale, abs(float(factor)) * scale)
           for got, (value, scale) in zip(actual, nominal, strict=True)):
        return str(factor)
    return None


def explicit_volume_witnesses(p, public):
    n = public.n
    # All sparse inputs and reference values are exact rationals.
    case = ("y_mixed_uses_wrong_coordinate", 1, 3, (0, 1), Q(4, 3), Q(4, 3))
    cases = [case] if p == 1 else [
        ("x_normal_quadratic_weight", 0, 2, (0, 1), Q(4), Q(4)),
        ("x_tangential_linear_weight", 0, 4, (0, 3), Q(4, 3), Q(4, 3)),
        ("x_tangential_degree_six_alias", 0, 7, (6,), Q(4, 35), Q(-1, 25)),
        ("y_tangential_degree_six_alias", 1, 5, (2,), Q(4, 35), Q(-1, 25)),
    ]
    witnesses = []
    for label, axis, ordinal, active, expected, nominal in cases:
        q = tuple(float(i in active) for i in range(n))
        exact_value = exact(q, exact_table(p))[axis][ordinal]
        if exact_value != expected:
            raise AssertionError((label, exact_value, expected))
        raw = public.volume_vector(axis, q)[ordinal]
        witnesses.append({"case": label, "axis": AXES[axis], "mode": modes(p)[ordinal],
                          "unit_input_indices": list(active), "exact_weak": str(expected),
                          "nominal_gauss": str(nominal), "public": raw, "public_hex": raw.hex()})
    if p == 2:
        q = tuple(float(i == 1) for i in range(n))
        raw = public.volume_vector(1, q)[8]
        witnesses.append({"case": "y_quadratic_tangent_wrong_node", "axis": "y", "mode": (2, 2),
                          "unit_input_indices": [1], "exact_weak": "0", "nominal_gauss": "0",
                          "pin_formula": "2/9*sqrt(5/3)", "public": raw, "public_hex": raw.hex()})
    return witnesses


def volume_checks(p, public, samples):
    nominal_table = quadrature_table(p, GL2 if p == 1 else GL3)
    over_table = quadrature_table(p, GL8)
    analytic = exact_table(p)
    data = [(label, [public.volume_vector(axis, q) for axis in range(2)],
             quadrature(q, nominal_table), quadrature(q, over_table), exact(q, analytic))
            for label, q in samples]

    constants = {}
    for value in (-0.75, 0.0, 1.0):
        q = (value,) + (0.0,) * (public.n - 1)
        entries = []
        for axis in range(2):
            interface = public.face_flux(axis, value, value)
            # Normal endpoint difference and tangential integral give four
            # for the degree-one normal mode and zero for all other rows.
            residual = [got - (4 * interface if mode == ((1, 0) if axis == 0 else (0, 1)) else 0)
                        for mode, got in zip(modes(p), public.volume_vector(axis, q), strict=True)]
            entries.append(max(map(abs, residual)))
        constants[str(value)] = entries

    rows = []
    for axis, name in enumerate(AXES):
        for k, mode in enumerate(modes(p)):
            checks = {kind: Check() for kind in ("raw_vs_weak", "raw_vs_nominal_gauss", "nominal_vs_weak",
                                                 "overintegrated_vs_rational", "raw_vs_other_axis_gauss")}
            actual, nominal = [], []
            for label, got, gl, over, rational in data:
                v = got[axis][k]
                g, g_scale = gl[axis][k]
                o, o_scale = over[axis][k]
                r = rational[axis][k]
                swap, swap_scale = gl[1-axis][k]
                actual.append(v)
                nominal.append((g, g_scale))
                checks["raw_vs_weak"].add(v, r, o_scale, label)
                checks["raw_vs_nominal_gauss"].add(v, g, g_scale, label)
                checks["nominal_vs_weak"].add(g, r, o_scale, label)
                checks["overintegrated_vs_rational"].add(o, r, o_scale, label)
                checks["raw_vs_other_axis_gauss"].add(v, swap, swap_scale, label)
            rows.append({"axis": name, "mode": mode, "ordinal": k, "nominal_fitted_factor": fitted_factor(actual, nominal),
                         **{test: check.result() for test, check in checks.items()}})
    evidence = {"rows": rows, "constant_weak_residual_by_axis": constants,
                "witnesses": explicit_volume_witnesses(p, public)}
    if p == 2:
        check = Check()
        node = math.sqrt(3 / 5)
        for (label, q), (_, actual, nominal, _, _) in zip(samples, data, strict=True):
            g, scale = nominal[1][8]
            wrong = 0.5 * point(p, q, -node, 0.0) ** 2
            correct = 0.5 * point(p, q, 0.0, -node) ** 2
            defect = (4 / 9) * (5 / 3) * math.sqrt(5 / 3) * (wrong - correct)
            check.add(actual[1][8], (5 / 3) * g + defect, (5 / 3) * scale + abs(defect), label)
        evidence["y_quadratic_tangent_wrong_node"] = {
            "comparison": "raw vs (5/3)*GL3_y22 + (4/9)*(5/3)*sqrt(5/3)*(F(-s,0)-F(0,-s))",
            "s": "sqrt(3/5)", **check.result(),
        }
    return evidence


def probe(entry, cc, cache, build, p):
    public = PublicPin(cc, entry, cache, build, p)
    samples = states(p)
    traces = point_and_trace_checks(p, public, samples)
    faces = face_checks(p, public, samples)
    volumes = volume_checks(p, public, samples)
    if any(row["overintegrated_vs_rational"]["status"] != "pass" for row in volumes["rows"]):
        raise AssertionError("GL8 reference disagrees with independent rational moments")
    face_adapter_ok = (all(r["status"] == "pass" for r in traces["traces"].values())
                       and all(r["status"] == "pass" for r in faces["raw_nonzero_defined_fields"].values())
                       and faces["exact_zero_guard_ok"]
                       and faces["guarded_flux"]["status"] == "pass"
                       and faces["composed_trace_and_flux"]["status"] == "pass")
    volume_ok = all(row["raw_vs_weak"]["status"] == "pass" for row in volumes["rows"])
    return {"degree": p, "repository": entry.repository, "revision": entry.revision,
            "variant": entry.variant, "source_url": entry.url,
            "git_blob_sha1": entry.expected_blob, "observed_git_blob_sha1": public.digest,
            "modal_state_count": len(samples), "random_state_count": RANDOM_STATE_COUNT,
            "mode_convention": "x-fast i+(p+1)j for P_i(xi)*P_j(eta)",
            "face_adapter_compatible": face_adapter_ok, "volume_compatible": volume_ok,
            "point_and_trace": traces, "riemann_and_face": faces, "volume": volumes}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=CACHE)
    parser.add_argument("--cc", default=os.environ.get("CC", "clang"))
    parser.add_argument("--results", type=Path, default=HERE / "results.json")
    args = parser.parse_args()
    pins, manifest_hash = read_manifest()
    with TemporaryDirectory(prefix="ck-burgers2-probe-") as temp:
        build = Path(temp).resolve()
        rows = []
        for p in (1, 2):
            entry = next(pin for pin in pins if pin.repository == "BurgersEquation"
                         and pin.variant == f"inviscid_burgers_2d_dg_p{p}" and pin.kind == "C")
            rows.append(probe(entry, args.cc, args.cache, build, p))
    result = {"format": 1, "manifest_sha256": manifest_hash, "flags": FLAGS, "tolerance": TOLERANCE,
              "adapter_sha256": hashlib.sha256((HERE / "public_adapter.c").read_bytes()).hexdigest(),
              "adapter_header_sha256": hashlib.sha256((HERE / "public_adapter.h").read_bytes()).hexdigest(),
              "pins": rows}
    atomic_write(args.results, (json.dumps(result, allow_nan=False, indent=2, sort_keys=True) + "\n").encode())
    for row in rows:
        failures = sum(mode["raw_vs_weak"]["status"] != "pass" for mode in row["volume"]["rows"])
        print(f"p{row['degree']}: {row['modal_state_count']} modal states, {failures} volume rows with mismatches, "
              f"guarded face adapter {'pass' if row['face_adapter_compatible'] else 'mismatch'}")
    # Volume failures are evidence in the report. The face gate controls reuse.
    return int(any(not row["face_adapter_compatible"] for row in rows))


if __name__ == "__main__":
    sys.exit(main())
