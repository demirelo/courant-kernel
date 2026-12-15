#!/usr/bin/env python3
"""Replay emitted matrix-wave C stages against an independent Lean Float interpreter."""

import argparse
import ctypes as ct
from dataclasses import dataclass, replace
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import random
import re
import shlex
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[1]
LEAN = Path("Tests/MatrixWaveDeployment.lean")
FP_FLAGS = ("-O3", "-fno-fast-math", "-ffp-contract=off")
C_FLAGS = ("-std=c11", *FP_FLAGS, "-Wall", "-Wextra", "-Wpedantic", "-Werror")
LEAN_FLAGS = ("-DwarningAsError=true",)
PHASES = ("initial", "euler1", "euler2", "ssprk2")
RATIONAL_ENTRY = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]+)?|[0-9]+/[1-9][0-9]*)")
MUTATIONS = {
    "sign": "signed-pair",
    "internal": "signed-pair",
    "direction": "noncommuting",
    "mixed": "equal-speed-singles",
    "order": "full-mantissa-unequal",
    "left_right": "noncommuting",
    "scale_swap": "full-mantissa-unequal",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def words(values):
    return struct.pack(f"<{len(values)}d", *values)


def bits(value):
    return struct.unpack("<Q", struct.pack("<d", value))[0]


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, f"Duplicate specification key {key}")
        result[key] = value
    return result


def reject_floating_entry(token):
    raise ValueError(f"Use an integer or rational string for {token}")


def read_matrices(specification):
    """Read the exact public matrix entries, independently of the compiler."""
    require(len(specification) <= 16_384, "Matrix JSON exceeds the size limit")
    data = json.loads(specification, object_pairs_hook=unique_object, parse_float=reject_floating_entry,
                      parse_constant=reject_floating_entry)
    require(type(data) is dict and set(data) == {"version", "matrices"} and type(data["version"]) is int
            and data["version"] == 1, "Expected a version 1 matrix specification")
    matrices = data["matrices"]
    require(type(matrices) is list and len(matrices) in (1, 2), "Expected one or two matrices")
    require(type(matrices[0]) is list and 1 <= len(matrices[0]) <= 6, "Expected one to six components")
    n = len(matrices[0])
    result = []
    for axis in matrices:
        require(type(axis) is list and len(axis) == n
                and all(type(row) is list and len(row) == n for row in axis), "Matrix dimensions differ")
        parsed = []
        for row in axis:
            require(all(type(entry) is int or (type(entry) is str and len(entry) <= 128
                                               and RATIONAL_ENTRY.fullmatch(entry)) for entry in row),
                    "Expected exact matrix entries as integers or rational strings")
            exact = tuple(Fraction(entry) for entry in row)
            require(all(entry in (-1, 0, 1) for entry in exact), "Expected matrix entries in {-1,0,1}")
            parsed.append(tuple(map(int, exact)))
        require(all(sum(v != 0 for v in row) <= 1 for row in parsed)
                and all(parsed[i][j] == parsed[j][i] for i in range(n) for j in range(n)),
                "Expected symmetric signed partial permutation")
        result.append(tuple(parsed))
    return tuple(result)


def parse_scale(argument):
    try:
        exact = Fraction(argument)
        value = float(exact)
    except (ValueError, OverflowError, ZeroDivisionError) as error:
        raise argparse.ArgumentTypeError("Expected a finite exactly representable binary64 scale") from error
    if not math.isfinite(value) or Fraction(value) != exact:
        raise argparse.ArgumentTypeError("Scale is not exactly representable as binary64")
    return -0.0 if exact == 0 and argument.lstrip().startswith("-") else value


@dataclass(frozen=True)
class Case:
    label: str
    specification: bytes
    nx: int
    ny: int
    steps: int
    sx: float
    sy: float
    initial: tuple

    def validate(self):
        matrices = read_matrices(self.specification)
        n = len(matrices[0])
        require(all(type(v) is int for v in (self.nx, self.ny, self.steps))
                and self.nx > 0 and self.ny > 0 and self.steps >= 0,
                "Expected positive grid dimensions and a nonnegative step count")
        require(math.isfinite(self.sx) and math.isfinite(self.sy)
                and 0.0 <= self.sx and 0.0 <= self.sy
                and Fraction(self.sx) + Fraction(self.sy) <= Fraction(1, 2),
                "Expected finite nonnegative scales with sum at most 1/2")
        require(len(matrices) == 2 or (self.ny == 1 and self.sy == 0.0),
                "A one-dimensional case must use ny=1 and scale-y=0")
        require(len(self.initial) == n * self.nx * self.ny, "Wrong number of input values")
        require(len(self.initial) * (1 + 3 * self.steps) <= 2**24, "Replay exceeds the trace size limit")
        require(all(math.isfinite(v) for v in self.initial), "Expected finite input")
        return matrices

    def lean_input(self):
        matrices = self.validate()
        n = len(matrices[0])
        header = struct.pack("<7Q", len(matrices), self.nx, self.ny, n, self.steps, bits(self.sx), bits(self.sy))
        entries = b"".join(struct.pack("<q", v) for axis in matrices for row in axis for v in row)
        return header + entries + words(self.initial)


def dyadic_inputs(count, seed):
    rng = random.Random(seed)
    return tuple(rng.randrange(-64, 65) / 32 for _ in range(count))


def full_mantissa_inputs(count, seed):
    rng = random.Random(seed)
    # Keep the least significant mantissa bit set and span several binary exponents.
    # These small finite values still force rounding in the stencil.
    return tuple(math.ldexp(((1 << 52) | rng.getrandbits(52) | 1)
                           * (-1 if rng.getrandbits(1) else 1), rng.randrange(-56, -49))
                 for _ in range(count))


def synthetic_cases():
    diagonal = ((1, 0, 0), (0, -1, 0), (0, 0, 0))
    pair = ((0, -1, 0), (-1, 0, 0), (0, 0, 0))
    cross = ((0, 0, 1), (0, -1, 0), (1, 0, 0))
    two_pairs = ((0, 1, 0, 0), (1, 0, 0, 0), (0, 0, 0, -1), (0, 0, -1, 0))
    repeated = ((1, 0, 0, 0), (0, -1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 0))
    zero = ((0, 0, 0), (0, 0, 0), (0, 0, 0))
    order, signs = (2, 0, 1), (-1, 1, -1)
    changed = tuple(tuple(tuple(signs[i] * signs[j] * axis[order[i]][order[j]] for j in range(3))
                          for i in range(3)) for axis in (pair, cross))

    def fixture(label, matrices, nx, ny, steps, seed, initial=None):
        count = len(matrices[0]) * nx * ny
        return Case(label, json.dumps({"version": 1, "matrices": matrices}).encode(), nx, ny, steps, 0.25,
                    0.25 if len(matrices) == 2 else 0.0,
                    dyadic_inputs(count, seed) if initial is None else tuple(initial))

    tiny = math.ulp(0.0)
    return (
        fixture("signed-diagonal", (diagonal,), 9, 1, 3, 1),
        fixture("signed-pair", (pair,), 11, 1, 4, 2),
        fixture("commuting-pairs", (pair, pair), 7, 5, 3, 3),
        fixture("noncommuting", (pair, cross), 7, 5, 3, 4),
        replace(fixture("full-mantissa-unequal", (pair, cross), 11, 7, 4, 14,
                        full_mantissa_inputs(11 * 7 * 3, 14)), sx=0.21, sy=0.17),
        fixture("permuted-signs", changed, 5, 4, 3, 5),
        fixture("equal-speed-singles", (repeated,), 13, 1, 3, 13),
        fixture("equal-speed-pairs", (two_pairs,), 13, 1, 3, 6),
        fixture("singleton-line", (diagonal,), 1, 1, 2, 7, [-0.0, -tiny, 1.0]),
        fixture("singleton-x", (pair, cross), 1, 6, 2, 8),
        fixture("singleton-y", (pair, cross), 6, 1, 2, 9),
        fixture("positive-y-singleton-mode", (zero, diagonal), 2, 7, 3, 15),
        fixture("singleton-cell", (pair, cross), 1, 1, 2, 10, [0.0, -0.0, -0.0]),
        fixture("signed-zeros", (pair, cross), 4, 3, 2, 11,
                [-0.0, 0.0, tiny, -tiny, 0.0, -0.0, 0.25, -0.5, 0.0, -0.0, 0.0, -tiny] * 3),
        fixture("zero-steps", (diagonal,), 1, 1, 0, 12, [-0.0, tiny, 0.0]),
    )


def command(args):
    run = subprocess.run(args, cwd=ROOT, text=True, capture_output=True, check=False)
    require(run.returncode == 0, f"{Path(args[0]).name} exited {run.returncode}: {run.stderr.strip()}")
    return run.stdout


def compiler_record(args):
    executable = args[0]
    version = command([executable, "--version"])
    require("clang version" in version.lower(), "Use Clang to validate floating-point compiler options")
    probe = subprocess.run([executable, "-###", *args[1:]], cwd=ROOT, text=True, capture_output=True, check=True)
    targets = []
    for line in probe.stderr.splitlines():
        if '"-cc1"' not in line:
            continue
        options = shlex.split(line)
        require("-ffp-contract=off" in options, "Clang did not disable FMA contraction")
        unsafe = ("-ffast-math", "-menable-unsafe-fp-math", "-funsafe-math-optimizations",
                  "-fno-signed-zeros", "-fno-honor-nans", "-fno-honor-infinities",
                  "-fapprox-func", "-freciprocal-math", "-mreassociate")
        require(not any(flag in options for flag in unsafe), "Clang enabled unsafe floating-point operations")
        require(not any(option.startswith("-fdenormal-fp-math") and option.split("=", 1)[-1]
                        not in ("ieee", "ieee,ieee") for option in options), "Clang changed subnormal behavior")
        targets.append(options[options.index("-triple") + 1])
    require(targets, "Clang did not report a C compilation action")
    return {"version": version.splitlines()[0], "targets": targets, "fp_flags": list(FP_FLAGS)}


def build_lean(folder, lean="lean", leanc="leanc"):
    source, binary = folder / "MatrixWaveDeployment.c", folder / "matrix-wave-deployment"
    command([lean, *LEAN_FLAGS, "-c", str(source), LEAN.as_posix()])
    args = [leanc, *FP_FLAGS, str(source), "-o", str(binary)]
    record = compiler_record(args)
    command(args)
    return binary, {**record, "lean_version": command([lean, "--version"]).strip(),
                    "toolchain": (ROOT / "lean-toolchain").read_text().strip(), "lean_flags": list(LEAN_FLAGS),
                    "lean_source_sha256": sha((ROOT / LEAN).read_bytes()), "c_source_sha256": sha(source.read_bytes()),
                    "executable_sha256": sha(binary.read_bytes())}


PDouble = ct.POINTER(ct.c_double)
Observer = ct.CFUNCTYPE(ct.c_int, ct.c_size_t, ct.c_uint, PDouble, ct.c_size_t, ct.c_void_p)


def build_native(folder, source, cc="clang"):
    folder.mkdir()
    c_file, shared = folder / "waves.c", folder / "waves.so"
    c_file.write_bytes(source)
    args = [cc, *C_FLAGS, "-shared", "-fPIC", str(c_file), "-lm", "-o", str(shared)]
    record = compiler_record(args)
    command(args)
    lib = ct.CDLL(str(shared))
    lib.ck_linear_wave_euler.argtypes = [ct.c_size_t, ct.c_size_t, ct.c_double, ct.c_double, PDouble, PDouble]
    lib.ck_linear_wave_euler.restype = ct.c_int
    lib.ck_linear_wave_solve.argtypes = [ct.c_size_t, ct.c_size_t, ct.c_size_t, ct.c_double, ct.c_double,
                                        PDouble, PDouble, Observer, ct.c_void_p]
    lib.ck_linear_wave_solve.restype = ct.c_int
    return lib, {**record, "c_flags": list(C_FLAGS), "c_source_sha256": sha(source),
                 "library_sha256": sha(shared.read_bytes())}


def expected_phases(steps):
    return [(0, 0)] + [(step, phase) for step in range(1, steps + 1) for phase in (1, 2, 3)]


def run_native(lib, case):
    count = len(case.initial)
    src = (ct.c_double * count)(*case.initial)
    result = (ct.c_double * count)()
    frames = []
    phases = expected_phases(case.steps)

    @Observer
    def capture(step, phase, data, size, _context):
        if not data or size != count or len(frames) >= len(phases) or (step, phase) != phases[len(frames)]:
            return 1
        frames.append(words(data[:size]))
        return 0

    schedule = (case.nx, case.ny, case.steps, case.sx, case.sy)
    status = lib.ck_linear_wave_solve(*schedule, src, result, capture, None)
    require(status == 0 and len(frames) == len(phases), f"C solve or capture failed: {status}")
    require(words(result) == frames[-1], "C solve result differs from its last captured state")
    status = lib.ck_linear_wave_solve(*schedule, src, result, Observer(), None)
    require(status == 0 and words(result) == frames[-1], "Unobserved C solve differs from captured solve")
    if case.steps:
        status = lib.ck_linear_wave_euler(case.nx, case.ny, case.sx, case.sy, src, result)
        require(status == 0 and words(result) == frames[1], "Standalone C Euler differs from captured stage")
    return frames


def run_lean(binary, folder, case):
    source, trace = folder / "input.bin", folder / "lean-trace.bin"
    encoded = case.lean_input()
    source.write_bytes(encoded)
    command([str(binary), str(source), str(trace)])
    data = trace.read_bytes()
    stride = 16 + 8 * len(case.initial)
    phases = expected_phases(case.steps)
    require(len(data) == stride * len(phases), "Lean emitted an incomplete trace")
    frames = []
    for i, phase in enumerate(phases):
        offset = i * stride
        require(struct.unpack_from("<2Q", data, offset) == phase, "Lean trace phase differs")
        frames.append(data[offset + 16:offset + stride])
    return frames, sha(encoded)


def compare(case, native, lean):
    phases = expected_phases(case.steps)
    require(len(native) == len(lean) == len(phases), "Trace lengths differ")
    record = {phase: {"frames": 0, "words": 0, "mismatches": 0, "negative_zero_words": 0, "first": None}
              for phase in PHASES}
    count = len(case.initial)
    for (step, phase), actual, expected in zip(phases, native, lean):
        row = record[PHASES[phase]]
        row["frames"] += 1
        row["words"] += count
        actual_bits, expected_bits = struct.unpack(f"<{count}Q", actual), struct.unpack(f"<{count}Q", expected)
        for index, (a, e) in enumerate(zip(actual_bits, expected_bits)):
            require((a >> 52) & 2047 != 2047 and (e >> 52) & 2047 != 2047, "Nonfinite trace word")
            row["negative_zero_words"] += a == (1 << 63)
            if a != e:
                row["mismatches"] += 1
                if row["first"] is None:
                    row["first"] = {"step": step, "index": index, "native_bits": f"{a:016x}", "lean_bits": f"{e:016x}"}
    return record


def check_stationary(case, matrices, trace):
    n = len(matrices[0])
    components = [k for k in range(n) if not any(any(axis[k]) for axis in matrices)]
    checked = 0
    for k in components:
        for i in range(k, len(case.initial), n):
            if case.initial[i] != 0.0:
                expected = trace[0][8*i:8*(i+1)]
                require(all(frame[8*i:8*(i+1)] == expected for frame in trace),
                        f"Stationary component {k} changed at field index {i}")
                checked += 1
    return {"components": components, "nonzero_initial_words_checked": checked}


def check_scale_gate(folder, lean_binary, case, cc):
    import linear_wave
    import linear_wave_c

    source = linear_wave_c.render(linear_wave.synthesize(linear_wave.parse_spec(case.specification))).encode()
    folder.mkdir()
    lib, build = build_native(folder / "native", source, cc)
    schedules = (
        ("exact_limit", 0.25, 0.25, True),
        ("exact_limit_negative_zero", 0.5, -0.0, True),
        ("just_below_limit", 0.25, math.nextafter(0.25, 0.0), True),
        ("normal_excess_rounded_to_limit", math.nextafter(0.25, math.inf), 0.25, False),
        ("subnormal_excess_rounded_to_limit", 0.5, math.ulp(0.0), False),
    )
    results = []
    for name, sx, sy, accepted in schedules:
        sample = replace(case, steps=1, sx=sx, sy=sy)
        current = folder / name
        current.mkdir()
        if accepted:
            native = run_native(lib, sample)
            lean, _ = run_lean(lean_binary, current, sample)
            require(native == lean, f"Trace differs at {name}")
        else:
            try:
                sample.validate()
            except ValueError as error:
                require("scales with sum" in str(error), f"Unexpected Python rejection at {name}: {error}")
            else:
                raise ValueError(f"Python accepted the exact cap violation at {name}")
            count = len(sample.initial)
            src = (ct.c_double * count)(*sample.initial)
            out = (ct.c_double * count)(*([123.5] * count))
            before = words(out)

            @Observer
            def unexpected_observer(_step, _phase, _field, _count, _context):
                return 1

            euler_status = lib.ck_linear_wave_euler(sample.nx, sample.ny, sx, sy, src, out)
            require(euler_status == 1 and words(out) == before, f"C Euler accepted or changed output at {name}")
            solve_status = lib.ck_linear_wave_solve(sample.nx, sample.ny, 1, sx, sy, src, out, unexpected_observer, None)
            require(solve_status == 1 and words(out) == before, f"C solve accepted or changed output at {name}")
            input_file, trace_file = current / "input.bin", current / "unexpected-trace.bin"
            encoded = replace(case, steps=1).lean_input()
            input_file.write_bytes(encoded[:40] + struct.pack("<2d", sx, sy) + encoded[56:])
            run = subprocess.run([lean_binary, input_file, trace_file], cwd=ROOT, text=True, capture_output=True, check=False)
            require(run.returncode != 0 and "invalid replay grid or scale" in run.stderr and not trace_file.exists(),
                    f"Lean did not reject the exact cap violation at {name}")
        results.append({"case": name, "passed": True, "accepted": accepted, "rounded_sum": sx + sy,
                        "exact_sum": str(Fraction(sx) + Fraction(sy)), "scale_bits": [f"{bits(sx):016x}", f"{bits(sy):016x}"]})
    return {"native_build": build, "checks": results}


def verify_case(case, folder, lean_binary, *, cc="clang", supplied_source=None, mutation=None):
    # These imports select the implementation under test. The interpreter
    # receives only Case.lean_input(), which never consults compiler objects.
    import linear_wave
    import linear_wave_c

    matrices = case.validate()
    spec = linear_wave.parse_spec(case.specification)
    require(spec.matrices == matrices, "Compiler and interpreter parse different matrices")
    graph = linear_wave.synthesize(spec)
    if mutation and mutation != "scale_swap":
        graph = linear_wave.mutate_graph(graph, mutation)
        source = linear_wave_c.render(graph, allow_mutation=True).encode()
    else:
        source = linear_wave_c.render(graph).encode()
    if supplied_source is not None:
        require(source == supplied_source, "Supplied C differs from the emission for this exact specification")
        source = supplied_source
    folder.mkdir()
    lib, build = build_native(folder / "native", source, cc)
    execution = replace(case, sx=case.sy, sy=case.sx) if mutation == "scale_swap" else case
    native = run_native(lib, execution)
    lean, binary_input_sha = run_lean(lean_binary, folder, case)
    require(native[0] == lean[0] == words(case.initial), "Initial state bits differ")
    phases = compare(case, native, lean)
    differences = sum(row["mismatches"] for row in phases.values())
    if mutation:
        original = linear_wave_c.render(linear_wave.synthesize(spec)).encode()
        first = phases["euler1"]["first"]
        changed = execution.sx != case.sx if mutation == "scale_swap" else source != original
        passed = changed and first is not None and first["step"] == 1
    else:
        passed = differences == 0
    row = {"case": case.label, "mutation": mutation, "passed": passed, "spec_sha256": sha(case.specification),
           "matrices": matrices,
           "grid": [case.nx, case.ny], "components": len(matrices[0]), "dimensions": len(matrices),
           "steps": case.steps, "scale_bits": [f"{bits(case.sx):016x}", f"{bits(case.sy):016x}"],
           "native_scale_bits": [f"{bits(execution.sx):016x}", f"{bits(execution.sy):016x}"],
           "initial_sha256": sha(native[0]), "lean_input_sha256": binary_input_sha,
           "native_trace_sha256": sha(b"".join(native)), "lean_trace_sha256": sha(b"".join(lean)),
           "native_final_sha256": sha(native[-1]), "lean_final_sha256": sha(lean[-1]),
           "phases": phases, "mismatched_words": differences, "native_build": build}
    if not mutation and passed:
        row["stationary"] = check_stationary(case, matrices, native)
    return row


def source_hashes():
    sources = (LEAN, Path("docs/MATRIX-WAVE-COMPILER.md"), Path("tools/linear_wave.py"),
               Path("tools/linear_wave_c.py"), Path("tools/matrix_float.py"), Path("tools/test_matrix_float.py"),
               Path("solver/linear_wave/axis.c.in"), Path("solver/linear_wave/driver.c.in"), Path("lean-toolchain"))
    return {path.as_posix(): sha((ROOT / path).read_bytes()) for path in sources}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--suite", action="store_true", help="Run the synthetic cases and live mutation controls")
    mode.add_argument("--spec", type=Path, help="Run one matrix instance")
    parser.add_argument("--nx", type=int, default=7)
    parser.add_argument("--ny", type=int)
    parser.add_argument("--steps", type=int, default=3)
    parser.add_argument("--scale-x", type=parse_scale, default=0.25, help="Exact binary64 value as a rational")
    parser.add_argument("--scale-y", type=parse_scale, help="Exact binary64 value as a rational")
    parser.add_argument("--seed", type=int, default=4921)
    parser.add_argument("--initial", type=Path, help="Identical little-endian binary64 words, x-fast with components inside cells")
    parser.add_argument("--c-source", type=Path, help="Use a supplied C file only if its bytes match the current emission")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cc", default=os.environ.get("CC", "clang"))
    parser.add_argument("--lean", default="lean")
    parser.add_argument("--leanc", default="leanc")
    args = parser.parse_args(argv)
    if os.path.lexists(args.output):
        parser.error("The output file must be new")
    if args.suite and (args.initial or args.c_source):
        parser.error("--initial and --c-source require --spec")
    report = {"schema_version": 1, "passed": False, "cases": [], "mutations": [],
              "host": {"python_version": platform.python_version(), "system": platform.system(),
                       "machine": platform.machine()}}
    try:
        report["sources_sha256"] = source_hashes()
        supplied = args.c_source.read_bytes() if args.c_source else None
        if args.suite:
            report["input"] = {"kind": "synthetic-suite"}
            cases = synthetic_cases()
        else:
            source = args.spec.read_bytes()
            matrices = read_matrices(source)
            ny = args.ny if args.ny is not None else (5 if len(matrices) == 2 else 1)
            sy = args.scale_y if args.scale_y is not None else (0.25 if len(matrices) == 2 else 0.0)
            count = args.nx * ny * len(matrices[0])
            require(args.nx > 0 and ny > 0 and args.steps >= 0 and count * (1 + 3 * args.steps) <= 2**24,
                    "Grid or trace size outside the replay limits")
            initial = (struct.unpack(f"<{count}d", args.initial.read_bytes()) if args.initial
                       else dyadic_inputs(count, args.seed))
            report["input"] = ({"kind": "binary64-file"} if args.initial else
                               {"kind": "seeded-dyadic", "seed": args.seed})
            cases = (Case(args.spec.stem, source, args.nx, ny, args.steps, args.scale_x, sy, initial),)
        with TemporaryDirectory(prefix="ck-matrix-float-") as name:
            folder = Path(name)
            replay, report["lean_build"] = build_lean(folder, args.lean, args.leanc)
            for i, case in enumerate(cases):
                report["cases"].append(verify_case(case, folder / f"case-{i}", replay, cc=args.cc, supplied_source=supplied))
            if args.suite:
                by_name = {case.label: case for case in cases}
                for mutation, label in MUTATIONS.items():
                    report["mutations"].append(verify_case(by_name[label], folder / mutation, replay,
                                                           cc=args.cc, mutation=mutation))
                report["scale_gate"] = check_scale_gate(folder / "scale-gate", replay, by_name["noncommuting"], args.cc)
                report["stationary_nonzero_words"] = sum(row.get("stationary", {}).get("nonzero_initial_words_checked", 0)
                                                         for row in report["cases"])
                require(report["stationary_nonzero_words"] > 0, "No independently stationary nonzero words checked")
        require(source_hashes() == report["sources_sha256"], "Replay inputs changed during execution")
        report["passed"] = all(row["passed"] for key in ("cases", "mutations") for row in report[key])
    except (OSError, ValueError, OverflowError, ZeroDivisionError, struct.error, subprocess.SubprocessError) as error:
        report["error"] = str(error)
        print(error, file=sys.stderr)
    with args.output.open("x") as output:
        json.dump(report, output, allow_nan=False, indent=2, sort_keys=True)
        output.write("\n")
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
