#!/usr/bin/env python3
"""Build or replay a Lean certificate for a periodic stencil or a frozen network."""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import re
import struct
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
C_SOURCE = ROOT / "tools/trace64.c"
FLAGS = ["-std=c11", "-O2", "-Wall", "-Wextra", "-Werror", "-fno-fast-math", "-ffp-contract=off"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unique(pairs):
    obj = dict(pairs)
    require(len(pairs) == len(obj), "duplicate JSON key")
    return obj


def parse(raw):
    return json.loads(raw, object_pairs_hook=unique)


def number(x):
    require(type(x) is int or (type(x) is str and re.fullmatch(r"-?[0-9]+(?:/[1-9][0-9]*)?", x)),
            "use integers or exact fractions such as \"3/8\"")
    q = Fraction(x)
    require(max(q.numerator.bit_length(), q.denominator.bit_length()) <= 1100, "number too large")
    return q


def read_spec(raw):
    spec = parse(raw)
    require(type(spec) is dict and set(spec) - {"input"} in ({"shape", "layers"}, {"shape", "courant"}),
            "expected shape, layers or courant, and optional input")
    shape = spec["shape"]
    require(type(shape) is list and 1 <= len(shape) <= 3
            and all(type(n) is int and 1 <= n <= 65536 for n in shape),
            "expected one to three positive dimensions up to 65536")
    if "courant" in spec:
        params = spec["courant"]
        require(type(params) is list and len(params) == len(shape) and len(shape) in (2, 3),
                "supply one signed Courant number per axis in 2D or 3D")
        speeds = list(map(number, params))
        center = 1 - sum(map(abs, speeds))
        require(center >= 0, "CFL violation: sum of absolute Courant numbers exceeds one")
        taps = [{"offset": [0] * len(shape), "weight": str(center)}]
        for axis, speed in enumerate(speeds):
            d = [0] * len(shape)
            d[axis] = -1 if speed >= 0 else 1
            taps.append({"offset": d, "weight": str(abs(speed))})
        spec["layers"] = [{"activation": "identity", "taps": taps}]
    require(type(spec["layers"]) is list and 1 <= len(spec["layers"]) <= 32,
            "expected 1 to 32 layers")
    layers = []
    for layer in spec["layers"]:
        require(type(layer) is dict and set(layer) == {"activation", "taps"}
                and layer["activation"] in ("identity", "relu"), "invalid layer or activation")
        require(type(layer["taps"]) is list and 1 <= len(layer["taps"]) <= 256,
                "expected 1 to 256 taps per layer")
        taps = []
        for tap in layer["taps"]:
            require(type(tap) is dict and set(tap) == {"weight", "offset"}, "invalid tap")
            offset = tap["offset"]
            require(type(offset) is list and len(offset) == len(shape)
                    and all(type(k) is int for k in offset), "invalid offset")
            w = number(tap["weight"])
            require(w >= 0, "negative weight")
            taps.append((w, tuple(k % n for k, n in zip(offset, shape))))
        require(sum(w for w, _ in taps) == 1, "weights must sum exactly to one per layer")
        layers.append((taps, layer["activation"] == "relu"))
    values = None
    if "input" in spec:
        require(type(spec["input"]) is list and len(spec["input"]) == math.prod(shape)
                and len(spec["input"]) <= 65536, "input length must match grid and be at most 65536")
        values = [number(v) for v in spec["input"]]
    return tuple(shape), layers, values


def cells(shape):
    return itertools.product(*(range(n) for n in shape))


def shifted_index(shape, cell, offset):
    idx = 0
    for n, i, d in zip(shape, cell, offset):
        idx = idx * n + (i + d) % n
    return idx


def simulate(shape, layers, values):
    for taps, relu in layers:
        nxt = []
        for cell in cells(shape):
            y = sum(w * values[shifted_index(shape, cell, d)] for w, d in taps)
            nxt.append(max(y, Fraction()) if relu else y)
        values = nxt
    return values


def bits(x):
    value = float(x)
    require(Fraction.from_float(value) == x, "binary64 requires exactly representable inputs and weights")
    return struct.unpack(">Q", struct.pack(">d", value))[0]


def fraction(b):
    f = struct.unpack(">d", struct.pack(">Q", b))[0]
    require(math.isfinite(f), "nonfinite binary64 value")
    return Fraction.from_float(f)


def check_mode(layers, values):
    require(values is not None, "binary64 requires an input")
    require(sum(len(taps) for taps, _ in layers) * len(values) <= 1024,
            "trace exceeds 1024 products")


def activated(row, relu):
    b = row[-1][3]
    return 0 if relu and b >= 2**63 else b


def consume(lines, shape, taps, inputs):
    rows = []
    for cell in cells(shape):
        row = []
        for weight, offset in taps:
            line = next(lines, "")
            require(re.fullmatch(r"[a-f0-9]{16}( [a-f0-9]{16}){3}", line), "invalid trace bits")
            term = tuple(int(x, 16) for x in line.split())
            require(term[:2] == (bits(weight), inputs[shifted_index(shape, cell, offset)]),
                    "wrong operand or cell order")
            for x in term:
                fraction(x)
            row.append(term)
        rows.append(row)
    return rows


def run_c(shape, layers, values, metadata=None):
    check_mode(layers, values)
    inputs = list(map(bits, values))
    trace = []
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "trace"
        subprocess.run(["cc", *FLAGS, str(C_SOURCE), "-o", str(exe), "-lm"], check=True)
        if metadata is not None:
            metadata.update(compiler=subprocess.check_output(["cc", "--version"], text=True).splitlines()[0],
                            target=subprocess.check_output(["cc", "-dumpmachine"], text=True).strip(),
                            executable_sha256=digest(exe.read_bytes()), flags=FLAGS)
        for taps, relu in layers:
            data = [" ".join(map(str, (*shape, *([1] * (3-len(shape))), len(taps))))]
            for w, d in taps:
                data.append(f"{bits(w):016x} " + " ".join(map(str, (*d, *([0] * (3-len(d)))))))
            data.extend(f"{x:016x}" for x in inputs)
            raw = subprocess.check_output([str(exe)], input=("\n".join(data) + "\n").encode())
            trace.append(raw)
            rows = consume(iter(raw.decode("ascii").splitlines()), shape, taps, inputs)
            inputs = [activated(row, relu) for row in rows]
    return b"".join(trace)


def traces(raw, shape, layers, values):
    check_mode(layers, values)
    lines = raw.decode("ascii").splitlines()
    require(len(lines) == len(values) * sum(len(t) for t, _ in layers), "incorrect trace length")
    inputs = list(map(bits, values))
    stream = iter(lines)
    stages = []
    for taps, relu in layers:
        rows = consume(stream, shape, taps, inputs)
        inputs = [activated(row, relu) for row in rows]
        stages.append((rows, inputs))
    return stages


def coord(xs):
    return "(" + ", ".join(map(str, xs)) + ")"


def rational(q):
    return f"({q.numerator} / {q.denominator} : ℚ)"


def lean_list(xs):
    return "[" + ", ".join(xs) + "]"


def generate(shape, layers, values, output, rows, courant=None):
    dims = " ".join(map(str, shape))
    layout = "Equiv.refl Cell" if len(shape) == 1 else f"Stencil.rowMajor{len(shape)}D {dims}"
    src = ["import CourantKernel", "", "namespace Certificate", "open CourantKernel Surrogate",
           "set_option maxRecDepth 8192", "set_option maxHeartbeats 4000000",
           "abbrev Cell := " + " × ".join(f"Fin {n}" for n in shape),
           f"def layout : Cell ≃ Fin {math.prod(shape)} := {layout}"]
    names = []

    def theorem(name, statement, proof):
        names.append(name)
        src.append(f"theorem {name} {statement} := by\n  {proof}")

    for i, (taps, _) in enumerate(layers):
        terms = lean_list(f"({rational(w)}, {coord(d)})" for w, d in taps)
        src.append(f"def taps{i} : List (ℚ × Cell) := {terms}")
    if courant is not None:
        velocity = " ".join(rational(number(x)) for x in courant)
        fn = f"Transport.upwind{len(shape)}D"
        theorem("scheme", f": taps0 = {fn} {dims} {velocity}", "decide +kernel")
        condition = " + ".join(f"|{rational(number(x))}|" for x in courant)
        theorem("cfl", f": {condition} ≤ 1", "decide +kernel")
    src.append("def net : List (Layer Cell) := " + lean_list(
        f"⟨taps{i}, {str(relu).lower()}⟩" for i, (_, relu) in enumerate(layers)))
    theorem("valid", ": Surrogate.Valid net", "decide +kernel")
    theorem("stable", "(u v : Cell → ℚ) (ε : ℚ) (h : ∀ j, |u j - v j| ≤ ε) (i : Cell) : "
            "|predict net u i - predict net v i| ≤ ε", "exact predict_stable valid h i")
    if any(relu for _, relu in layers):
        theorem("range_bound", "(u : Cell → ℚ) (a b : ℚ) (hb : 0 ≤ b) (lo : ∀ j, a ≤ u j) "
                "(hi : ∀ j, u j ≤ b) (i : Cell) : a ≤ predict net u i ∧ predict net u i ≤ b",
                "exact predict_range valid hb lo hi i")
        theorem("mass", "(u : Cell → ℚ) (h : ∀ j, 0 ≤ u j) : (∑ i, predict net u i) = ∑ i, u i",
                "exact predict_mass_nonneg valid h")
    else:
        theorem("range_bound", "(u : Cell → ℚ) (a b : ℚ) (lo : ∀ j, a ≤ u j) "
                "(hi : ∀ j, u j ≤ b) (i : Cell) : a ≤ predict net u i ∧ predict net u i ≤ b",
                "exact predict_range_linear valid (by decide +kernel) lo hi i")
        theorem("mass", "(u : Cell → ℚ) : (∑ i, predict net u i) = ∑ i, u i",
                "exact predict_mass valid (by decide +kernel) u")
    theorem("rollout", "(v : Cell → ℚ) (w : ℕ → Cell → ℚ) (ε δ : ℚ) "
            "(hi : ∀ j, |v j - w 0 j| ≤ ε) (hd : ∀ k j, |predict net (w k) j - w (k+1) j| ≤ δ) "
            "(n : ℕ) (i : Cell) : |(predict net)^[n] v i - w n i| ≤ ε + n * δ",
            "exact rollout_error valid v w ε δ hi hd n i")
    if values is not None:
        for name, vec in [("input", values), ("expected", output)]:
            src.append(f"def {name} : Vector ℚ {len(vec)} := #v" + lean_list(map(rational, vec)))
        theorem("execution", ": evaluate layout net input = expected", "decide +kernel")
        theorem("agreement", "(i : Cell) : expected.get (layout i) = "
                "predict net (fun j => input.get (layout j)) i",
                "rw [← execution, evaluate_get]")
    if rows is not None:
        src += ["open Binary64", "def field0 (j : Cell) := input.get (layout j)"]
        for k, (stage, words) in enumerate(rows):
            relu = str(layers[k][1]).lower()
            src.append(f"def stored{k} : Vector ℕ {len(words)} := #v" +
                       lean_list(f"0x{b:016x}" for b in words))
            for i, (cell, row) in enumerate(zip(cells(shape), stage)):
                tag = f"{k}_{i}"
                rs = f"row{tag}"
                pos = coord(cell)
                src.append(f"def {rs} : List Term := " + lean_list(
                    "⟨" + ", ".join(f"0x{b:016x}" for b in t) + "⟩" for t in row))
                theorem(f"rounded{tag}", f": Binary64.check 0 {rs} = true", "decide +kernel")
                theorem(f"nearest{tag}", f": NearestTrace 0 {rs}",
                        f"exact check_nearest 0 {rs} rounded{tag}")
                theorem(f"operands{tag}", f": operands {rs} = samples taps{k} field{k} {pos}",
                        "decide +kernel")
                stored = f"stored{k}.get (layout {pos})"
                theorem(f"bits{tag}", f": {stored} = (if {relu} && (result 0 {rs} >= signBit) "
                        f"then 0 else result 0 {rs})", "decide +kernel")
                theorem(f"activation{tag}", f": decode ({stored}) = "
                        f"activate {relu} (decode (result 0 {rs}))", "decide +kernel")
                theorem(f"error{tag}", f": |decode (result 0 {rs}) - Stencil.step taps{k} field{k} {pos}|"
                        f" ≤ (budget 0 {rs} : ℚ) / (scale : ℚ)^2",
                        f"exact trace_error_le _ _ _ _ operands{tag}")
            src.append(f"def field{k+1} (j : Cell) := decode (stored{k}.get (layout j))")
        maximum = max(abs(fraction(b)-y) for b, y in zip(rows[-1][1], output))
        theorem("maximum_error", f": (List.ofFn (fun j : Fin {len(output)} => "
                f"|decode (stored{len(rows)-1}.get j) - expected.get j|)).foldl max 0 = "
                f"{rational(maximum)}", "decide +kernel")
    src += ["", "audit_protected_axioms", *("  Certificate." + n for n in names), "", "end Certificate"]
    return ("\n".join(src) + "\n").encode()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def artifacts(raw, trace=None, source=None, build=None):
    shape, layers, values = read_spec(raw)
    output = None if values is None else simulate(shape, layers, values)
    rows = None if trace is None else traces(trace, shape, layers, values)
    src = generate(shape, layers, values, output, rows, parse(raw).get("courant"))
    files = {"input.json": raw, "Certificate.lean": src}
    report = {"shape": shape, "layers": len(layers), "arithmetic": "exact rational",
              "mass": "nonnegative inputs" if any(r for _, r in layers) else "all inputs",
              "stable": "nonexpansive in the sup norm"}
    if output is not None:
        report["output"] = list(map(str, output))
    if rows is not None:
        files["trace.txt"] = trace
        files["trace64.c"] = C_SOURCE.read_bytes() if source is None else source
        if build is not None:
            files["build.json"] = build
        actual = list(map(fraction, rows[-1][1]))
        report["binary64"] = {
            "operations": 2 * sum(len(row) for stage, _ in rows for row in stage),
            "scope": "recorded finite products and sums, nearest with ties to even",
            "output_bits": [f"{b:016x}" for b in rows[-1][1]],
            "max_abs_error": str(max(abs(a-b) for a, b in zip(actual, output))),
            "provenance": "Source and build records are archival. Replay checks the arithmetic only.",
        }
    report["sha256"] = {name: digest(data) for name, data in files.items()}
    files["report.json"] = (json.dumps(report, indent=2, sort_keys=True) + "\n").encode()
    return files


def prove(src):
    # Only check regenerated code. Never load Lean source supplied in an artifact.
    subprocess.run(["lake", "build", "--wfail", "CourantKernel"], cwd=ROOT, check=True)
    with tempfile.TemporaryDirectory() as tmp:
        file = Path(tmp) / "Certificate.lean"
        file.write_bytes(src)
        subprocess.run(["lake", "env", "lean", "-E", "warning", str(file)], cwd=ROOT, check=True)


def verify(folder):
    trace = folder / "trace.txt"
    files = artifacts((folder / "input.json").read_bytes(),
                      trace.read_bytes() if trace.exists() else None,
                      (folder / "trace64.c").read_bytes() if trace.exists() else None,
                      (folder / "build.json").read_bytes() if trace.exists() else None)
    for name, data in files.items():
        require((folder / name).read_bytes() == data, f"certificate mismatch in {name}")
    prove(files["Certificate.lean"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spec", type=Path, nargs="?")
    parser.add_argument("--out", type=Path, help="new certificate directory")
    parser.add_argument("--binary64", action="store_true", help="also compile and check the C trace")
    parser.add_argument("--verify", type=Path, help="replay an existing certificate without executing C")
    args = parser.parse_args()
    try:
        if args.verify:
            require(not (args.spec or args.out or args.binary64), "use --verify on its own")
            verify(args.verify)
            print(f"Verified {args.verify}")
        else:
            require(args.spec and args.out, "supply a JSON file and --out DIRECTORY")
            require(not args.out.exists(), "choose a new output directory")
            raw = args.spec.read_bytes()
            metadata = {}
            trace = run_c(*read_spec(raw), metadata=metadata) if args.binary64 else None
            build = (json.dumps(metadata, indent=2) + "\n").encode() if args.binary64 else None
            files = artifacts(raw, trace, build=build)
            prove(files["Certificate.lean"])
            args.out.mkdir(parents=True)
            for name, data in files.items():
                (args.out / name).write_bytes(data)
            print(f"Certified {args.out}")
    except (ValueError, OSError, OverflowError, RecursionError, subprocess.CalledProcessError) as exc:
        print(f"Certification failed. {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
