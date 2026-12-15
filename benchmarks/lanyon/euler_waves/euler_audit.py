"""Supplement the vector study with the separate 2D Euler wave API."""
import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "vector_lf"))
import vector_run as vector
import replay
from vector_run import native_lf, require
import adapter


def sources():
    local = [HERE / name for name in ("euler_audit.py", "adapter.py")]
    local.append(vector.ROOT / "docs/EULER-WAVES-PRD.md")
    return vector.sources() | {str(p.relative_to(vector.ROOT)): vector.digest(p.read_bytes()) for p in local}


def rows_for(model, directions):
    require(model.prefix == "compressible_euler_2d" and set(directions) == {"x", "y"},
            "two Euler wave directions required")
    rows = []
    for axis in model.axes:
        evidence = directions[axis]
        require(axis == evidence["axis"], "wrong Euler normal")
        row = vector.summary(model, axis, evidence)
        tangent = "momy" if axis == "x" else "momx"
        transverse = []
        for label, pair in evidence["pairs"].items():
            l, r = pair["left"], pair["right"]
            fl = vector.faces.physical(model, axis, l)[tangent][0]
            fr = vector.faces.physical(model, axis, r)[tangent][0]
            if fl and fr and fl != fr and l[tangent] != r[tangent]:
                transverse.append(label)
        require(transverse and row["speeds"] == {"equal": 40} and row["lines"] == 1
                and row["raw_step_pass"] == row["ck_step_pass"] == 1, "Euler prediction failed")
        rows.append(row | {"transverse_jumps": transverse})
    return rows


def reproduce(directory):
    summary, details = replay.read_archive(directory)
    pin, = [p for p in replay.pin_expectations() if p.classification == "wave_propagation"]
    require(pin.entry == adapter.ENTRY and pin.source_sha256 == adapter.PIN_SHA256
            and pin.axes == adapter.AXES and pin.routine_prefix == adapter.ROUTINE_PREFIX,
            "offline pin outside the Euler allowlist")
    require(summary["compilations"] == 2 and summary["repeat_sha256"] == summary["detail_sha256"],
            "missing build agreement")
    replay.equal(summary["sources"], sources(), "Euler sources")
    require(pin.entry.variant == "compressible_euler_2d" and not summary["mismatches"],
            "unresolved Euler evidence")
    require(set(details) == {"build", "axes"} and set(details["axes"]) == set(pin.axes),
            "unexpected scope")
    template = replace(pin, classification="standard_lf")
    link = replay.check_compiler(summary["compiler"], [template])
    build = pin.record() | dict(generator_classification="standard_lf",
                                adapter_sha256=vector.digest(native_lf.adapter(template).encode("ascii")),
                                compile_flags=list(native_lf.FLAGS), link_flags=link)
    replay.equal(details["build"], build, "wave propagation API")
    axes = {axis: replay.direction_replay(pin.model, axis, details["axes"][axis]) for axis in pin.axes}
    replay.equal(summary["rows"], rows_for(pin.model, axes), "wave comparison")
    print("Replayed both 2D Euler wave directions")


def execute(cache, cc, out):
    require(not out.exists(), "choose a new output directory")
    before = sources()
    pin, = [p for p in native_lf.inventory(cache.resolve()) if p.classification == "wave_propagation"]
    with TemporaryDirectory(prefix="ck-euler-waves-") as scratch:
        compiler = native_lf.Compiler(cc, Path(scratch))
        call = adapter.compile_euler(compiler, pin)
        require(call.pin == pin, "wave pin identity changed")
        evidence, errors, rows = {}, [], []
        for axis in pin.axes:
            evidence[axis] = vector.direction(pin.model, axis, call)
            if evidence[axis].get("failures"):
                errors.append([axis, evidence[axis]["failures"]])
        if not errors:
            try:
                rows = rows_for(pin.model, evidence)
            except (ValueError, KeyError, ArithmeticError) as exc:
                errors.append(["summary", str(exc)])
        payload = replay.encode({"build": call.metadata, "axes": evidence})
        repeat = adapter.compile_euler(compiler, pin)
        second = replay.encode({"build": repeat.metadata,
                                "axes": {a: vector.direction(pin.model, a, repeat) for a in pin.axes}})
        if payload != second:
            errors.append(["repeat", "independent builds differ"])
            out.mkdir(parents=True)
            (out / "different-repeat.json").write_bytes(second)
        summary = dict(format=1, compilations=2, repeat_sha256=vector.digest(second), compiler=compiler.provenance, sources=before, rows=rows, mismatches=errors,
                       detail_sha256=vector.digest(payload))
        out.mkdir(parents=True, exist_ok=True)
        with (out / "samples.json.gz").open("xb") as f:
            with gzip.GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as stream:
                stream.write(payload)
        (out / "results.json").write_text(json.dumps(summary, indent=2, allow_nan=False, sort_keys=True) + "\n")
        require(not errors, str(errors))
    reproduce(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=vector.ROOT / ".lake/public-pde")
    parser.add_argument("--cc", default="clang")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.out:
        execute(args.cache, args.cc, args.out)
    else:
        reproduce(HERE)
