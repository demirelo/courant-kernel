"""Compare complete generated, native and public-adapter Euler solves without timing."""

import argparse
import ctypes as ct
import hashlib
import json
import platform
import subprocess
import sys
import tempfile
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OLD = HERE.parent / "euler"
sys.path.append(str(OLD))
sys.path.append(str(ROOT / "tools"))


def module(name, file):
    spec = spec_from_file_location(name, file)
    obj = module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


base = module("euler_run", OLD / "run.py")
checks = module("euler_checks", OLD / "verify.py")
SYMBOLS = {"generated": "ck_euler_solve", "native": "ck_euler_solve", "public": "lanyon_euler_solve"}
FLAGS = [*base.FLAGS, "-Wall", "-Wextra", "-Werror", "-Isolver"]
FILE = "compressible_euler_2d.c"


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(buf):
    return hashlib.sha256(buf).hexdigest()


def sha(path):
    return digest(path.read_bytes())


def public_file(pin):
    buf = pin.read_bytes()
    blob = hashlib.sha1(b"blob " + str(len(buf)).encode() + b"\0" + buf).hexdigest()
    index = json.loads((OLD.parent / "upstream.json").read_bytes())["CompressibleEuler"]
    require(
        index["revision"] == base.PIN
        and blob == index["variants"]["compressible_euler_2d"]["C"]
        and digest(buf) == base.DIGEST,
        "wrong public file",
    )
    return buf


def sources():
    paths = [
        ROOT / x
        for x in (
            "solver/euler.c",
            "solver/euler.h",
            "docs/EULER-SYNTHESIS-PRD.md",
            "tools/eu_emit_c.py",
            "tools/eu_synthesis.py",
            "benchmarks/lanyon/upstream.json",
        )
    ]
    paths.extend(
        OLD / x
        for x in (
            "PLAN.md",
            "run.py",
            "verify.py",
            "reference.py",
            "probe.c",
            "euler_pinned.inc",
            "optimized-paired-m4-max.json",
        )
    )
    paths.extend([HERE / "generated.inc", HERE / "run_full.py", HERE / "test_full.py"])
    return {str(x.relative_to(ROOT)): sha(x) for x in paths}


def spliced():
    from eu_emit_c import render, splice
    from eu_synthesis import synthesize

    driver = (ROOT / "solver/euler.c").read_bytes()
    inc = (HERE / "generated.inc").read_bytes()
    require(inc == render(synthesize()).encode(), "wrong generated C")
    result = splice(driver, inc)
    start = driver.index(b"static inline double pressure(")
    end = driver.index(b"static void sweep_x(")
    require(
        result[:start] == driver[:start]
        and result.endswith(driver[end:])
        and result[start : -len(driver[end:])].strip() == inc.strip(),
        "driver changed outside replacement",
    )
    return result


def make_driver(folder):
    src = folder / "generated.c"
    src.write_bytes(spliced())
    return src


def address(fn):
    return ct.cast(fn, ct.c_void_p).value


def typed(fn):
    fn.argtypes = (ct.POINTER(base.Config), base.PTR, base.PTR, ct.POINTER(base.Report))
    fn.restype = ct.c_int
    return fn


def bind(folder, pin):
    public_file(pin)
    src = make_driver(folder)
    result = folder / "generated.so"
    args = ["clang", *FLAGS, "-shared", str(src), "-lm", "-o", str(result)]
    subprocess.run(args, cwd=ROOT, check=True)
    lib = ct.CDLL(str(result))
    native, compiler = base.build(folder, pin, True)
    require("clang" in compiler.lower(), "requires Clang")
    paths = {k: typed(getattr(lib if k == "generated" else native, name)) for k, name in SYMBOLS.items()}
    require(len({address(fn) for fn in paths.values()}) == 3, "aliased solver entries")
    probe = checks.probe_components(native)
    require(probe["all_match_threshold"], "component disagreement")
    return (
        lib,
        paths,
        {
            "generated": lib["ck_euler_solve"],
            "native": native["ck_euler_solve"],
            "public": native["lanyon_euler_solve"],
        },
        {
            "compiler": compiler,
            "flags": FLAGS,
            "spliced_sha256": sha(src),
            "probe": probe,
            "generated_build": sha(result),
            "native_and_adapter_build": sha(folder / "euler.so"),
        },
    )


def report_values(r):
    return {
        k: getattr(r, k) if k != "boundary_change" else list(r.boundary_change)
        for k, _ in base.Report._fields_
    }


def validate(initial, out, r, workers):
    info = report_values(r)
    require(
        np.isfinite(out).all()
        and np.isfinite(base.pressure(out)).all()
        and (out[..., 0] > 0).all()
        and (base.pressure(out) > 0).all(),
        "invalid endpoint",
    )
    require(
        r.steps > 0
        and r.workers == (workers if platform.system() == "Darwin" else 1)
        and min(r.min_pressure, r.min_density) > 0
        and 0 < r.max_stage_cfl <= 0.45 + 1e-14,
        "step policy",
    )
    residual = (out - initial).mean(axis=(0, 1)) - r.boundary_change
    require(np.isfinite(residual).all() and abs(residual).max() <= 1e-9, "boundary balance")
    info.update(
        balance_residual=residual.tolist(), field_sha256=digest(out.tobytes()), report_sha256=digest(bytes(r))
    )
    return info


def invoke(chosen, expected, initial, end, workers):
    ny, nx, _ = initial.shape
    cfg = base.Config(nx, ny, end, workers)
    out = np.full_like(initial, np.nan)
    r = base.Report()
    ct.memset(ct.byref(r), 255, ct.sizeof(r))
    before = initial.tobytes()
    status = chosen(ct.byref(cfg), base.pointer(initial), base.pointer(out), ct.byref(r))
    require(status == 0 and initial.tobytes() == before, "solve failed or input modified")
    info = validate(initial, out, r, workers)
    require(address(chosen) == address(expected), "wrong solver dispatch")
    return out, info


def compare(paths, expected, initial, end, workers):
    initial = np.ascontiguousarray(initial)
    results = {k: invoke(fn, expected[k], initial, end, workers) for k, fn in paths.items()}
    field, info = results["generated"]
    require(field.tobytes() == results["native"][0].tobytes() and info == results["native"][1], "native bits")
    public, other = results["public"]
    require(
        all(info[k] == other[k] for k in ("steps", "workers", "flattened", "retries")), "public step policy"
    )
    gaps = {
        "state": float(np.max(abs(field - public))),
        "pressure": float(np.max(abs(base.pressure(field) - base.pressure(public)))),
    }
    require(max(gaps.values()) <= 5e-8, "public endpoint disagreement")
    return field, {
        "shape": list(initial.shape),
        "input_sha256": digest(initial.tobytes()),
        "end": end,
        "requested_partitions": workers,
        "paths": {k: row for k, (_, row) in results.items()},
        "gaps": gaps,
    }


def exercise(report, folder, pin):
    lib, paths, expected, report["build"] = bind(folder, pin)

    def observe(_, initial, end, workers):
        field, row = compare(paths, expected, initial, end, workers)
        report["runs"].append(row)
        return field, dict(row["paths"]["generated"])

    report["geometry"] = checks.check_geometry(lib, observe, base.quadrant, base.Config, base.Report)
    report["riemann"] = checks.test_riemann(lib, observe)
    q = base.quadrant(12)
    try:
        compare({**paths, "generated": paths["native"]}, expected, q, 0.025, 1)
    except ValueError as exc:
        require(str(exc) == "wrong solver dispatch", "unexpected control failure")
    else:
        raise ValueError("wrong dispatch accepted")
    report["dispatch_rejected"] = True
    # A faulty generated pressure law must change a whole driver call.
    src = spliced()
    anchor = b"return v_p;"
    require(src.count(anchor) == 1, "pressure law missing")
    bad = folder / "invalid.c"
    bad.write_bytes(src.replace(anchor, b"return -v_p;"))
    mutant = folder / "invalid.so"
    subprocess.run(["clang", *FLAGS, "-shared", str(bad), "-lm", "-o", str(mutant)], cwd=ROOT, check=True)
    alternative = typed(ct.CDLL(str(mutant)).ck_euler_solve)
    out = np.full_like(q, -17.0)
    r = base.Report()
    code = alternative(base.Config(12, 12, 0.025, 1), base.pointer(q), base.pointer(out), ct.byref(r))
    require(code == 3 and np.all(out == -17.0), "inactive emitted pressure")
    report["pressure_mutation"] = {"status": code, "source_sha256": sha(bad), "unchanged_output": True}
    require(len(report["runs"]) == 21, "fixture coverage")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()
    report = {"passed": False, "sources": sources(), "runs": []}
    with args.output.open("x") as out:
        try:
            with tempfile.TemporaryDirectory() as path:
                exercise(report, Path(path), args.source.resolve())
            require(report["sources"] == sources(), "source drift")
            report["passed"] = True
        except Exception as exc:
            report["failure"] = str(exc)
            raise
        finally:
            json.dump(report, out, indent=2, allow_nan=False)


if __name__ == "__main__":
    main()
