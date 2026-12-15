"""Check both explicit Euler wave paths in one library. This runner never clocks a solve."""

import argparse
import ctypes as ct
import json
import platform
import shlex
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
R38 = HERE.parent / "eu_generated"
sys.path.insert(0, str(R38))
import eu_audit as a
import run_full as full
from eu_audit import require, sha

base = full.base
METHODS = a.SYMS
GRID = (100, 200, 400, 800)


def sources():
    files = [
        HERE / "ew_full.py",
        ROOT / "docs/EULER-WAVE-SYNTHESIS.md",
        R38 / "eu_audit.py",
        R38 / "timing.c",
        ROOT / "tools/ew_synthesis.py",
        ROOT / "tools/ew_emit_c.py",
    ]
    files += [HERE / "generated.inc", HERE / "sweeps.c.inc", ROOT / "tools/bg_synthesis.py"]
    return {**full.sources(), **{str(p.relative_to(ROOT)): sha(p) for p in sorted(files)}}


def flags():
    return [
        *full.FLAGS,
        "-Wno-unused-function",
        "-Wno-unused-variable",
        "-Wno-unused-parameter",
        "-Wno-strict-prototypes",
    ]


def build(folder, pin):
    import ew_emit_c as emitter

    folder = folder.resolve()
    (folder / "upstream.c").write_bytes(full.public_file(pin))
    units = {"generated": emitter.generated_source(), "public": emitter.public_source(pin_path=pin)}
    for k, src in units.items():
        (folder / (k + ".c")).write_bytes(src)
    image = folder / "quadrant.dylib"
    darwin = sys.platform == "darwin"
    linker = ["-Wl,-install_name,@rpath/quadrant.dylib"] if darwin else []
    args = [
        "clang",
        *flags(),
        "-I",
        str(folder),
        "-I",
        str(full.OLD),
        "-shared",
        *linker,
        str(folder / "generated.c"),
        str(folder / "public.c"),
        str(R38 / "timing.c"),
        "-lm",
        "-o",
        str(image),
    ]
    command = subprocess.run([*args, "-###"], cwd=ROOT, text=True, capture_output=True, check=True)
    cc1 = [shlex.split(line) for line in command.stderr.splitlines() if '"-cc1"' in line]
    unsafe = {
        "-ffast-math",
        "-ffp-contract=fast",
        "-ffp-contract=on",
        "-fno-signed-zeros",
        "-menable-unsafe-fp-math",
        "-menable-no-infs",
        "-menable-no-nans",
        "-fassociative-math",
        "-ffinite-math-only",
        "-freciprocal-math",
        "-fapprox-func",
    }
    require(
        len(cc1) == 3
        and all(
            {"-O3", "-std=c11", "-ffp-contract=off", "-emit-llvm-bc", "-flto=full"} <= set(job)
            and not unsafe.intersection(job)
            for job in cc1
        ),
        "unsafe compilation",
    )
    subprocess.run(args, cwd=ROOT, check=True)
    return {
        "args": [v.replace(str(folder), "$BUILD").replace(str(ROOT), "$ROOT") for v in args],
        "compiler": subprocess.check_output(["clang", "--version"], text=True).splitlines()[0],
        "units": {k: full.digest(src) for k, src in units.items()},
        "source_sha256": sha(folder / "upstream.c"),
        "library_sha256": sha(image),
    }


def gaps(left, right):
    require(left.shape == right.shape and left.dtype == right.dtype == np.float64, "incompatible fields")
    delta = {
        "conserved": float(np.max(abs(left - right))),
        "pressure": float(np.max(abs(base.pressure(left) - base.pressure(right)))),
    }
    require(all(0 <= v <= 5e-8 for v in delta.values()), f"field mismatch {delta}")
    return delta


def policy(x, y):
    require(all(x[k] == y[k] for k in ("steps", "workers", "flattened", "retries")), "policy mismatch")


def small(lib, paths, expected):
    # Collect both sets of exact 1D errors, serial/parallel checks and invalid-input checks.
    report = {"runs": []}
    fixtures = []
    for key, fn in paths.items():

        def advance(_, q, end, workers):
            q = np.ascontiguousarray(q)
            out, stats = full.invoke(fn, expected[key], q, end, workers)
            inputs = {
                "input_sha256": full.digest(q.tobytes()),
                "shape": list(q.shape),
                "end": end,
                "partitions": workers,
            }
            if key == "generated":
                fixtures.append((inputs, out, stats))
            else:
                prev, other, info = fixtures[len(report["runs"])]
                require(inputs == prev, "different small cases")
                policy(info, stats)
                report["runs"].append(
                    {**inputs, "generated": info, "public": stats, "gaps": gaps(other, out)}
                )
            return out, dict(stats)

        api = SimpleNamespace(ck_euler_solve=fn)
        report[key] = {
            "geometry": full.checks.check_geometry(api, advance, base.quadrant, base.Config, base.Report),
            "riemann": full.checks.test_riemann(api, advance),
        }
    require(len(report["runs"]) == len(fixtures) == 21, "missing cases")
    q = base.quadrant(12)
    full.invoke(paths["generated"], expected["generated"], q, 0.025, 1)
    try:
        full.invoke(paths["public"], expected["generated"], q, 0.025, 1)
    except ValueError as exc:
        require(str(exc) == "wrong solver dispatch", "bad control")
        report["rejected_dispatch"] = True
    else:
        raise ValueError("wrong dispatch accepted")
    return report


def diagnostics(q, out, info):
    rho = out[:, :, 0]
    p = base.pressure(out)
    info.update(
        rho_symmetry=float(np.max(abs(rho - rho.T))),
        pressure_symmetry=float(np.max(abs(p - p.T))),
        input_sha256=full.digest(q.tobytes()),
    )
    require(max(info["rho_symmetry"], info["pressure_symmetry"]) <= 5e-7, "diagonal symmetry")
    if len(q) == 800:
        a.check_report(info)
    return info


def restriction(coarse, fine):
    restricted = base.restrict(fine)
    require(coarse.shape == restricted.shape, "incorrect refinement")
    return {
        "density": float(np.mean(abs(coarse[:, :, 0] - restricted[:, :, 0]))),
        "pressure": float(np.mean(abs(base.pressure(coarse) - base.pressure(restricted)))),
    }


def refine(report, paths, expected, reference, folder):
    require(sha(reference) == a.RAW, "incorrect R38 grid")
    ref = np.load(reference, allow_pickle=False)
    previous = {}
    rows = report["grids"] = []
    for n in GRID:
        q = base.quadrant(n)
        row = {"side": n, "paths": {}, "differences": {}}
        rows.append(row)
        for key, fn in paths.items():
            print("Checking", n, key, flush=True)
            field, info = full.invoke(fn, expected[key], q, 0.8, 8)
            row["paths"][key] = diagnostics(q, field, info)
            if key in previous:
                diff = row["differences"][key] = restriction(previous[key], field)
                if len(rows) > 2:
                    require(
                        all(0 <= v < rows[-2]["differences"][key][k] for k, v in diff.items()),
                        "failed refinement",
                    )
            if n == 800:
                row.setdefault("against_R38", {})[key] = gaps(field, ref)
                np.save(folder / (key + ".npy"), field, allow_pickle=False)
            previous[key] = field
        policy(*row["paths"].values())
        row["gaps"] = gaps(previous["generated"], previous["public"])


def run(folder, pin, reference):
    folder.mkdir(parents=True, exist_ok=False)
    report = {"passed": False, "system": platform.platform(), "sources": sources()}
    with (folder / "checks.json").open("x") as log:
        try:
            report["build"] = build(folder, pin)
            lib = ct.CDLL(str(folder / "quadrant.dylib"))
            paths = {k: full.typed(getattr(lib, sym)) for k, sym in METHODS.items()}
            expected = {"generated": lib["ck_euler_solve"], "public": lib["lanyon_euler_solve"]}
            require(len({full.address(f) for f in paths.values()}) == 2, "aliased entry points")
            report["probe"] = full.checks.probe_components(lib)
            require(report["probe"]["all_match_threshold"], "pinned probe")
            report["small"] = small(lib, paths, expected)
            if reference is not None:
                require(sys.platform == "darwin" and platform.machine() == "arm64", "requires Apple arm64")
                refine(report, paths, expected, reference, folder)
                report["reference"] = sha(reference)
            require(
                report["sources"] == sources()
                and sha(folder / "quadrant.dylib") == report["build"]["library_sha256"],
                "source or binary drift",
            )
            report["passed"] = True
        except BaseException as exc:
            report["error"] = repr(exc)
            raise
        finally:
            json.dump(report, log, indent=2, allow_nan=False)
            log.write("\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("folder", type=Path)
    ap.add_argument("--source", type=Path, required=True)
    ap.add_argument("--reference", type=Path, help="Include refinement checks through 800 square")
    args = ap.parse_args()
    run(args.folder.resolve(), args.source, args.reference)
