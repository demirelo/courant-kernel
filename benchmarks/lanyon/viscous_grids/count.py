"""Count face and stage work in a separate untimed viscous-grids build."""

import argparse
import ctypes as ct
import json
from pathlib import Path
import tempfile

import numpy as np

import native


GRIDS = {2: (64, 128), 3: (32, 64)}
BACKGROUNDS = (-0.5, 0.5)
PROVIDERS = ("generated", "raw")


def initial_state(d, n, background):
    flat = np.arange(n ** d, dtype=np.int64)
    return (background + ((flat * flat + 3 * flat + flat // n) % 17 - 8) / 64).reshape((n,) * d)


def check(lib, d, n, background, provider):
    q = initial_state(d, n, background)
    out = np.full_like(q, np.nan)
    config = native.config(d, n, background)
    stats = native.Stats()
    native.reset_work_counts(lib)
    solve = getattr(lib, native.PROVIDERS[provider])
    status = solve(ct.byref(config), native.pointer(q), native.pointer(out), ct.byref(stats), native.Observer(), None)
    observed = native.read_work_counts(lib)
    rhs = 2 * config.steps
    expected = {axis: dict(zip(native.WORK_COLUMNS, (rhs, *([n ** d * rhs] * 4))
                              if k < d else (0,) * len(native.WORK_COLUMNS), strict=True))
                for k, axis in enumerate("xyz")}
    return {"d": d, "n": n, "background": background, "provider": provider, "solve_status": status,
            "steps": config.steps, "dt": config.dt, "viscosity": config.viscosity, "speed_bound": config.speed_bound,
            "accepted_steps": stats.steps, "rhs_evaluations": stats.rhs_evaluations,
            "observed": observed, "expected": expected,
            "initial_sha256": native.field_sha256(q), "output_sha256": native.field_sha256(out),
            "pass": status == 0 and stats.steps == config.steps and stats.rhs_evaluations == rhs
            and bool(np.isfinite(out).all()) and observed == expected}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--pin-dir", type=Path)
    parser.add_argument("--cc", default="clang")
    args = parser.parse_args()
    native.require(not args.out.exists(), "Choose a new report file")
    with tempfile.TemporaryDirectory(prefix="ck-viscous-grids-count-") as directory:
        path, build = native.build(directory, args.pin_dir, args.cc, count=True)
        lib = native.open_library(path)
        rows = [check(lib, d, n, b, provider) for d, grids in GRIDS.items() for n in grids
                for b in BACKGROUNDS for provider in PROVIDERS]
    report = {"format": 1, "build": build, "columns": list(native.WORK_COLUMNS),
              "count_program_sha256": native.sha256(__file__), "rows": rows,
              "pass": all(row["pass"] for row in rows)}
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    return 0 if report["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
