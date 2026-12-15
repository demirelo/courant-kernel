"""Count actual directional stage work in a separate untimed build."""

import argparse
import ctypes as ct
import json
from pathlib import Path
import tempfile

import numpy as np

import native


VELOCITIES = ((1.0, -0.5, 0.25), (-1.0, 0.5, -0.25), (1.0, 0.0, -0.5))
GRIDS = (32, 64)


def check(lib, n, velocity, provider):
    cells = n ** 3
    state = ((np.arange(cells, dtype=np.int64).reshape(n, n, n) % 23 - 11) * (1.0 / 16.0))
    out = np.full_like(state, np.nan)
    config = native.config(n, velocity)
    stats = native.Stats()
    native.reset_sweep_counts(lib)
    solve = getattr(lib, native.PROVIDERS[provider])
    status = solve(ct.byref(config), native.pointer(state), native.pointer(out), ct.byref(stats), native.Observer(), None)
    sweeps = native.read_sweep_counts(lib)
    rhs = 2 * config.steps
    expected = [rhs, rhs * cells, rhs * cells, rhs * cells]
    return {"n": n, "velocity": list(velocity), "provider": provider, "solve_status": status,
            "accepted_steps": stats.steps, "rhs_evaluations": stats.rhs_evaluations,
            "observed_by_axis": sweeps, "expected_per_axis": expected,
            "initial_sha256": native.field_sha256(state), "output_sha256": native.field_sha256(out),
            "pass": status == 0 and stats.steps == config.steps and stats.rhs_evaluations == rhs
            and bool(np.isfinite(out).all()) and all(row == expected for row in sweeps)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--pin", type=Path)
    parser.add_argument("--cc", default="clang")
    args = parser.parse_args()
    native.require(not args.out.exists(), "Choose a new report file")
    with tempfile.TemporaryDirectory(prefix="ck-advection-count-") as folder:
        path, build = native.build(folder, args.pin, args.cc, count=True)
        lib = native.open_library(path)
        rows = [check(lib, n, velocity, provider)
                for n in GRIDS for velocity in VELOCITIES for provider in native.PROVIDERS
                if provider != "raw" or all(velocity)]
    report = {"format": 1, "build": build, "columns": ["entries", "reconstructions", "waves", "updates"],
              "axes": ["x", "y", "z"], "generator": "signed dyadic linear-index field",
              "count_program_sha256": native.sha256(__file__), "rows": rows,
              "pass": all(row["pass"] for row in rows)}
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    return 0 if report["pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
