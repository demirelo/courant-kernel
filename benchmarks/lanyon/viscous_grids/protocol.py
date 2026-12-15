"""Fixed schedules and paired estimates for the signed 2D and 3D viscosity tests."""

import math
import random
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PLANAR = HERE.parent / "burgers_plane" / "analysis.py"
spec = spec_from_file_location("plane_stats", PLANAR)
plane = module_from_spec(spec)
spec.loader.exec_module(plane)
require, sha, check_digest = plane.require, plane.sha, plane.check_digest
PAIRS, MARGIN = plane.PAIRS, plane.MARGIN

PINS = {
    "2d": "7ae54ba56bd80a054202304bb3c9d9350e3ece22",
    "3d": "0940e3ff261436cab1fc4e2819e5a0bad2e15f8d",
}
BACKGROUNDS = {"positive": 0.5, "negative": -0.5}
GRIDS = ((2, 64), (2, 128), (3, 32), (3, 64))
CONDITIONS = [(name, d, n, "raw") for d, n in GRIDS for name in BACKGROUNDS]
SEEDS = (2026122301, 2026122302)
WARM = 25


def parameters(d, n, b):
    """Derive this run from the mathematical data, independently of the native configuration."""
    m = abs(Fraction(b)) + Fraction(1, 4)
    speed = d * (3 * m * n + Fraction(n * n, 32))
    steps = math.ceil(speed * Fraction(5, 72))
    dt = 0.0625 / steps
    require(Fraction(dt) * speed <= 1, "rounded step exceeds stability bound")
    return {"d": d, "n": n, "steps": steps, "dt": dt, "viscosity": 1 / 64, "speed_bound": float(m)}


def schedule(run):
    require(type(run) is int and run in (1, 2), "unknown process")
    rng = random.Random(SEEDS[run - 1])
    warm, pairs = [], []
    for i, (name, d, n, path) in enumerate(CONDITIONS):
        job = {"name": name, "d": d, "n": n, "path": path}
        warm.append({**job, "variant": WARM, "first": "ck" if (i + run) % 2 else "public"})
        orders = ["ck", "public"] * (PAIRS // 2)
        rng.shuffle(orders)
        for j, first in enumerate(orders):
            pairs.append({**job, "variant": j, "first": first})
    rng.shuffle(warm)
    rng.shuffle(pairs)
    return warm, pairs


def case_id(row):
    return "{name}-{d}d-{n}-{path}-{variant}".format(**row)


def interval_seed(run, i):
    return 2026122400 + 100 * run + i


def estimates(reports):
    findings = []
    for i, (name, d, n, path) in enumerate(CONDITIONS):
        stats = []
        for run, report in enumerate(reports, 1):
            rows = [r for r in report["pairs"] if (r["name"], r["d"], r["n"], r["path"]) == (name, d, n, path)]
            seed = interval_seed(run, i)
            stats.append({**plane.summarize(rows, seed), "interval_seed": seed})
        findings.append(
            {"name": name, "d": d, "n": n, "path": path, "runs": stats, "decision": plane.decision(stats)}
        )
    return {
        "timed_solves": 4 * PAIRS * len(CONDITIONS),
        "unique_inputs_including_warmup": len(CONDITIONS) * (1 + PAIRS),
        "physical_cases": len(CONDITIONS),
        "ratio": "public_ns / ck_ns per pair",
        "margin": MARGIN,
        "conditions": findings,
    }
