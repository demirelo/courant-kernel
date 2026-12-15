"""Fixed schedules and paired estimates for the two 1D viscosity implementations."""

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
    "iso_raw": "c56d3da4f73da6458ae12b4ccdf2a89c0235f808",
    "full_raw": "302d7cf8b26da7784f3816aa4128be20bd036a3f",
}
BACKGROUNDS = {"positive": 0.5, "negative": -0.5}
CONDITIONS = [(name, n, path) for n in (128, 256) for name in BACKGROUNDS for path in PINS]
SEEDS = (2026122101, 2026122102)
WARM = 25


def parameters(n, b):
    """Derive this run from the mathematical data, independently of the native configuration."""
    m = abs(Fraction(b)) + Fraction(1, 4)
    speed = 3 * m * n + Fraction(n * n, 32)
    steps = math.ceil(speed * Fraction(5, 18))
    dt = 0.25 / steps
    require(Fraction(dt) * speed <= 1, "rounded step exceeds stability bound")
    return {"n": n, "steps": steps, "dt": dt, "viscosity": 1 / 64, "speed_bound": float(m)}


def schedule(run):
    require(type(run) is int and run in (1, 2), "unknown process")
    rng = random.Random(SEEDS[run - 1])
    warm, pairs = [], []
    for i, (name, n, path) in enumerate(CONDITIONS):
        job = {"name": name, "n": n, "path": path}
        warm.append({**job, "variant": WARM, "first": "ck" if (i + run) % 2 else "public"})
        orders = ["ck", "public"] * (PAIRS // 2)
        rng.shuffle(orders)
        for j, first in enumerate(orders):
            pairs.append({**job, "variant": j, "first": first})
    rng.shuffle(warm)
    rng.shuffle(pairs)
    return warm, pairs


def case_id(row):
    return "{name}-{n}-{path}-{variant}".format(**row)


def interval_seed(run, i):
    return 2026122200 + 100 * run + i


def estimates(reports):
    findings = []
    for i, (name, n, path) in enumerate(CONDITIONS):
        stats = []
        for run, report in enumerate(reports, 1):
            rows = [r for r in report["pairs"] if (r["name"], r["n"], r["path"]) == (name, n, path)]
            seed = interval_seed(run, i)
            stats.append({**plane.summarize(rows, seed), "interval_seed": seed})
        findings.append({"name": name, "n": n, "path": path, "runs": stats, "decision": plane.decision(stats)})
    return {
        "timed_solves": 4 * PAIRS * len(CONDITIONS),
        "unique_inputs_including_warmup": 4 * (1 + PAIRS),
        "physical_cases": 4,
        "ratio": "public_ns / ck_ns per pair",
        "margin": MARGIN,
        "conditions": findings,
    }
