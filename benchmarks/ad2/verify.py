"""Check the recorded benchmark against this checkout without timing any solves."""
import json
import math
from pathlib import Path

import numpy as np

from run import HERE, ROOT, SHA, URL, SEED, PATHS, digest, summarize


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify(record):
    meta = record["metadata"]
    require((meta["source"], meta["upstream_sha256"], meta["seed"], meta["threads"])
            == (URL, SHA, SEED, 1), "unexpected experiment settings")
    expected = {"solver/ck_ad2.c", "solver/ck_ad2.h", "tools/ad2.py", "docs/AD2-PRD.md",
                "benchmarks/ad2/adapter.c", "benchmarks/ad2/reference.py", "benchmarks/ad2/run.py"}
    require(set(meta["hashes"]) == expected, "missing source hash")
    for path, sha in meta["hashes"].items():
        require(digest((ROOT/path).read_bytes()) == sha, f"source changed: {path}")
    require(0 <= meta["reference_max_change"] <= 1e-5, "reference did not converge")
    rows = record["batches"]
    require(len(rows) == 50, "expected 50 primary batches")
    for i, row in enumerate([*rows, record["shear"]]):
        shift = [37*i % 256, 73*i % 256] if i < 50 else [0, 0]
        require(row["shift"] == shift, "unexpected translation")
        j = i % 5 if i < 50 else 0
        require(list(row["methods"]) == PATHS[j:] + PATHS[:j], "unexpected order")
        for name, m in row["methods"].items():
            require(all(math.isfinite(x) for x in m.values()), "nonfinite metric")
            increment = m["dt"] * m["max_abs_divergence"]
            total = math.expm1(m["steps"] * math.log1p(increment))
            for span, inc in (("per_step", increment), ("full_run", total)):
                factor = math.nextafter(1 + inc, math.inf) if inc else 1.0
                require(math.isclose(m["sup_growth_increment_" + span], inc, rel_tol=1e-13)
                        and m["sup_growth_factor_estimate_" + span] == factor,
                        f"incorrect growth estimate in row {i}, {name}")
            require(m["ns"] > 0 and m["steps"] == 583 and m["dt"] == 1/583
                    and 0 <= m["max_peclet"] <= 2
                    and 0 <= m["max_abs_divergence"] <= 1e-11
                    and m["minimum"] >= 0 and 0 <= m["max_error"] <= .01 - .0001
                    and 0 <= m["max_relative_mass_drift"] <= 1e-11
                    and 0 <= m["max_difference_vs_ck"] <= (0 if name == "ck" else 1e-10)
                    and m["passed"] is True, f"failed check in row {i}, {name}")
    stats = summarize(rows, record["shear"])
    saved = record["summary"]
    for key in ("eligible", "direct_2x", "beats_precomputed", "error_plus_allowance"):
        require(stats[key] == saved[key], f"incorrect verdict for {key}")
    require(stats["worst_error"] == saved["worst_error"], "incorrect worst error")
    for group in ("ratios", "median_ms"):
        require(set(stats[group]) == set(saved[group]), f"missing {group}")
        for key, value in stats[group].items():
            if group == "ratios":
                for field, x in value.items():
                    np.testing.assert_allclose(x, saved[group][key][field], rtol=1e-12, atol=0)
            else:
                np.testing.assert_allclose(value, saved[group][key], rtol=1e-12, atol=0)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result", nargs="?", type=Path, default=HERE/"results-m4-max.json")
    verify(json.loads(parser.parse_args().result.read_text()))
    print("Source hashes, 255 solve records, thresholds and paired statistics agree.")
