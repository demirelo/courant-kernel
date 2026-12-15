"""Validate the numerical evidence without any native bindings."""

import itertools
import math
from fractions import Fraction

from protocol import BACKGROUNDS, PINS, check_digest, parameters, require

GRIDS = (32, 64, 128, 256)
LIMITS = {
    "max_reference_gap": 1e-11,
    "max_mean_drift": 1e-12,
    "max_range_excess": 1e-11,
    "max_tv_growth": 1e-11,
}
CORE = {"generated", "iso_guarded", "full_guarded"}


def check_case(row, expected, strict=False):
    n, steps = row["n"], row["steps"]
    require(n >= 1 and steps >= 1 and row["time"] == row["dt"] * steps, "inconsistent grid or time")
    dt, nu, speed = [Fraction(row[k]) for k in ("dt", "viscosity", "speed_bound")]
    bound = dt * (3 * speed * n + 2 * nu * n * n)
    require(
        nu > 0
        and dt >= 0
        and speed >= 0
        and 0 <= bound <= 1
        and list(row["step_bound"]) == [bound.numerator, bound.denominator],
        "wrong exact step bound",
    )
    providers = row["providers"]
    require(set(providers) == expected, "wrong eligible set")
    for key, entry in providers.items():
        require(
            entry["steps"] == steps
            and entry["rhs_evaluations"] == 2 * steps
            and entry["observed_frames"] == 1 + 3 * steps,
            "missing work",
        )
        if strict:
            require(0 < entry["min_signed_cell"] <= speed and entry["zero_pair_faces"] == 0, "lost strict sign")
        for k in ("initial_sha256", "final_sha256", "plain_sha256"):
            check_digest(entry[k])
        require(entry["initial_sha256"] == providers["generated"]["initial_sha256"], "unequal initial fields")
        require(
            entry["final_sha256"] == entry["plain_sha256"] and entry["plain_observed_bits_match"] is True,
            "unmatched plain run",
        )
        if key in PINS:
            require(
                entry["zero_pair_faces"] == 0
                and entry["final_sha256"] == providers[key.replace("_raw", "_guarded")]["final_sha256"],
                "unguarded run differs",
            )
        require(
            0 <= entry["final_tv"] <= entry["initial_tv"] + 1e-11 and math.isfinite(entry["initial_tv"]),
            "variation increased",
        )
        phases = entry["phase_checks"]
        require(set(map(str, phases)) == {"1", "2", "3"} and len(phases) == 3, "missing phases")
        require(all(p["count"] == steps for p in phases.values()), "missing phase observations")
        for metric, limit in LIMITS.items():
            values = [p[metric] for p in phases.values()]
            k = "max_reference_field_gap" if metric == "max_reference_gap" else metric
            require(
                all(0 <= v <= limit for v in values) and max(values) == entry[k],
                "invalid phase metric " + metric,
            )
    require(
        set(row["max_final_gaps"])
        == expected - {"generated"} | {f"{k}_vs_guarded" for k in PINS if k in expected},
        "missing comparisons",
    )
    require(all(0 <= v <= 1e-11 for v in row["max_final_gaps"].values()), "wrong endpoint")


def check_accuracy_fields(row, b):
    expected = parameters(row["n"], b)
    require(all(row[k] == v for k, v in expected.items()), "incorrect analytic schedule")
    check_case(row, CORE | set(PINS), strict=b != 0.0)


def check_rational(rows):
    import hashlib
    import struct

    def digest(q):
        return hashlib.sha256(struct.pack("<" + "d" * len(q), *map(float, q))).hexdigest()

    jobs = {(kind, n) for kind in ("zero", "positive_constant", "negative_constant") for n in (1, 2, 3, 5)}
    jobs.update(
        (label, n)
        for label, ns in [
            ("signed", (2, 3, 5)),
            ("pulse", (3, 5)),
            ("equality", (1, 2, 4)),
            ("pure_averaging", (1, 2)),
        ]
        for n in ns
    )
    for row in rows:
        n, label = row["n"], row["name"]
        require((label, n) in jobs and row["steps"] == 1, "rational identity")
        jobs.remove((label, n))
        q = [Fraction(*pair) for pair in row["initial_rational"]]
        require(len(q) == n and max(map(abs, q)) <= row["speed_bound"], "rational field")
        if label in ("equality", "pure_averaging"):
            require(row["step_bound"] == [1, 1], "CFL endpoint missing")
        if label == "pure_averaging":
            require(row["speed_bound"] == 0 and all(x == 0 for x in q), "wrong averaging endpoint")
        if label == "pulse":
            require(q == [Fraction(1, 2)] + [0] * (n - 1), "pulse changed")
        if label == "signed":
            require(min(q) < 0 < max(q), "missing sign change")
        if label in ("zero", "positive_constant", "negative_constant"):
            require(
                q == [{"zero": 0, "positive_constant": 0.25, "negative_constant": -0.25}[label]] * n, "constant"
            )
        # Recompute the stencil as incoming waves and within-cell changes.
        # The original rational reference uses a conservative face flux.
        states = []
        zeros = []
        slopes = []
        nu, scale = Fraction(row["viscosity"]), Fraction(row["dt"]) * n
        u = q
        for _ in range(2):
            jump = [u[(i + 1) % n] - x for i, x in enumerate(u)]
            slope = [sorted((Fraction(0), jump[i - 1], delta))[1] for i, delta in enumerate(jump)]
            slopes.append(sum(s != 0 for s in slope))
            l = [x + s / 2 for x, s in zip(u, slope, strict=True)]
            r = [u[(i + 1) % n] - slope[(i + 1) % n] / 2 for i in range(n)]
            a = [max(abs(x), abs(y)) for x, y in zip(l, r, strict=True)]
            zeros.append(a.count(0))

            def wave(j, sign, l=l, r=r, a=a):
                return ((l[j] + r[j]) / 2 + sign * a[j]) * (r[j] - l[j]) / 2

            u = [
                x - scale * (wave(i - 1, 1) + wave(i, -1) + x * slope[i] - nu * n * (jump[i] - jump[i - 1]))
                for i, x in enumerate(u)
            ]
            states.append(u)
        states.append([(x + y) / 2 for x, y in zip(q, u, strict=True)])
        require(
            row["oracle_sha256"] == list(map(digest, states))
            and row["nonzero_slopes"] == slopes
            and row["zero_pair_faces"] == zeros,
            "rational stage changed",
        )
        check_case(row, CORE if any(zeros) else CORE | set(PINS))
        for entry in row["providers"].values():
            require(
                entry["initial_sha256"] == digest(q) and entry["max_reference_field_gap"] <= 1e-12,
                "rational gap",
            )
        if label == "signed" and n == 5:
            require(
                set(row["mutations"]) == {"viscosity_sign", "viscosity_factor", "dx_power", "seam", "slope"}
                and all(1e-4 < gap < math.inf for gap in row["mutations"].values()),
                "ineffective negative control",
            )
    require(not jobs, "missing small-grid case")


def check_controls(data):
    import struct

    probes = data["public_probes"]
    require(
        probes["parameter_values"] == [-1 / 64, 0, 1 / 64]
        and probes["parameter_valid"] == {p: [False, False, True] for p in (CORE | set(PINS)) - {"generated"}},
        "invalid viscosity accepted",
    )
    names = {"ascending", "descending_seam", "extremum", "negative_constant", "one_zero", "both_zero"}
    names.update(
        k + "_" + s for k in ("tiny", "subnormal") for s in ("up", "down", "one_positive", "one_negative")
    )
    expected = {(f, n) for f in ("iso", "full") for n in names}
    for row in probes["cases"]:
        f, name = row["family"], row["name"]
        require((f, name) in expected and row["viscosity"] == 1 / 64, "wrong probe")
        expected.remove((f, name))
        raw, guard = f + "_raw", f + "_guarded"
        zero = name == "both_zero"
        require(
            row["raw_zero_pair_nan"] is zero and row["nonzero_pair_bits_match"] is (None if zero else True),
            "guard eligibility",
        )
        for method in (raw, guard):
            observed = row["providers"][method]
            require(observed["parameter_valid"] is True, "positive viscosity rejected")
            for k, v in row["expected"].items():
                value = observed[k]
                if zero and method == raw and k in ("minus", "plus"):
                    require(value == "NaN", "lost original zero-pair failure")
                else:
                    require(abs(value - v) <= max(4 * math.ulp(v), 2e-15 * abs(v)), "failed public probe")
            bits = [
                "NaN" if observed[k] == "NaN" else struct.pack("<d", observed[k]).hex()
                for k in ("minus", "plus")
            ]
            require(bits == row["split_bits"][method], "signed zero bits differ")
        require(zero or row["split_bits"][raw] == row["split_bits"][guard], "guard affected nonzero pair")
    require(not expected, "missing probe")
    errors = {
        "unstable": 2,
        "one_ulp_above_bound": 2,
        "invalid_viscosity": 1,
        "invalid_speed_bound": 1,
        "nonfinite_input": 4,
        "observer_abort": 5,
    }
    expected = {
        (p, k, 2 if k == "one_ulp_above_bound" else 5): v for p in CORE | set(PINS) for k, v in errors.items()
    }
    expected.update(
        {(p, k, n): 4 for p in PINS for k, ns in (("raw_zero", (1, 3, 5)), ("raw_pulse", (3, 5))) for n in ns}
    )
    for row in data["rollback"]:
        key = row["provider"], row["name"], row["n"]
        require(
            key in expected and row["status"] == expected.pop(key) and row["output_unchanged"] is True,
            "rollback",
        )
    require(not expected, "missing rollback")


def check_validation(data):
    require(data["passed"] is True and data["gate_failures"] == [], "accuracy failures")
    for key, target in {
        "field_tolerance": 1e-11,
        "physical_tolerance": 1e-11,
        "mean_tolerance": 1e-12,
        "rational_tolerance": 1e-12,
        "minimum_order": 1.5,
        "case_count": 12,
        "rational_case_count": 22,
        "observed_solve_count": 150,
        "observed_frame_count": 44985,
    }.items():
        require(data[key] == target, "incorrect " + key)
    check_rational(data["rational_cases"])
    check_controls(data)
    backgrounds = {**BACKGROUNDS, "zero": 0.0}
    jobs = {(name, n) for name in backgrounds for n in GRIDS}
    cases = {}
    for row in data["cases"]:
        key = row["name"], row["n"]
        require(key in jobs, "unexpected accuracy case")
        jobs.remove(key)
        b = backgrounds[row["name"]]
        require(
            row["b"] == b and abs(row["analytic_mean"] - b) <= 1e-12 and row["oracle_zero_pair_faces"] == 0,
            "incorrect analytic case",
        )
        for phase in ("initial_analytic", "final_analytic"):
            check = row[phase]
            require(
                check["rounded_equal"] is True
                and check["checked_cells"] == row["n"]
                and check["precision_bits"] == [192, 256]
                and 0 <= check["max_enclosure_radius"] < 1e-45,
                "invalid analytic enclosure",
            )
        check_digest(row["analytic_sha256"])
        check_accuracy_fields(row, b)
        cases[key] = row
    require(not jobs, "missing grid")
    remaining = {(name, p) for name in backgrounds for p in CORE | set(PINS)}
    for item in data["convergence"]:
        name, p = item["name"], item["provider"]
        require((name, p) in remaining and tuple(item["grids"]) == GRIDS, "missing refinement case")
        remaining.remove((name, p))
        vals = [cases[name, n]["mean_absolute_errors"][p] for n in GRIDS]
        require(vals == item["errors"] and vals[0] > vals[1] > vals[2] > vals[3] > 0, "nondecreasing errors")
        orders = [math.log2(a / b) for a, b in itertools.pairwise(vals)]
        require(
            orders[-1] >= 1.5
            and item["decreasing"] is True
            and item["passed"] is True
            and all(
                math.isclose(a, b, abs_tol=1e-13, rel_tol=1e-13)
                for a, b in zip(orders, item["orders"], strict=True)
            ),
            "failed order check",
        )
    require(not remaining, "missing order evidence")
    return {key: row["providers"] for key, row in cases.items()}
