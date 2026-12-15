"""Replay the stored mathematical checks without calling a native solver."""

import hashlib
import itertools
import math
import struct
from fractions import Fraction

from protocol import BACKGROUNDS, check_digest, parameters, require

GRIDS = {2: (32, 64, 128), 3: (16, 32, 64)}
CORE = {"generated", "guarded"}
ALL = CORE | {"raw"}
LIMITS = {"max_reference_field_gap": 1e-11, "max_mean_drift": 1e-12, "max_range_excess": 1e-11}


def digest(states):
    return hashlib.sha256(struct.pack("<" + "d" * len(states), *map(float, states))).hexdigest()


def rational_stages(q, d, n, dt, nu):
    """Rebuild each stage from waves and within-cell changes in flat memory order."""
    frames, slopes, zeros = [], [], []
    u = q
    for _ in range(2):
        accum = [Fraction(0)] * len(q)
        slopes.append([])
        zeros.append([])
        for axis in range(d):
            stride = n**axis
            span = stride * n
            nxt = [i + stride if i % span < span - stride else i + stride - span for i in range(len(q))]
            prv = [i - stride if i % span >= stride else i - stride + span for i in range(len(q))]
            jump = [u[j] - x for x, j in zip(u, nxt, strict=True)]
            slope = [sorted((0, jump[k], v))[1] for k, v in zip(prv, jump, strict=True)]
            slopes[-1].append(sum(v != 0 for v in slope))
            l = [x + Fraction(v, 2) for x, v in zip(u, slope, strict=True)]
            r = [u[j] - Fraction(slope[j], 2) for j in nxt]
            speed = [max(abs(x), abs(y)) for x, y in zip(l, r, strict=True)]
            zeros[-1].append(speed.count(0))

            def wave(j, sign, l=l, r=r, speed=speed):
                return ((r[j] + l[j]) / 2 + sign * speed[j]) * (r[j] - l[j]) / 2

            for i, x in enumerate(u):
                k = prv[i]
                accum[i] += wave(k, 1) + wave(i, -1) + x * slope[i] - nu * n * (jump[i] - jump[k])
        u = [x - dt * n * du for x, du in zip(u, accum, strict=True)]
        frames.append(u)
    frames.append([(x + y) / 2 for x, y in zip(q, u, strict=True)])
    return list(map(digest, frames)), slopes, zeros


def check_analytic(check, d, n, diagonal):
    require(
        check["precision_bits"] == [192, 256]
        and check["checked_phases"] == n
        and check["rounding_certified"] is True,
        "uncertified rounding",
    )
    require(0 <= check["max_enclosure_radius"] < 1e-30, "cell enclosure too wide")
    if not diagonal:
        return
    require(check["fourier_terms"] == 64 and 0 < check["fourier_tail_bound"] < 1e-30, "tail estimate")
    require(
        check["quadrature_order"] == 28
        and [q["phase"] for q in check["quadrature"]] == [0, n // 3, 3 * n // 4],
        "quadrature sampling",
    )
    bound = 4 * (d - 1) * (4 / n) ** 56 / (1 - 4 / n)
    for q in check["quadrature"]:
        require(
            math.isclose(q["quadrature_remainder_bound"], bound, rel_tol=1e-13)
            and 0 <= q["gap"] <= bound + 2 * check["max_enclosure_radius"] + 1e-50,
            "quadrature disagreement",
        )


def check_case(row, strict=False):
    d, n, steps = row["d"], row["n"], row["steps"]
    require(d in GRIDS and n >= 1 and steps >= 1 and row["time"] == row["dt"] * steps, "grid or time")
    dt, nu, speed = [Fraction(row[k]) for k in ("dt", "viscosity", "speed_bound")]
    bound = d * dt * (3 * speed * n + 2 * nu * n * n)
    require(
        nu > 0
        and dt >= 0
        and speed >= 0
        and 0 <= bound <= 1
        and row["step_bound"] == [bound.numerator, bound.denominator],
        "exact step bound",
    )
    providers = row["providers"]
    require(set(providers) == ALL, "missing provider")
    for name, entry in providers.items():
        require(
            entry["steps"] == steps
            and entry["rhs_evaluations"] == 2 * steps
            and entry["observed_frames"] == 1 + 3 * steps,
            "wrong frame count",
        )
        check_digest(entry["initial_sha256"])
        require(
            entry["initial_sha256"] == providers["generated"]["initial_sha256"]
            and entry["plain_observed_bits_match"] is True,
            "input or observer mismatch",
        )
        zeros = entry["zero_pair_faces_by_axis"]
        require(len(zeros) == d and all(type(v) is int and v >= 0 for v in zeros), "zero counts")
        phases = entry["phase_checks"]
        require(set(map(str, phases)) == {"1", "2", "3"} and len(phases) == 3, "missing phases")
        failure = entry["first_nonfinite"]
        if failure is not None:
            require(
                name == "raw"
                and not strict
                and entry["status"] == 4
                and entry["rollback_output_unchanged"] is True
                and entry["plain_sha256"] is None
                and entry["final_sha256"] is None,
                "unexpected nonfinite result",
            )
            require(
                failure["phase"] in (1, 2)
                and 1 <= failure["step"] <= steps
                and any(zeros)
                and any(failure["preceding_zero_pairs_by_axis"])
                and 1 <= failure["nan_cells"] <= n**d,
                "raw failure lacks zero pair",
            )
        else:
            require(
                entry["status"] == 0 and entry["plain_sha256"] == entry["final_sha256"], "wrong plain outcome"
            )
            check_digest(entry["final_sha256"])
            if name == "raw":
                require(
                    not any(zeros) and entry["final_sha256"] == providers["guarded"]["final_sha256"],
                    "wrong guard behavior",
                )
        for k, p in phases.items():
            count = steps if failure is None else failure["step"] - 1 + (int(k) < failure["phase"])
            require(p["count"] == count, "missing phase observations")
        for k, limit in LIMITS.items():
            values = [p[k] for p in phases.values()]
            require(all(0 <= v <= limit for v in values) and max(values) == entry[k], "phase metric " + k)
        if strict:
            require(
                0.25
                <= entry["min_signed_cell"]
                == entry["min_signed_trace"]
                <= entry["max_signed_cell"]
                <= 0.75
                and not any(zeros),
                "signed trace envelope",
            )
    raw_ok = providers["raw"]["status"] == 0
    gaps = row["max_final_gaps"]
    require(
        set(gaps) == ({"guarded", "raw", "raw_vs_guarded"} if raw_ok else {"guarded"})
        and all(0 <= v <= 1e-11 for v in gaps.values()),
        "endpoint gaps",
    )
    if raw_ok:
        require(gaps["raw_vs_guarded"] == 0 and gaps["raw"] == gaps["guarded"], "nonzero guard difference")


def check_rational(rows):
    jobs = {
        (d, n, name)
        for d in GRIDS
        for n in (1, 2, 3, 5)
        for name in ("zero", "positive_constant", "negative_constant")
    }
    jobs.update((d, n, "signed") for d in GRIDS for n in (2, 3, 5))
    jobs.update((d, n, name) for d in GRIDS for n, name in ((5, "patch"), (2, "bound"), (2, "pure_averaging")))
    for row in rows:
        d, n, name = row["d"], row["n"], row["name"]
        require((d, n, name) in jobs and row["steps"] == 1, "rational case identity")
        jobs.remove((d, n, name))
        check_case(row)
        q = [Fraction(*pair) for pair in row["initial_rational"]]
        require(len(q) == n**d and max(map(abs, q)) <= row["speed_bound"], "rational size or speed")
        dt, nu = map(Fraction, (row["dt"], row["viscosity"]))
        exact = Fraction(*row["exact_dt"])
        require(float(exact) == dt and nu == (1 / 16 if name == "bound" else 1 / 64), "stored coefficients")
        if name in ("bound", "pure_averaging"):
            rate = d * (3 * Fraction(row["speed_bound"]) * n + 2 * nu * n * n)
            require(
                exact * rate == 1
                and (dt == exact if d == 2 else dt < exact < Fraction(math.nextafter(float(dt), math.inf))),
                "CFL endpoint",
            )
        else:
            require(exact == Fraction(1, 128), "rational step size")
        for i, v in enumerate(q):
            coords = [i // n**j % n for j in range(d)]
            if name == "signed":
                want = Fraction(
                    (sum(x * y for x, y in zip(coords, (3, 9, 13))) + 5 * coords[0] * coords[1] + 1) % 23 - 11,
                    16,
                )
            elif name == "patch":
                want = 0.5 if coords[0] in (1, 2) and all(x == 1 for x in coords[1:]) else 0
            elif name == "bound":
                want = 0.25 * (-1) ** sum(coords)
            else:
                want = {"zero": 0, "pure_averaging": 0, "positive_constant": 0.25, "negative_constant": -0.25}[
                    name
                ]
            require(v == want, "altered rational stencil")
        hashes, slopes, zeros = rational_stages(q, d, n, dt, nu)
        require(
            row["oracle_sha256"] == hashes
            and row["nonzero_slopes_by_axis"] == slopes
            and row["zero_pair_faces_by_axis"] == zeros,
            "rational phase mismatch",
        )
        if name in ("patch", "pure_averaging", "zero"):
            require(all(zeros[0]) and row["providers"]["raw"]["status"] == 4, "missing raw failure")
        for r in row["providers"].values():
            require(
                r["initial_sha256"] == digest(q) and r["max_reference_field_gap"] <= 1e-12, "rational endpoint"
            )
        mutations = (
            {
                label + "_" + a
                for a in "xyz"[:d]
                for label in (
                    "axis",
                    "seam",
                    "flux_sign",
                    "viscosity_sign",
                    "viscosity_factor",
                    "dx_power",
                    "slope",
                )
            }
            if name == "signed" and n == 5
            else set()
        )
        require(
            set(row["mutations"]) == mutations and all(1e-4 < v < math.inf for v in row["mutations"].values()),
            "ineffective negative control",
        )
    require(not jobs, "missing rational case")


def check_probes(probes):
    validators = {(d, i, p) for d in GRIDS for i in range(d) for p in ALL}
    for r in probes["parameter_valid"]:
        validators.remove((r["d"], r["axis"], r["provider"]))
        require(
            r["viscosities"] == [-1 / 64, 0, 1 / 64] and r["valid"] == [False, False, True],
            "invalid viscosity accepted",
        )
    require(not validators, "missing validator")
    special = {"both_zero", "subnormal_negative", "subnormal_positive", "tiny_negative", "tiny_positive"}
    jobs = {
        (d, a, i, "seam" if i // 4**a % 4 == 3 else "interior")
        for d in GRIDS
        for a in range(d)
        for i in range(4**d)
    }
    jobs.update((d, a, 0, name) for d in GRIDS for a in range(d) for name in special)
    components = {(d, a, k) for d in GRIDS for a in range(d) for k in range(d)}
    for row in probes["cases"]:
        d, a, i, name = row["d"], row["axis"], row["cell"], row["name"]
        require(
            (d, a, i, name) in jobs and row["n"] == 4 and row["xyz"] == [i // 4**k % 4 for k in range(d)],
            "probe identity",
        )
        jobs.remove((d, a, i, name))
        expected = row["expected"]
        require(
            len(expected["gradient"]) == d and expected["viscous_flux"] == expected["gradient"][a] / 64,
            "normal projection",
        )
        if name not in special:
            for k, v in enumerate(expected["gradient"]):
                if v != 0:
                    components.discard((d, a, k))
        zero = row["raw_zero_pair_nan"]
        require(
            zero
            == (
                name == "both_zero"
                or (
                    name in ("seam", "interior")
                    and expected["minus"] == expected["plus"] == 0
                    and row["providers"]["raw"]["minus"] == "NaN"
                )
            ),
            "wrong zero witness",
        )
        require(
            row["nonzero_pair_bits_match"] is (None if zero else True) and set(row["providers"]) == ALL,
            "guard evidence",
        )
        for provider, values in row["providers"].items():
            require(values["parameter_valid"] is True, "positive parameter rejected")
            for key, value in expected.items():
                actual = values[key]
                if zero and provider == "raw" and key in ("minus", "plus"):
                    require(actual == "NaN", "expected raw failure")
                else:
                    pairs = zip(actual, value, strict=True) if key == "gradient" else [(actual, value)]
                    require(
                        all(abs(x - y) <= max(4 * math.ulp(y), 2e-14 * abs(y)) for x, y in pairs),
                        "component mismatch",
                    )
            bits = [
                "NaN" if values[k] == "NaN" else struct.pack("<d", values[k]).hex() for k in ("minus", "plus")
            ]
            require(bits == row["split_bits"][provider], "split sign mismatch")
        require(zero or row["split_bits"]["raw"] == row["split_bits"]["guarded"], "changed nonzero waves")
    require(not jobs and not components, "missing gradient witness")


def check_validation(data):
    require(data["passed"] is True and data["gate_failures"] == [], "accuracy failed")
    for key, value in {
        "case_count": 63,
        "rational_case_count": 36,
        "observed_solve_count": 297,
        "field_tolerance": 1e-11,
        "mean_tolerance": 1e-12,
        "rational_tolerance": 1e-12,
        "range_tolerance": 1e-11,
        "minimum_order": 1.3,
    }.items():
        require(data[key] == value, "wrong " + key)
    check_probes(data["public_probes"])
    check_rational(data["rational_cases"])
    errors = {
        "one_ulp_above_bound": 2,
        "invalid_viscosity": 1,
        "invalid_speed_bound": 1,
        "nonfinite_input": 4,
        "observer_abort": 5,
    }
    jobs = {(d, k, m): v for d in GRIDS for k, v in errors.items() for m in ALL}
    for r in data["rollback"]:
        key = (r["d"], r["name"], r["provider"])
        require(
            r["n"] == 2 and key in jobs and jobs.pop(key) == r["status"] and r["output_unchanged"] is True,
            "rollback failure",
        )
        check_digest(r["input_sha256"])
        require(
            r["steps"] == int(r["name"] == "observer_abort") and r["rhs_evaluations"] == 2 * r["steps"],
            "rollback progress",
        )
    require(not jobs, "missing rollback")
    backgrounds = {**BACKGROUNDS, "zero": 0.0}
    cases = {}
    series = {(d, f, name) for d in GRIDS for f in (*"xyz"[:d], "diagonal") for name in backgrounds}
    remaining = series.copy()
    for r in data["continuous_pde_checks"]:
        key = r["d"], r["fixture"], r["name"]
        require(key in remaining and r["b"] == backgrounds[key[-1]], "PDE sample identity")
        remaining.remove(key)
        targets = [(0, 1 / 8), (1 / 16, 3 / 8), (1 / 16, 13 / 16)]
        require(
            [(a["t"], a["phase_coordinate"]) for a in r["samples"]] == targets
            and all(0 <= a["abs_residual_bound"] <= 1e-50 for a in r["samples"]),
            "PDE residual",
        )
    require(not remaining, "missing PDE sample")
    jobs = {(*key, n) for key in series for n in GRIDS[key[0]]}
    for row in data["cases"]:
        d, f, name, n = [row[k] for k in ("d", "fixture", "name", "n")]
        key = (d, f, name, n)
        require(key in jobs, "unexpected accuracy case")
        jobs.remove(key)
        b = backgrounds[name]
        expected = parameters(d, n, b)
        require(all(row[k] == v for k, v in expected.items()), "analytic schedule")
        lo, hi = row["initial_range"]
        require(
            row["b"] == b and abs(row["analytic_mean"] - b) <= 1e-12 and b - 0.25 <= lo < b < hi <= b + 0.25,
            "background or initial range",
        )
        for k in ("initial_analytic", "final_analytic"):
            check_analytic(row[k], d, n, f == "diagonal")
        check_digest(row["analytic_sha256"])
        check_case(row, strict=b != 0)
        valid = {p for p, r in row["providers"].items() if r["status"] == 0}
        require(set(row["mean_absolute_errors"]) == valid, "missing errors")
        cases[key] = row
    require(not jobs, "missing analytic case")
    jobs = {(*key, p) for key in series for p in ALL}
    for r in data["convergence"]:
        d, f, name, p = [r[k] for k in ("d", "fixture", "name", "provider")]
        key = d, f, name, p
        require(key in jobs, "unknown convergence case")
        jobs.remove(key)
        active = {
            n: cases[d, f, name, n]["mean_absolute_errors"][p]
            for n in GRIDS[d]
            if p in cases[d, f, name, n]["mean_absolute_errors"]
        }
        missing = sorted(set(GRIDS[d]) - set(active))
        vals = list(active.values())
        require(
            r["grids"] == list(active) and vals == r["errors"] and missing == r["unavailable_grids"],
            "refinement levels",
        )
        require(all(0 < v < math.inf for v in vals), "invalid error")
        orders = [math.log2(x / y) for x, y in itertools.pairwise(vals)]
        require(
            all(
                math.isclose(x, y, abs_tol=1e-13, rel_tol=1e-13)
                for x, y in zip(orders, r["orders"], strict=True)
            ),
            "refinement orders",
        )
        if missing:
            require(
                name == "zero" and p == "raw" and r["passed"] is None and r["decreasing"] is None,
                "ineligible raw run",
            )
        else:
            require(
                r["passed"] is True and r["decreasing"] is True and min(orders) > 0 and orders[-1] >= 1.3,
                "failed convergence",
            )
    require(not jobs, "missing convergence")
    frames = sum(
        entry["observed_frames"]
        for r in (*data["cases"], *data["rational_cases"])
        for entry in r["providers"].values()
    )
    require(frames == data["observed_frame_count"], "missing observations")
    return {(name, d, n): row["providers"] for (d, f, name, n), row in cases.items() if f == "diagonal"}
