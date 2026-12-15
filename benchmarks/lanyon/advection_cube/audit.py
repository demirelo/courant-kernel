"""Recheck advection accuracy evidence with the Python standard library."""

from fractions import Fraction
import hashlib
import math
from random import Random
import re
import struct


GRIDS = (16, 32, 64)
VELOCITIES = {
    "forward": (1.0, -0.5, 0.25), "reverse": (-1.0, 0.5, -0.25), "partial": (1.0, 0.0, -0.5),
    "positive_x": (1.0, 0.0, 0.0), "negative_x": (-1.0, 0.0, 0.0),
    "positive_y": (0.0, 1.0, 0.0), "negative_y": (0.0, -1.0, 0.0),
    "positive_z": (0.0, 0.0, 1.0), "negative_z": (0.0, 0.0, -1.0), "zero": (0.0, 0.0, 0.0),
}
FIELDS = {"mixed": (0.5, 1.3), "patch": (1 / 64, 0.35)}
PROVIDERS = ("generated", "guarded", "raw")
RATIONAL_GRIDS = (1, 2, 3, 5)
RATIONAL_VELOCITIES = ("forward", "reverse", "partial")
FIELD_TOL = 1e-11
PHYSICAL_TOL = 1e-12
RATIONAL_TOL = 1e-12
SHA = re.compile(r"[0-9a-f]{64}")


def require(ok, error):
    if not ok:
        raise ValueError(error)


def real(value):
    require(type(value) in (int, float) and math.isfinite(value), "Expected a finite number")
    return value


def bounded(value, limit, label):
    require(0 <= real(value) <= limit, f"{label} exceeds its tolerance")
    return value


def integer(value, target, label):
    require(type(value) is int and value == target, f"Incorrect {label}")


def digest(value):
    require(type(value) is str and SHA.fullmatch(value), "Malformed SHA-256 digest")
    return value


def vector(data, n):
    require(type(data) in (list, tuple) and len(data) == n, f"Expected a length-{n} vector")
    return tuple(data)


def bits(value):
    return struct.pack(">d", real(value)).hex()


def listed_bits(values):
    return [bits(value) for value in vector(values, 2)]


def exact_velocity(reported, target):
    require(tuple(map(bits, vector(reported, 3))) == tuple(map(bits, target)), "Wrong XYZ velocity")


def indexed(rows, expected, key, label):
    require(type(rows) is list and len(rows) == len(expected), f"Incorrect {label} count")
    found = {}
    for row in rows:
        identity = key(row)
        require(identity in expected and identity not in found, f"Unexpected or repeated {label} {identity}")
        found[identity] = row
    require(found.keys() == expected, f"Missing {label} coverage")
    return found


def eligible(velocity):
    return PROVIDERS if all(VELOCITIES[velocity]) else PROVIDERS[:2]


def check_provider(entry, steps, limit):
    initial, final, plain = (digest(entry[key]) for key in ("initial_sha256", "final_sha256", "plain_sha256"))
    require(entry["plain_observed_bits_match"] is True and plain == final, "Plain and observed output digests differ")
    integer(entry["steps"], steps, "provider step count")
    integer(entry["rhs_evaluations"], 2 * steps, "provider RHS count")
    integer(entry["observed_frames"], 1 + 3 * steps, "observer frame count")
    phases = entry["phase_checks"]
    require(type(phases) is dict and (set(phases) == {1, 2, 3} and all(type(k) is int for k in phases)
                                    or set(phases) == {"1", "2", "3"}), "Wrong Euler and blend phase coverage")
    maxima = [0., 0., 0.]
    for phase in phases.values():
        integer(phase["count"], steps, "phase count")
        values = (bounded(phase["max_reference_gap"], limit, "phase reference error"),
                  bounded(phase["max_mean_drift"], PHYSICAL_TOL, "phase mean drift"),
                  bounded(phase["max_range_excess"], PHYSICAL_TOL, "phase range excess"))
        maxima = [max(a, b) for a, b in zip(maxima, values)]
    for key, want in zip(("max_reference_field_gap", "max_mean_drift", "max_range_excess"), maxima):
        require(real(entry[key]) == want, f"Aggregate {key} does not match the phase evidence")
    return initial, final, maxima


def check_case(row, n, velocity, steps, dt, limit):
    integer(row["n"], n, "edge length")
    integer(row["steps"], steps, "case step count")
    exact_velocity(row["velocity_xyz"], VELOCITIES[velocity])
    require(real(row["dt"]) == dt and real(row["time"]) == dt * steps, "Wrong stored schedule")
    exact_sum = n * Fraction(dt) * sum(abs(Fraction(a)) for a in VELOCITIES[velocity])
    actual_sum = vector(row["courant_sum"], 2)
    require(all(type(x) is int for x in actual_sum) and actual_sum == (exact_sum.numerator, exact_sum.denominator)
            and 0 <= exact_sum <= Fraction(1, 3), "Wrong exact Courant sum")
    providers = row["providers"]
    names = eligible(velocity)
    require(providers.keys() == set(names), "Wrong provider coverage for velocity")
    checked = {name: check_provider(providers[name], steps, limit) for name in names}
    require(len({values[0] for values in checked.values()}) == 1, "Providers used different initial fields")
    gaps = row["max_final_gaps"]
    pairs = {"guarded": ("generated", "guarded")}
    if "raw" in names:
        pairs.update(raw=("generated", "raw"), raw_vs_guarded=("raw", "guarded"))
    require(gaps.keys() == pairs.keys(), "Missing cross-provider comparison")
    for name, (a, b) in pairs.items():
        gap = bounded(gaps[name], FIELD_TOL, "cross-provider field gap")
        require(checked[a][1] != checked[b][1] or gap == 0.0, "Equal field digests report a nonzero gap")
    return checked, pairs


def check_accuracy(rows):
    keys = {(n, name, speed) for n in GRIDS for name in FIELDS for speed in VELOCITIES}
    cases = indexed(rows, keys, lambda row: (row["n"], row["name"], row["velocity"]), "accuracy case")
    initials = {}
    for (n, name, velocity), row in cases.items():
        results, pairs = check_case(row, n, velocity, n, 0.125 / n, FIELD_TOL)
        low, high = map(real, vector(row["initial_range"], 2))
        if name == "mixed":
            require(0.125 <= low < 0.5 < high <= 0.875, "Initial mixture range differs")
        else:
            require((low, high) == (0.0, 1.0), "Initial patch range differs")
        identity = (results["generated"][0], low, high)
        require(initials.setdefault((n, name), identity) == identity, "Initial field changed with velocity")
        analytic = digest(row["analytic_sha256"])
        require(abs(real(row["analytic_mean"]) - FIELDS[name][0]) <= PHYSICAL_TOL, "Analytic mean differs")
        errors = row["mean_absolute_errors"]
        require(errors.keys() == results.keys(), "Missing analytic error comparison")
        for provider, (initial, final, maxima) in results.items():
            error = bounded(errors[provider], 1.0, "analytic mean error")
            if velocity == "zero":
                require(initial == final == analytic and error == 0.0 and max(maxima) == 0.0,
                        "Zero velocity is not bitwise identity")
        for key, (a, b) in pairs.items():
            require(abs(errors[a] - errors[b]) <= row["max_final_gaps"][key] + 4 * math.ulp(1.0),
                    "Analytic mean errors contradict the cross-provider field gap")
    require(len({identity[0] for identity in initials.values()}) == len(initials), "Duplicate initial accuracy fields")
    return cases


def check_convergence(report, cases):
    require(report.keys() == set(VELOCITIES) - {"zero"}, "Convergence velocity coverage differs")
    for velocity, fields in report.items():
        require(fields.keys() == FIELDS.keys(), "Convergence field coverage differs")
        for field, providers in fields.items():
            require(providers.keys() == set(eligible(velocity)), "Convergence provider coverage differs")
            for provider, recorded in providers.items():
                expected = [cases[(n, field, velocity)]["mean_absolute_errors"][provider] for n in GRIDS]
                require(expected[0] > expected[1] > expected[2] > 0 and recorded["decreasing"] is True,
                        "Analytic mean errors did not decrease")
                require(list(map(real, vector(recorded["errors"], 3))) == expected, "Convergence error data differ")
                orders = [math.log2(a) - math.log2(b) for a, b in zip(expected[:-1], expected[1:])]
                actual = vector(recorded["orders"], 2)
                require(all(math.isclose(real(x), y, rel_tol=1e-13, abs_tol=1e-13) for x, y in zip(actual, orders)),
                        "Reported refinement orders differ")
                last, lower = real(recorded["last_refinement_order"]), FIELDS[field][1]
                require(last == actual[-1] and real(recorded["minimum_last_order"]) == lower
                        and orders[-1] >= lower and recorded["passed"] is True, "The final refinement order misses its gate")


def exact_stage(q, n, speed, mutation):
    """Evaluate flattened periodic faces with exact rational arithmetic."""
    scale = Fraction(1, 16)
    changes = [Fraction(0)] * len(q)
    slope_counts, seam_counts = [], []
    for stride, raw in zip((1, n, n * n), speed):
        axis_coordinate = [(i // stride) % n for i in range(len(q))]
        left = [i - stride if j else i + (n - 1) * stride for i, j in enumerate(axis_coordinate)]
        right = [i + stride if j != n - 1 else i - (n - 1) * stride for i, j in enumerate(axis_coordinate)]
        offset = []
        for i, u in enumerate(q):
            p, r = u - q[left[i]], q[right[i]] - u
            if p * r > 0 and not (stride == 1 and mutation == "slope"):
                offset.append((min(p, r) if p > 0 else max(p, r)) / 2)
            else:
                offset.append(Fraction(0))
        a = -raw if stride == 1 and mutation == "speed_sign" else raw
        flux = []
        current_slopes = sum(x != 0 for x in offset) if a else 0
        current_seams = 0
        for i, u in enumerate(q):
            j = right[i]
            high, low = u + offset[i], q[j] - offset[j]
            seam = axis_coordinate[i] == n - 1
            current_seams += bool(a and seam and high != low)
            if seam and stride == 1 and mutation == "seam" and n > 1:
                high, low = q[j] + offset[j], q[j + stride] - offset[j + stride]
            flux.append(a * (high if a > 0 else low))
        for i in range(len(q)):
            changes[i] += flux[i] - flux[left[i]]
        slope_counts.append(current_slopes)
        seam_counts.append(current_seams)
    return [u - scale * delta for u, delta in zip(q, changes)], tuple(slope_counts), tuple(seam_counts)


def exact_stencil(q, n, velocity, mutation=None):
    first, s1, w1 = exact_stage(q, n, velocity, mutation)
    second, s2, w2 = exact_stage(first, n, velocity, mutation)
    final = [(a + b) / 2 for a, b in zip(q, second)]
    return (first, second, final), (s1, s2), (w1, w2)


def field_digest(values):
    return hashlib.sha256(b"".join(struct.pack("<d", float(x)) for x in values)).hexdigest()


def check_rational(rows):
    keys = {(n, velocity) for n in RATIONAL_GRIDS for velocity in RATIONAL_VELOCITIES}
    cases = indexed(rows, keys, lambda row: (row["n"], row["velocity"]), "rational case")
    for (n, velocity), row in cases.items():
        actual, _ = check_case(row, n, velocity, 1, float(Fraction(1, 16 * n)), RATIONAL_TOL)
        scale = vector(row["requested_scale"], 2)
        require(scale == (1, 16) and all(type(x) is int for x in scale), "Wrong rational stage scale")
        rng = Random(4911 + n)
        initial = [Fraction(rng.randrange(-7, 8), 8) for _ in range(n**3)]
        require(actual["generated"][0] == field_digest(initial), "Rational initial digest differs")
        speed = tuple(map(Fraction, VELOCITIES[velocity]))
        stages, slopes, seams = exact_stencil(initial, n, speed)
        require(tuple(map(digest, vector(row["oracle_sha256"], 3))) == tuple(map(field_digest, stages)),
                "Rational phase oracle digest differs")
        for key, expected in (("nonzero_slopes_xyz", slopes), ("active_seams_xyz", seams)):
            evidence = tuple(vector(x, 3) for x in vector(row[key], 2))
            require(all(type(x) is int for axis in evidence for x in axis) and evidence == expected,
                    f"Incorrect rational witness {key}")
        mutations = row["mutation_gaps"]
        names = {"speed_sign", "seam", "slope"} if n == 5 and velocity != "partial" else set()
        require(mutations.keys() == names, "Missing rational negative control")
        for name in names:
            bad = exact_stencil(initial, n, speed, name)[0][-1]
            gap = max(abs(float(a) - float(b)) for a, b in zip(stages[-1], bad))
            measured = real(mutations[name])
            require(measured > 1e-4 and abs(gap - measured) <= RATIONAL_TOL + math.ulp(gap),
                    f"Rational mutation {name} did not have the expected effect")
    return cases


def check_probes(rows):
    magnitudes = {"ordinary_positive": 0.5, "ordinary_negative": -0.5, "positive_zero": 0.0, "negative_zero": -0.0,
                  "subnormal_positive": math.ulp(0.), "subnormal_negative": -math.ulp(0.),
                  "tiny_positive": 1e-300, "tiny_negative": -1e-300}
    endpoints = ((-0.875, 0.875), (0.875, -0.875), (-0.625, -0.125), (0.0, -0.75), (-0.75, -0.0))
    keys = {(a, label, tuple(map(bits, pair))) for a in range(3) for label in magnitudes for pair in endpoints}
    cases = indexed(rows, keys, lambda row: (row["axis"], row["case"], tuple(listed_bits(row["pair"]))), "public probe")
    produced = set()
    for (axis, label, _), row in cases.items():
        integer(row["axis"], axis, "public probe axis")
        a = magnitudes[label]
        velocity = list(VELOCITIES["forward"])
        velocity[axis] = a
        exact_velocity(row["velocity_xyz"], velocity)
        require(row["speed_bits"] == bits(a), "Public probe speed bits differ")
        left, right = row["pair"]
        oracle = [min(a, 0.) * (right - left), max(a, 0.) * (right - left)]
        require(listed_bits(row["oracle"]) == listed_bits(oracle), "Signed fluctuation oracle differs")
        guarded = vector(row["guarded"], 2)
        guard_bits = listed_bits(guarded)
        require(row["guarded_bits"] == guard_bits, "Guarded fluctuation bits differ from the reported values")
        if a == 0.0:
            require(row["raw"] == ["NaN", "NaN"] and row["raw_bits"] is None and guarded == (0., 0.),
                    "Incorrect zero-speed raw failure or guarded zero")
        else:
            raw = vector(row["raw"], 2)
            require(listed_bits(raw) == row["raw_bits"] == guard_bits, "Guard changed nonzero-speed fluctuation bits")
            tolerance = max(4 * math.ulp(a), abs(a) * 2e-15)
            require(all(abs(value - target) <= tolerance for value, target in zip(raw, oracle)),
                    "Signed public fluctuation misses the physical reference")
            if any(raw):
                produced.add((axis, label))
    require(produced == {(a, label) for a in range(3) for label, speed in magnitudes.items() if speed},
            "Every nonzero probe in a group underflowed to zero")


def check_rollback(report):
    isolated = indexed(report["isolated_zero"], {0, 1, 2, None}, lambda row: row["isolated_zero_axis"], "zero-axis case")
    for axis, row in isolated.items():
        require(axis is None or type(axis) is int, "Invalid zero axis")
        exact_velocity(row["velocity_xyz"], [a if axis is not None and j != axis else 0.0
                                            for j, a in enumerate(VELOCITIES["forward"])])
        integer(row["raw_status"], 4, "raw zero-axis failure")
        integer(row["guarded_status"], 0, "guarded zero-axis status")
        require(row["raw_output_unchanged"] is True, "Raw zero-speed failure overwrote caller data")
        digest(row["guarded_sha256"])
        bounded(row["guarded_max_reference_gap"], FIELD_TOL, "guarded zero-axis reference error")
    statuses = {"nonfinite_input": 4, "unstable_cfl": 2, "observer_abort": 5}
    expected = {(provider, case) for provider in PROVIDERS for case in statuses}
    rollbacks = indexed(report["rollback"], expected, lambda row: (row["provider"], row["case"]), "rollback")
    for (_, case), row in rollbacks.items():
        integer(row["status"], statuses[case], "rollback status")
        require(row["output_unchanged"] is True, "Failed invocation overwrote caller data")


def check_validation(data):
    """Raise ValueError on missing, inconsistent or failed accuracy evidence."""
    try:
        require(type(data) is dict and data["passed"] is True and data["gate_failures"] == [], "Accuracy run not passing")
        for key, limit in (("field_tolerance", FIELD_TOL), ("physical_tolerance", PHYSICAL_TOL), ("rational_tolerance", RATIONAL_TOL)):
            require(real(data[key]) == limit, f"Reported {key} differs from the protocol")
        cases = check_accuracy(data["cases"])
        rational = check_rational(data["rational_cases"])
        integer(data["case_count"], len(cases), "accuracy case count")
        integer(data["rational_case_count"], len(rational), "rational case count")
        providers = [p for row in (*cases.values(), *rational.values()) for p in row["providers"].values()]
        integer(data["observed_solve_count"], len(providers), "observed solve count")
        integer(data["native_solve_count"], 2 * len(providers), "plain and observed solve count")
        integer(data["observed_frame_count"], sum(p["observed_frames"] for p in providers), "total observed frame count")
        check_convergence(data["convergence"], cases)
        check_probes(data["public_probes"])
        check_rollback(data)
    except (KeyError, TypeError, AttributeError, OverflowError, IndexError) as error:
        raise ValueError(f"Malformed validation evidence ({error})") from error
