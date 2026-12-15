"""Recompute directional summaries. Expected raw failures remain visible."""
from collections import Counter
from fractions import Fraction


def require(test, label):
    if not test:
        raise ValueError(label)


def check_parameters(name, axes, controls):
    if name.startswith(("linear_advection_", "inviscid_burgers_")):
        expected = set()  # No positive diffusion or viscosity parameter to invalidate.
    elif name.startswith("advection_diffusion_iso_"):
        expected = {"D"}
    elif name.startswith("viscous_burgers_isotropic_"):
        expected = {"nu"}
    elif name.startswith(("advection_diffusion_full_", "viscous_burgers_full_")):
        prefix = "D" if name.startswith("advection") else "nu_"
        expected = {prefix + a + a for a in axes}
        require(expected, "no diagonal axes")
    else:
        raise ValueError("unknown parameter convention")
    require(len(controls) == len(expected) and {c["parameter"] for c in controls} == expected,
            "missing or extra parameter controls")
    for c in controls:
        require(c["illegal_value"] == 0 and c["status"] == 4 and c["parameter_predicate_rejected"],
                "invalid parameter accepted")


def check_line(line):
    """Check the compiled face contributions in the stored first-order step."""
    n = line["n"]
    require(n == len(line["faces"]) == len(line["initial_exact"]) == len(line["actual_field"]) == 8,
            "incomplete line record")
    require(line["mode"] in ("raw", "guarded") and line["guard_gate"], "line guard")
    require(Fraction(line["dt"]) / Fraction(line["dx"]) == Fraction(line["dt_over_dx"]) == Fraction(1, 8),
            "step duration")
    guarded = line["mode"] == "guarded"
    zeros = {"zero_wrap": [7], "zero_speed": list(range(n))}.get(line["case"], [])
    require(line["zero_speed_face_indices"] == zeros, "unexpected zero-speed faces")
    require(line["guarded_face_indices"] == (zeros if guarded else []), "missing or extra guard")
    require(line["nonfinite_face_indices"] == ([] if guarded else zeros), "nonfinite face coverage")
    expected_bad = bool(zeros) and not guarded
    require(line["status"] == ("fail_nonfinite" if expected_bad else "pass"), "line result")
    require(not line["excluded_face_indices"] and not line["adapter_error_face_indices"], "invalid inputs")
    require(line["mass_gate"] == line["field_gate"] == (not expected_bad), "line consistency")
    require(line["initial_mass_exact"] == line["reference_mass_exact"], "reference not conservative")
    for i, face in enumerate(line["faces"]):
        require(face["left"] == i and face["right"] == (i + 1) % n and face["status"] == 0, "face order")
        require(face["guard_applied"] == (guarded and i in zeros), "face guard")
        if i in zeros:
            expected = 0 if guarded else "nan"
            require(face["minus"] == face["plus"] == expected, "zero speed evidence")
    q = list(map(Fraction, line["initial_exact"]))
    reference = list(map(Fraction, line["reference_field_exact"]))
    require(len(reference) == n and sum(q) == sum(reference), "conservative update")
    for i in range(n):
        minus, plus = line["faces"][i]["minus"], line["faces"][i - 1]["plus"]
        actual = line["actual_field"][i]
        if "nan" in (minus, plus):
            require(actual == "nan", "missing propagated NaN")
        else:
            require(actual == float(q[i]) - (plus + minus) / 8, "stored update differs from faces")
            require(abs(Fraction(actual) - reference[i]) <= (1 + abs(reference[i])) / 10**12,
                    "finite difference exceeds tolerance")


def summarize_lines(repo, axis, lines):
    cases = ("signed", "zero_wrap") if repo == "BurgersEquation" else ("positive_speed", "negative_speed", "zero_speed")
    expected = {(name, mode) for name in cases for mode in ("raw", "guarded")}
    require(len(lines) == len(expected) and {(row["case"], row["mode"]) for row in lines} == expected,
            "missing or extra line cases")
    for line in lines:
        require(line["axis"] == axis and line["repository"] == repo, "wrong axis or repository")
        check_line(line)
    return {mode: dict(Counter(r["status"] for r in lines if r["mode"] == mode)) for mode in ("raw", "guarded")}


def summarize(repo, variant, axis, item, lines, formulas):
    line_counts = summarize_lines(repo, axis, lines)
    rows = item["rows"]
    expected = 39 if repo == "BurgersEquation" else 117
    require(len(rows) == expected, "probe count")
    require(len({(r["case"], r["normal_velocity"]) for r in rows}) == expected, "repeated probe")
    values = {(float(r["f_left"]).hex(), float(r["f_right"]).hex(), r["normal_velocity"]) for r in rows}
    require(len(values) == expected, "repeated probe values")
    zero_count = 0
    for row in rows:
        left, right = Fraction(row["f_left"]), Fraction(row["f_right"])
        alpha = max(abs(left), abs(right)) if repo == "BurgersEquation" else abs(Fraction(row["normal_velocity"]))
        zero = alpha == 0
        zero_count += int(zero)
        require(row["zero_speed"] == zero and row["guard_preserves_pin_values"], "zero-speed classification")
        for mode in ("raw", "guarded"):
            values = row[mode]
            checks = values["checks"]
            require(values["status"] == 0 and values["guard_applied"] == (mode == "guarded" and zero),
                    "invalid predicate or guard")
            require(values["speed1"] == -alpha and values["speed2"] == alpha, "speed disagreement")
            require(checks["speed_magnitude"] and checks["speed_signs"] and checks["admissible"]
                    and checks["pin_flux_left"] and checks["pin_flux_right"], "speed, flux or predicate failure")
            if mode == "raw" and zero:
                require(values["minus"] == values["plus"] == "NaN"
                        and not any(checks[k] for k in ("passed", "fluctuations_finite", "fluctuation_sum",
                                                        "conditional_split", "reference_split", "exact_zero")),
                        "missing raw failure")
            else:
                require(checks["passed"] and all(v is not False for v in checks.values()), "unexpected failed probe")
                if left == right or zero:
                    require(values["minus"] == values["plus"] == 0, "equal or stationary state")
    require(item["guard_invariant_violations"] == item["guard_application_violations"] == 0, "guard effect")
    require(zero_count == (3 if repo == "BurgersEquation" else 39), "missing zero-speed tests")
    classification = "standard_lf" if "_lax_friedrichs_" in formulas["prefix"] else "scalar_dg_named"
    return dict(repository=repo, variant=variant, axis=axis, classification=classification,
                formula=formulas, probes=expected,
                raw_nonfinite=zero_count, raw_finite_pass=expected - zero_count, guarded_pass=expected,
                raw_speed_pass=expected, raw_sum_pass=expected - zero_count,
                raw_conditional_split_pass=expected - zero_count, lines=line_counts)
