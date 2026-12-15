"""Replay the original gates and compare Burgers solve work across step rules."""

import ctypes as ct
from types import SimpleNamespace

import numpy as np

from build import CONFIG, DG, STATS, require, sha


PROVIDERS = ("native_gauss", "public_gauss", "synthesized")
RULES = ("control", "smaller")
WORK = ("steps", "retries", "attempts", "rhs_evaluations", "slope_changes", "scalings")
CASES = {case.name: case for case in DG["FV_REFERENCE"]["CASES"]}


def addr(array):
    return ct.c_void_p(array.ctypes.data)


def solution_stats(stats):
    return {name: getattr(stats, name) for name, _ in STATS._fields_}


def invoke(library, rule, provider, config, initial):
    output = np.full_like(initial, np.nan)
    stats = STATS()
    status = library.ck_dg_steps_solve(rule, provider, config, addr(initial), addr(output), ct.byref(stats))
    return output, status, solution_stats(stats)


def key(row):
    return row["degree"], row["case"], row["n"], row["limited"]


def config_for(case_key):
    degree, case, cells, limited = case_key
    problem = CASES[case]
    return CONFIG(cells, degree, problem.periodic, limited, problem.t)


def archive_index(original, synthesized):
    indexed = {}
    for row in original["cases"]:
        indexed[key(row)] = {"native_gauss": row["provider"]["native"], "public_gauss": row["provider"]["pinned"]}
    for row in synthesized["integration"]["cases"]:
        indexed[key(row)]["synthesized"] = row["provider"]["synthesized"]
    return indexed


def reuse_original_checks(library, rule, alternate, frozen_gate):
    def solve(provider):
        def callback(config, initial, out, stats):
            return library.ck_dg_steps_solve(rule, provider, config, initial, out, stats)
        return callback

    def residual(provider):
        def callback(config, q, rhs):
            return library.ck_dg_steps_residual(provider, config, q, rhs)
        return callback

    wrapped = SimpleNamespace(
        ck_burgers_dg_solve=solve(0), ck_burgers_dg_pin1_solve=solve(alternate),
        ck_burgers_dg_pin2_solve=solve(alternate), ck_burgers_dg_native_residual=residual(0),
        ck_burgers_dg_pin1_residual=residual(alternate), ck_burgers_dg_pin2_residual=residual(alternate))
    local_gates = {}

    def check(condition, label):
        require(label not in local_gates, f"Duplicate original gate {label}")
        local_gates[label] = bool(condition)
        frozen_gate(condition, f"{RULES[rule]} native vs {PROVIDERS[alternate]} original {label}")

    stencils = DG["stencil_checks"](wrapped, check)
    rows = DG["numerical_checks"](wrapped, check)
    return rows, stencils, local_gates


def original_gates_for(problem, provider, local_gates):
    degree, name, cells, limited = problem
    mode = "limited" if limited else "unlimited"
    prefix = f"p{degree} {name} n={cells} {mode}"
    candidates = [passed for label, passed in local_gates.items()
                  if label.startswith(prefix) and (f" {provider} " in label or label.endswith("L2 projection means"))]
    if limited:
        candidates.append(local_gates[f"p{degree} {name} n={cells} {provider} range improvement"])
    refinement = f"p{degree} {name} {provider} refinement"
    if (limited or name == "sine_pre_shock") and refinement in local_gates:
        candidates.append(local_gates[refinement])
    require(bool(candidates), f"No original accuracy gates for {problem} {provider}")
    return all(candidates)


def count_work(counted, pure, rule, provider, config, q, reference_metrics):
    out, code, stats = invoke(pure, rule, provider, config, q)
    measured, measured_code, measured_stats = invoke(counted, rule, provider, config, q)
    attempts, rhs = ct.c_size_t(), ct.c_size_t()
    counted.ck_dg_steps_counts(rule, ct.byref(attempts), ct.byref(rhs))
    matches = code == measured_code and stats == measured_stats and out.tobytes() == measured.tobytes()
    finite = bool(np.isfinite(out).all())
    complete = code == 0 and stats["time"] == config.final_time and finite
    require(not complete or reference_metrics.get("field_sha256") == sha(memoryview(out)),
            "Repeated untimed solve produced a different final field")
    return out, {**reference_metrics, "status_code": code, "finite_output": finite, "complete": complete,
                 "attempts": attempts.value, "rhs_evaluations": rhs.value,
                 "counted_untimed_replay_exact": matches}


def numerics(library, counted, original, synthesized, gate):
    archive = archive_index(original, synthesized)
    results = {k: {"degree": k[0], "case": k[1], "n": k[2], "limited": k[3], "rules": {}}
               for k in archive}
    expected = {}
    references = []
    for rule, rule_name in enumerate(RULES):
        replays = {provider: reuse_original_checks(library, rule, provider, gate) for provider in (1, 2)}
        references.append({"rule": rule_name, "native_vs_public_stencils": replays[1][1],
                           "native_vs_synthesized_stencils": replays[2][1]})
        reversed_rows = {p: {key(row): row for row in replay[0]} for p, replay in replays.items()}
        for problem, original_metrics in archive.items():
            cfg = config_for(problem)
            initial = DG["modal_projection"](CASES[problem[1]], cfg.cells, cfg.degree)
            initial_digest = sha(memoryview(initial))
            form = {}
            for provider, name in enumerate(PROVIDERS):
                alternate = 1 if provider == 0 else provider
                baseline_slot = "native" if provider == 0 else "pinned"
                metrics = reversed_rows[alternate][problem]["provider"][baseline_slot]
                original_pass = original_gates_for(problem, baseline_slot, replays[alternate][2])
                out, result = count_work(counted, library, rule, provider, cfg, initial, metrics)
                complete = result["complete"]
                description = f"{rule_name} {name} {problem}"
                gate(result["counted_untimed_replay_exact"], f"{description} counted replay")
                gate(complete, f"{description} completed exactly at target with finite field")
                gate(result["maximum_mass_balance_error"] <= 1e-11, f"{description} mass balance")
                work = result["attempts"] == result["steps"] + result["retries"] and (
                    3 * result["steps"] + result["retries"] <= result["rhs_evaluations"] <= 3 * result["attempts"])
                gate(complete and work, f"{description} attempt and RHS accounting")
                nr = original_metrics[name]
                limit = 1.05 * nr["mean_l1"] + 1e-12
                accuracy = complete and result["mean_l1"] <= limit
                if rule == 1:
                    gate(accuracy, f"{description} archived matching-provider L1 tolerance")
                result.update(original_accuracy_gates=original_pass, archived_mean_l1=nr["mean_l1"],
                              archived_field_sha256=nr["field_sha256"],
                              matches_archive_field=result.get("field_sha256") == nr["field_sha256"],
                              archived_l1_limit=limit, smaller_target_accuracy_pass=accuracy if rule else None)
                result["accuracy_eligible"] = (complete and original_pass and result["counted_untimed_replay_exact"]
                                                and (rule == 0 or accuracy))
                form[name] = result
                expected[problem, rule, provider] = out
            gate(sha(memoryview(initial)) == initial_digest, f"{rule_name} {problem} projection unchanged")
            results[problem]["rules"][rule_name] = {
                "requested_time": cfg.final_time, "initial_sha256": initial_digest, "providers": form,
                "cross_provider": compare_providers(problem, form, expected, rule),
            }
    totals = sine_work(results, gate)
    return list(results.values()), expected, totals, references


def compare_providers(problem, form, expected, rule):
    comparisons = {}
    for i, left in enumerate(PROVIDERS):
        for j in range(i + 1, len(PROVIDERS)):
            right = PROVIDERS[j]
            a, b = form[left], form[right]
            fields_finite = a["finite_output"] and b["finite_output"]
            output_gap = float(np.max(np.abs(expected[problem, rule, i] - expected[problem, rule, j]))) \
                if fields_finite else None
            unequal = [name for name in WORK if a[name] != b[name]]
            matched = bool(a["complete"] and b["complete"] and not unequal and output_gap <= 1e-9)
            comparisons[f"{left}_over_{right}"] = {
                "matched_work": matched, "differences_in_work": unequal,
                "final_modal_max_gap": output_gap, "complete": a["complete"] and b["complete"],
                "eligible": matched and a["accuracy_eligible"] and b["accuracy_eligible"],
            }
    return comparisons


def sine_work(results, gate):
    rows = []
    for degree in (1, 2):
        suite = [row for row in results.values() if row["degree"] == degree and row["case"].startswith("sine_")]
        for name in PROVIDERS:
            counts = {rule: {field: sum(row["rules"][rule]["providers"][name][field] for row in suite)
                            for field in WORK} for rule in RULES}
            complete = all(row["rules"][rule]["providers"][name]["complete"] for row in suite for rule in RULES)
            attempt = complete and counts["smaller"]["attempts"] < counts["control"]["attempts"]
            rhs = complete and counts["smaller"]["rhs_evaluations"] < counts["control"]["rhs_evaluations"]
            gate(attempt, f"p{degree} {name} sine suite strict attempt decrease")
            gate(rhs, f"p{degree} {name} sine suite strict RHS decrease")
            rows.append({"degree": degree, "provider": name, "cases": len(suite), "work": counts,
                         "strict_attempt_decrease": attempt, "strict_rhs_decrease": rhs})
    return rows
