"""Untimed bitwise acceptance of the optimized vector endpoint search."""
import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
import hashlib
import json
import math
from pathlib import Path
import platform
from unittest.mock import patch

from inputs import assert_equal, face, native_lf, replay
import fast
import synthesis

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
STANDARD = (70, 2800, 1280)
EULER = (2, 80, 16)
STATS = {"fallback", "steps", "predicates"}


@dataclass(frozen=True)
class Case:
    label: str
    args: tuple
    archived: tuple | None = None


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def archived_case(label, model, axis, left, right, raw, ck, certificate):
    raw = replay.raw_result(raw, model.state)
    ck = replay.raw_result(ck, model.state)
    require(raw.status == 0, f"{label}: archive has a rejected shared-flux input")
    return Case(label, (model, axis, left, right, raw.flux_left, raw.flux_right), (ck, certificate))


def direction_cases(model, axis, data):
    module = replay.run.field if model.kind in ("maxwell", "vlasov") else replay.run.gas
    pairs, lines = module.pairs(model, axis), module.lines(model, axis)
    label = f"{model.prefix}/{axis}"
    require(data["axis"] == axis and data["seed"] == module.SEED and not data.get("failures"),
            f"{label}: archived direction identity or failures")
    require(set(data["pairs"]) == set(pairs) and len(pairs) == 40, f"{label}: pair coverage differs")
    require(set(data["lines"]) == set(lines), f"{label}: periodic line coverage differs")

    def exact_state(archived, expected, context):
        replay.equal(archived, expected, context)
        return {key: Q(value) for key, value in archived.items()}

    for name, (left, right) in pairs.items():
        item = data["pairs"][name]
        context = f"{label}/pair/{name}"
        yield "pair", archived_case(context, model, axis, exact_state(item["left"], left, context),
                                    exact_state(item["right"], right, context), item["raw"]["output"],
                                    item["ck"]["output"], item["certificate"])
    for name, points in lines.items():
        item = data["lines"][name]
        raw, ck = item["raw"]["faces"], item["ck"]["faces"]
        context = f"{label}/line/{name}"
        require(len(points) == len(item["points"]) == len(raw) == len(ck) == len(item["certificates"]) == 8,
                f"{context}: expected eight cells, faces and certificates")
        states = [exact_state(point, expected, context) for point, expected in zip(item["points"], points, strict=True)]
        for i in range(len(states)):
            j = (i + 1) % len(states)
            require(all((v["left"], v["right"]) == (i, j) for v in (raw[i], ck[i])), f"{context}: face order differs")
            outputs = [{key: result[key] for key in replay.RAW_KEYS} for result in (raw[i], ck[i])]
            yield "line", archived_case(f"{context}/{i}", model, axis, states[i], states[j], *outputs,
                                        item["certificates"][i])


def read_cases(directory, pins, expected, *, companion=False):
    names = ("results.json", "samples.json.gz")
    before = {n: sha(directory / n) for n in names}
    summary, archive = replay.read_archive(directory)
    require(not summary["mismatches"] and summary["format"] == 1, f"incomplete frozen audit in {directory}")
    require(before == {n: sha(directory / n) for n in names}, f"archive changed during load: {directory}")
    for path, digest in summary["sources"].items():
        require(sha(ROOT / path) == digest, f"archived source changed: {path}")
    require(set(archive) == ({"build", "axes"} if companion else {pin.model.prefix for pin in pins}),
            f"unexpected archive variants in {directory}")
    declared = [(row["variant"], row["axis"]) for row in summary["rows"]]
    wanted = {(pin.model.prefix, axis) for pin in pins for axis in pin.axes}
    require(len(declared) == len(wanted) == expected[0] and set(declared) == wanted,
            f"summary direction coverage differs in {directory}")
    counts = Counter()
    inputs = []
    for pin in pins:
        group = archive if companion else archive[pin.model.prefix]
        require(set(group["axes"]) == set(pin.axes), f"archived axes differ for {pin.model.prefix}")
        for axis in pin.axes:
            for kind, case in direction_cases(pin.model, axis, group["axes"][axis]):
                counts[kind] += 1
                inputs.append(case)
    require((len(wanted), counts["pair"], counts["line"]) == expected, f"archive coverage differs in {directory}")
    return inputs, {"files_sha256": before, "detail_sha256": summary["detail_sha256"],
                    "directions": len(wanted), "pair_faces": counts["pair"], "line_faces": counts["line"],
                    "faces": len(inputs)}


def counted(method, *args, **kwargs):
    """Count actual exact endpoint tests, including tests reached during fallback."""
    calls = 0
    original = synthesis._endpoint_bound

    def factory(*factory_args):
        predicate = original(*factory_args)

        def invoke(candidate):
            nonlocal calls
            calls += 1
            return predicate(candidate)
        return invoke

    with patch.object(synthesis, "_endpoint_bound", factory):
        return method(*args, **kwargs), calls


def verify_stats(stats, calls, force):
    require(set(stats) == STATS and type(stats["fallback"]) is bool
            and type(stats["steps"]) is int and 0 <= stats["steps"] <= 4
            and type(stats["predicates"]) is int and stats["predicates"] == calls and calls > 0,
            "optimized endpoint counters disagree with independent instrumentation")
    if force:
        require(stats["fallback"] and stats["steps"] == 4, "forced path skipped four neighbor steps or fallback")


def verify_case(case):
    try:
        oracle, count = counted(synthesis.synthesize, *case.args)
        require(count > 0, "oracle did not call the exact predicate")
        if case.archived is not None:
            assert_equal(case.archived, oracle)
        results = {"oracle": {"predicates": count}}
        for label, force in (("optimized", False), ("forced", True)):
            computed, calls = counted(fast.synthesize, *case.args, force=force)
            verify_stats(computed[2], calls, force)
            assert_equal(oracle, computed)
            if case.archived is not None:
                assert_equal(case.archived, computed)
            results[label] = computed[2]
        return oracle, results
    except (ValueError, ArithmeticError, TypeError, KeyError) as error:
        raise ValueError(f"{case.label}: {error}") from error


def rejected_case(case, expected):
    outcomes = {}
    for label, function, keywords in (("oracle", synthesis.synthesize, {}),
                                      ("optimized", fast.synthesize, {"force": False}),
                                      ("forced", fast.synthesize, {"force": True})):
        try:
            function(*case.args, **keywords)
        except (ValueError, OverflowError, ArithmeticError) as error:
            require(type(error) is expected, f"{case.label}/{label}: wrong failure {type(error).__name__}")
            outcomes[label] = {"type": type(error).__name__, "message": str(error)}
        else:
            raise ValueError(f"{case.label}/{label}: expected refusal")
    require(all(v == outcomes["oracle"] for v in outcomes.values()), f"{case.label}: failure messages differ")
    return outcomes


def special_cases():
    mhd = native_lf.model_for("IdealMHD", "ideal_mhd_1d")
    vlasov = native_lf.model_for("ElectrostaticVlasov", "es_vlasov_1x1v")
    mhd_state = {k: Q(0) for k in mhd.state} | dict(x=Q(0), gas_gamma=Q(2), rho=Q(1), Bx=Q(1), energy=Q(1))
    for name, left in (
        ("slow_branch", mhd_state | dict(Bx=Q(3), energy=Q(13, 2))),
        ("near_parallel", mhd_state | dict(By=Q(1, 2**40))),
        ("degenerate", mhd_state),
    ):
        right = left | dict(x=Q(1), momy=Q(1, 4), energy=left["energy"] + Q(1, 32))
        yield Case(name, face(mhd, "x", left, right)), None

    e = Q.from_float(math.ulp(0.0))
    for name, electric in (("zero", Q(0)), ("subnormal", e)):
        left = dict(x=Q(0), vx=Q(0), q=Q(1, 2), m=Q(1), Ex=electric, f=Q(1, 4))
        right = left | dict(vx=Q(1, 2), f=Q(3, 4))
        yield Case(name, face(vlasov, "vx", left, right)), None

    left = dict(x=Q(0), vx=Q(0), q=Q(1), m=e, Ex=Q(1), f=Q(0))
    right = left | dict(vx=Q(1, 2))
    yield Case("speed_overflow", face(vlasov, "vx", left, right)), OverflowError
    template = face(mhd, "x", mhd_state, mhd_state | dict(x=Q(1)))
    model, axis, left, right, fl, fr = template
    maximum = float.fromhex("0x1.fffffffffffffp+1023")
    yield Case("split_overflow", (model, axis, left, right, fl | {"rho": -maximum}, fr | {"rho": maximum})), OverflowError
    yield Case("inadmissible", (model, axis, left | {"rho": 0.0}, right, fl, fr)), ValueError
    yield Case("nonfinite_input", (model, axis, left, right, fl | {"rho": math.inf}, fr)), ValueError


def controls():
    evidence = {}
    nonzero = None
    for case, error in special_cases():
        if error is not None:
            evidence[case.label] = rejected_case(case, error)
            continue
        answer, counts = verify_case(case)
        if case.label in ("slow_branch", "degenerate", "zero", "subnormal"):
            expected = {"slow_branch": 3.0, "degenerate": 1.0, "zero": 0.0, "subnormal": math.ulp(0.0)}
            require(answer[0].speed2 == expected[case.label], f"{case.label}: wrong speed")
        if case.label == "slow_branch":
            nonzero = case, answer
        evidence[case.label] = {"certificate": answer[1], "counts": counts}
    require(nonzero is not None, "missing nonzero certificate tamper control")
    case, correct = nonzero
    wrong = correct[1] | {"predecessor_rejected": False}
    try:
        verify_case(Case(case.label, case.args, (correct[0], wrong)))
    except ValueError as error:
        require("certificate mismatch" in str(error), f"wrong certificate control failed for another reason: {error}")
        evidence["wrong_certificate"] = {"rejected": True, "predecessor_rejected": False}
    else:
        raise ValueError("modified certificate was accepted")
    return evidence


def source_hashes():
    paths = (HERE / "verify_fast.py", HERE / "fast.py", HERE / "inputs.py",
             HERE.parent / "vector_lf/synthesis.py", ROOT / "docs/VECTOR-FAST-PRD.md")
    return {str(path.relative_to(ROOT)): sha(path) for path in paths}


def verify(vector_dir, euler_dir):
    sources = source_hashes()
    pins = replay.pin_expectations()
    standard_pins = [pin for pin in pins if pin.classification == "standard_lf"]
    omitted = [pin for pin in pins if pin.classification == "wave_propagation"]
    require(len(standard_pins) == 29 and [pin.model.prefix for pin in omitted] == ["compressible_euler_2d"],
            "unexpected frozen interfaces")
    standard, vector = read_cases(vector_dir, standard_pins, STANDARD)
    euler, companion = read_cases(euler_dir, omitted, EULER, companion=True)
    all_cases = standard + euler
    require(len(all_cases) == 4176 and len({case.label for case in all_cases}) == len(all_cases), "unexpected face coverage")
    totals = {"oracle": {"predicate_calls": 0}}
    totals.update({label: {"predicate_calls": 0, "fallbacks": 0, "neighbor_steps": dict.fromkeys(range(5), 0)}
                   for label in ("optimized", "forced")})
    for case in all_cases:
        _, counts = verify_case(case)
        for label, values in counts.items():
            total = totals[label]
            total["predicate_calls"] += values["predicates"]
            if label != "oracle":
                total["fallbacks"] += values["fallback"]
                total["neighbor_steps"][values["steps"]] += 1
    extra = controls()
    require(source_hashes() == sources, "verification source changed during run")
    for directory, archived in ((vector_dir, vector), (euler_dir, companion)):
        require(all(sha(directory / file) == digest for file, digest in archived["files_sha256"].items()),
                f"archive changed during verification: {directory}")
    return {"format": 1, "status": "pass", "python_version": platform.python_version(), "sources": sources,
            "archives": {"standard": vector, "euler_companion": companion},
            "faces": len(all_cases), "totals": totals, "controls": extra}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--vector-archive", type=Path, default=HERE.parent / "vector_lf")
    parser.add_argument("--euler-archive", type=Path, default=HERE.parent / "euler_waves")
    args = parser.parse_args()
    require(not args.out.exists(), "choose a new report file")
    result = verify(args.vector_archive, args.euler_archive)
    with args.out.open("x") as out:
        json.dump(result, out, indent=2, sort_keys=True, allow_nan=False)
        out.write("\n")
    print(f"Verified {result['faces']} frozen faces and {len(result['controls'])} controls")


if __name__ == "__main__":
    main()
