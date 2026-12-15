"""Check the predeclared direction matrix before assigning credit."""
from collections import Counter

GAS = {"mhd", "isothermal", "euler"}
LINE_CONTROLS = {"step", "conservation", "omitted_wraparound"}
FACE_CONTROLS = {
    "baseline": [], "flux": ["flux"], "sum": ["split", "sum"], "split": ["split"],
    "swap": ["split"], "reversed": ["speed", "split"], "speed": ["speed"],
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def expected(model):
    if model.kind == "mhd":
        return {"equal", "under", "over"}
    if model.kind == "maxwell" and model.cleaning:
        return {"equal", "under"}
    return {"equal"}


def control_line(model):
    if model.kind == "vlasov":
        return "positive_speed"
    if model.kind == "maxwell":
        return "broadband"
    if model.kind in GAS:
        return "ordinary"
    raise ValueError(f"no control line for {model.kind}")


def check_line_controls(evidence):
    require(isinstance(evidence, dict) and set(evidence) == LINE_CONTROLS, "incomplete line controls")
    for label, outcome in evidence.items():
        require(isinstance(outcome, dict) and outcome.get("detected") is True, f"line control missed: {label}")


def check_face_controls(evidence):
    require(evidence == FACE_CONTROLS, "face control outcomes differ from the frozen expectations")


def summary(model, axis, record):
    failures = record.get("failures", ())
    require(not failures, f"direction execution failures: {failures}")
    require(record.get("control_line") == control_line(model), "unexpected control line")
    check_line_controls(record.get("controls"))
    pairs = record["pairs"]
    require(len(pairs) == 40, "incomplete probe set")
    raw = [item["raw"]["audit"] for item in pairs.values()]
    zero = sum(item["bound"] == 0 for item in raw)
    require(zero == (3 if model.kind == "vlasov" else 0), "stationary tests changed")
    speeds = Counter(item["speed"] for item in raw)
    require(set(speeds) == expected(model), f"speed predictions differ {speeds}")
    for item in pairs.values():
        audit = item["raw"]["audit"]
        stationary = audit["bound"] == 0
        require(not audit["flux"], "physical flux mismatch")
        for key in ("sum", "split", "nonfinite"):
            require(set(audit[key]) == (set(model.state) if stationary else set()), f"raw {key} mismatch")
        require(("guarded" in item) == stationary, "guarding the wrong cases")
        for lane in ("ck", "guarded") if stationary else ("ck",):
            check_candidate(item[lane]["audit"])

    steps = record["lines"]
    require(steps and (model.kind != "vlasov" or len(steps) == 3), "missing periodic lines")
    for row in steps.values():
        raw_step = row["raw"]
        stationary = model.kind == "vlasov" and all(v["bound"] == 0 for v in row["raw_checks"])
        require(("guarded" in row) == stationary, "guard applied to wrong line")
        require(raw_step["signed_speeds"] and raw_step["cfl"], "invalid raw speed pair or CFL")
        require(raw_step["step"] != stationary and raw_step["conservation"] != stationary,
                "unexpected raw step or conservation outcome")
        for audit in row["raw_checks"]:
            require(not audit["flux"] and audit["speed"] in expected(model), "invalid line flux or speed")
            for key in ("sum", "split", "nonfinite"):
                require(set(audit[key]) == (set(model.state) if stationary else set()), "line face mismatch")
        if model.kind in GAS:
            require(raw_step["positivity"] == (not raw_step["underestimated_faces"]),
                    "unexpected gas positivity outcome")
        for lane in ("ck", "guarded") if stationary else ("ck",):
            candidate = row[lane]
            for audit in row[lane + "_checks"]:
                check_candidate(audit)
            require(all(candidate[k] for k in ("step", "conservation", "cfl", "signed_speeds"))
                    and (model.kind not in GAS or candidate.get("positivity") is True), "candidate step failure")
    return dict(variant=model.prefix, axis=axis, speeds=dict(speeds), raw_nonfinite=zero,
                ck_pass=len(pairs), guards=zero, lines=len(steps),
                raw_step_pass=sum(r["raw"]["step"] for r in steps.values()),
                raw_under_lines=sum(bool(r["raw"]["underestimated_faces"]) for r in steps.values()),
                raw_over_lines=sum(any(a["speed"] == "over" for a in r["raw_checks"]) for r in steps.values()),
                ck_step_pass=sum(r["ck"]["step"] for r in steps.values()))


def check_candidate(audit):
    require(audit["speed"] == "equal" and not any(audit[k] for k in ("sum", "split", "flux", "nonfinite")),
            "candidate check failed")
