"""Audit public LF waves and CK waves with shared physical fluxes."""
import argparse
from collections import Counter
from dataclasses import asdict
from decimal import Decimal
from fractions import Fraction
import gzip
import hashlib
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent / "lf_audit"))
import native_lf
import controls
import faces
import field
import gas
import synthesis
import vector_step
from checks import check_face_controls, control_line, require, summary

COUNTS = dict(ElectrostaticVlasov=24, MaxwellEquations=12, GeneralRelativisticMaxwell=12,
              CompressibleEuler=10, IdealMHD=12)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def sources():
    files = [p for p in HERE.glob("*.py") if p.name not in ("replay.py", "test_replay.py")]
    files.extend(HERE.parent / path for path in ("lf_audit/native_lf.py", "upstream.json", "inventory.py",
                 "flux_audit/models.py", "flux_audit/rational.py", "flux_audit/native.py", "flux_audit/subset.py"))
    files.extend(ROOT / path for path in ("docs/VECTOR-LF-PRD.md", "docs/VECTOR-SYNTHESIS.md",
                                         "CourantKernel/FastWave.lean"))
    return {str(p.relative_to(ROOT)): digest(p.read_bytes()) for p in files}


def serial(value):
    if isinstance(value, (Decimal, Fraction)):
        return str(value)
    if isinstance(value, float) and not math.isfinite(value):
        return "nan" if math.isnan(value) else ("+inf" if value > 0 else "-inf")
    if isinstance(value, dict):
        return {k: serial(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [serial(v) for v in value]
    return value


def describe_failure(error):
    return dict(type=type(error).__name__, message=str(error))


def capture(record, stage, label, action, *args):
    """Retain a failed operation without discarding other observations."""
    try:
        return action(*args)
    except Exception as error:
        record.setdefault("failures", []).append(dict(stage=stage, label=label, **describe_failure(error)))
        return None


def validate_inputs(model, axis, module, left, right):
    module.validate(model, axis, left, right)
    for q in (left, right):
        require(set(q) == set(model.state + model.axes + model.parameters)
                and all(isinstance(x, Fraction) and Fraction(float(x)) == x for x in q.values()),
                "fixture not exactly representable")


def observe(model, axis, call, module, left, right):
    validate_inputs(model, axis, module, left, right)
    output = asdict(call(axis, left, right))
    return native_lf.Result(**output), output


def endpoint_bound(model, axis, module, left, right):
    return max(module.speed(model, axis, q) for q in (left, right))


def evaluate(model, axis, raw, module, left, right):
    bound = endpoint_bound(model, axis, module, left, right)
    original = faces.check(model, axis, left, right, raw, bound)
    require(not raw.guarded and not original["flux"], "shared public physical flux failed")
    ck, certificate = synthesis.synthesize(model, axis, left, right, raw.flux_left.copy(), raw.flux_right.copy())
    require(ck.flux_left == raw.flux_left and ck.flux_right == raw.flux_right, "physical flux changed")
    require(certificate["predecessor_rejected"] is (True if ck.speed2 > 0 else None),
            "missing minimality evidence")
    lanes = dict(raw=raw, ck=ck)
    if model.kind == "vlasov" and bound == 0:
        lanes["guarded"] = faces.guard(model, axis, left, right, raw, bound)
    audits = {lane: faces.check(model, axis, left, right, value, bound)
              for lane, value in lanes.items() if lane != "raw"}
    return lanes, dict(raw=original, **audits), certificate


def line(model, axis, module, points, raw):
    require(len(points) == 8 and len({tuple(q[k] for k in model.state) for q in points}) > 1,
            "line must contain eight cells and a jump")
    require(all(points[i][axis] == points[0][axis] + i for i in range(8)), "unit spacing")
    rows = [evaluate(model, axis, result, module, q, points[(i + 1) % 8])
            for i, (q, result) in enumerate(zip(points, raw, strict=True))]
    bounds = [audit["raw"]["bound"] for _, audit, _ in rows]
    row = dict(points=points, certificates=[cert for _, _, cert in rows])
    require(all(item[0].keys() == rows[0][0].keys() for item in rows), "mixed stationary line")
    for lane in rows[0][0]:
        results = [values[lane] for values, _, _ in rows]
        row[lane + "_checks"] = [audit[lane] for _, audit, _ in rows]
        row[lane] = vector_step.step(model, axis, points, results, bounds)
    return row


def audit_pair(model, axis, raw, module, left, right):
    lanes, audits, cert = evaluate(model, axis, raw, module, left, right)
    pair = {lane: dict(output=asdict(result), audit=audits[lane]) for lane, result in lanes.items()}
    return dict(certificate=cert, **pair)


def audit_line_controls(model, axis, module, label, fixtures, observations):
    require(next(iter(fixtures), None) == label, "predeclared control line must come first")
    points = fixtures[label]
    raw = observations[label]
    require(all(result is not None for result in raw), "missing native output on the control line")
    bounds = [endpoint_bound(model, axis, module, q, points[(i + 1) % 8]) for i, q in enumerate(points)]
    require(all(bound > 0 for bound in bounds), "control line requires nonzero speeds")
    return vector_step.step_controls(model, axis, points, raw, bounds)


def direction(model, axis, call):
    module = field if model.kind in ("maxwell", "vlasov") else gas
    record = dict(axis=axis, seed=module.SEED, pairs={}, lines={})
    pair_fixtures = capture(record, "fixtures", "pairs", module.pairs, model, axis) or {}
    line_fixtures = capture(record, "fixtures", "lines", module.lines, model, axis) or {}
    raw_pairs, raw_lines = {}, {}
    for label, (left, right) in pair_fixtures.items():
        captured = capture(record, "native_pair", label, observe, model, axis, call, module, left, right)
        raw, output = captured if captured is not None else (None, None)
        raw_pairs[label] = raw
        record["pairs"][label] = dict(left=left, right=right, raw=dict(output=output))
    for label, points in line_fixtures.items():
        raw, outputs = [], []
        for i, left in enumerate(points):
            j = (i + 1) % len(points)
            captured = capture(record, "native_face", f"{label}/face{i}", observe,
                               model, axis, call, module, left, points[j])
            result, output = captured if captured is not None else (None, {})
            raw.append(result)
            outputs.append(dict(left=i, right=j, **output))
        raw_lines[label] = raw
        record["lines"][label] = dict(points=points, raw=dict(faces=outputs))

    # Keep the raw rows available even when validation of a derived lane fails.
    if model.kind == "maxwell" and model.cleaning:
        record["witness"] = [capture(record, "witness", str(magnetic), field.longitudinal_witness,
                                     model, axis, magnetic) for magnetic in (False, True)]
    seen = set()
    for label, (left, right) in pair_fixtures.items():
        key = tuple(tuple(sorted(q.items())) for q in (left, right))
        if key in seen:
            record.setdefault("failures", []).append(dict(stage="fixtures", label=label,
                                                           type="ValueError", message="duplicate input"))
        seen.add(key)
        if raw_pairs[label] is not None:
            assessed = capture(record, "pair_check", label, audit_pair, model, axis, raw_pairs[label], module, left, right)
            if assessed is not None:
                record["pairs"][label].update(assessed)
    for label, points in line_fixtures.items():
        if all(result is not None for result in raw_lines[label]):
            assessed = capture(record, "line_check", label, line, model, axis, module, points, raw_lines[label])
            if assessed is not None:
                record["lines"][label] = assessed
    label = control_line(model)
    record["control_line"] = label
    record["controls"] = capture(record, "line_controls", label, audit_line_controls,
                                 model, axis, module, label, line_fixtures, raw_lines)
    return record


def run(cache, cc, scratch):
    before = sources()
    pins = [pin for pin in native_lf.inventory(cache) if pin.entry.repository in COUNTS]
    excluded = [pin.record() for pin in pins if pin.classification == "wave_propagation"]
    require(len(excluded) == 1 and excluded[0]["variant"] == "compressible_euler_2d"
            and tuple(excluded[0]["axes"]) == ("x", "y"), "unexpected exclusion")
    compiler = native_lf.Compiler(cc, scratch)
    details, rows, mismatches = {}, [], []
    for pin in pins:
        if pin.classification == "wave_propagation":
            continue
        require(pin.classification == "standard_lf", "unrecognized interface")
        name = pin.entry.variant
        require(name == pin.model.prefix and name not in details, "variant mismatch")
        print(name, flush=True)
        try:
            call = compiler.compile(pin)
        except Exception as error:
            failure = describe_failure(error)
            details[name] = dict(build=dict(error=failure), axes={axis: dict(axis=axis, pairs={}, lines={},
                                 failures=[dict(stage="build", label=name, **failure)]) for axis in pin.axes})
            mismatches.extend([name, axis, f"native build failed: {failure}"] for axis in pin.axes)
            continue
        details[name] = dict(build=call.metadata, axes={})
        for axis in pin.axes:
            try:
                evidence = direction(pin.model, axis, call)
            except Exception as error:
                evidence = dict(axis=axis, pairs={}, lines={},
                                failures=[dict(stage="direction", label=axis, **describe_failure(error))])
            details[name]["axes"][axis] = evidence
            try:
                rows.append(dict(repository=pin.entry.repository, **summary(pin.model, axis, evidence)))
            except Exception as error:
                mismatches.append([name, axis, str(error)])
    require(len(details) == 29 and len(rows) + len(mismatches) == 70, "incomplete audit")
    if not mismatches:
        require(Counter(row["repository"] for row in rows) == COUNTS, "incomplete family")
    require(before == sources(), "audit source changed during measurement")
    face_evidence = None
    try:
        face_evidence = controls.face_controls()
        check_face_controls(face_evidence)
    except Exception as error:
        failure = describe_failure(error)
        if face_evidence is None:
            face_evidence = dict(error=failure)
        mismatches.append(["face_controls", "all", f"{failure['type']}: {failure['message']}"])
    return dict(format=1, compiler=compiler.provenance, sources=before, exclusions=excluded,
                face_controls=face_evidence, rows=rows, mismatches=mismatches), details


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=ROOT / ".lake/public-pde")
    parser.add_argument("--cc", default="clang")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "choose a new output directory")
    with TemporaryDirectory(prefix="ck-vector-") as folder:
        result, details = run(args.cache.resolve(), args.cc, Path(folder))
    payload = json.dumps(serial(details), sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    args.out.mkdir(parents=True)
    with (args.out / "samples.json.gz").open("xb") as out:
        with gzip.GzipFile(filename="", mode="wb", fileobj=out, mtime=0) as archive:
            archive.write(payload)
    result["detail_sha256"] = digest(payload)
    (args.out / "results.json").write_text(json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n")
    require(not result["mismatches"], str(result["mismatches"]))
    print("Checked 70 directions and 2,800 interface pairs")


if __name__ == "__main__":
    main()
