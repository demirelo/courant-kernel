#!/usr/bin/env python3
"""Replay the physical axis-flux audit against the offline pinned C corpus."""
import argparse
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from inventory import CACHE, atomic_write, blob_hash, read_manifest

from models import SAMPLE_GENERATOR, admissible, constraint_fluxes, model_for, reference, sample, source_convention
from native import Compiler, CompilerError, native_flux
from rational import Polynomial
from subset import Body, Unsupported, check_axis_set, check_structs, flux_tokens, source_text

SAMPLES = 40
TOLERANCE = Fraction(1, 10**12)
SUCCESS = ("pass", "convention_match")


def exact_verdict(outputs, expected):
    differences = {}
    for name, polynomial in expected.items():
        delta = outputs[name] - polynomial
        if delta.terms:
            differences[name] = delta.coefficients()
    return {"status": "mismatch" if differences else "equal",
            "source_minus_reference": differences}


def record_worst(current, field, index, value):
    if current is None or value > Fraction(current["value"]):
        return {"field": field, "sample": index, "value": str(value)}
    return current


def native_verdict(model, axis, expected, call):
    signs = {field: {"+": 0, "-": 0, "0": 0} for field in expected}
    inactive = [name for name, polynomial in expected.items() if not polynomial.terms]
    report = {"credited_samples": 0, "requested_samples": SAMPLES,
              "inactive_fields": inactive, "exact_reference_signs": signs,
              "exclusions": [], "mismatches": [],
              "worst_absolute_error": None, "worst_term_scaled_error": None}
    digest = hashlib.sha256()
    for index in range(SAMPLES):
        values, exact = sample(model, axis, index)
        sample_record = {name: value.hex() for name, value in values.items()}
        digest.update((json.dumps(sample_record, sort_keys=True) + "\n").encode())
        if not admissible(model, exact):
            report["exclusions"].append({"sample": index, "reason": "independent domain"})
            continue
        status, actual = native_flux(call, model, axis, values)
        if status:
            report["exclusions"].append({"sample": index, "native_status": status,
                                         "reason": "native validator or binary64 environment"})
            continue
        report["credited_samples"] += 1
        direct = reference(model, axis, exact)
        for field, polynomial in expected.items():
            value, scale = polynomial.evaluate(exact)
            if value != direct[field]:
                raise ValueError(f"normal form disagrees with direct oracle for {model.prefix}/{axis}/{field}")
            signs[field]["+" if value > 0 else "-" if value < 0 else "0"] += 1
            result = actual[field]
            if not math.isfinite(result):
                report["mismatches"].append({"sample": index, "field": field, "actual": result.hex(),
                                              "reason": "nonfinite result"})
                continue
            error = abs(Fraction.from_float(result) - value)
            report["worst_absolute_error"] = record_worst(report["worst_absolute_error"], field, index, error)
            if scale:
                report["worst_term_scaled_error"] = record_worst(
                    report["worst_term_scaled_error"], field, index, error / scale)
            if error > TOLERANCE * scale:
                report["mismatches"].append({"sample": index, "field": field, "actual": result.hex(),
                                              "exact_reference": str(value), "term_sum": str(scale),
                                              "reason": "term-scaled bound" if scale else "nonzero zero-scale result"})
    report["inputs_sha256"] = digest.hexdigest()
    one_sided = set(inactive)
    if model.kind == "burgers":
        one_sided.add("flux_f")
    elif model.kind in ("euler", "isothermal"):
        momentum = "mom" if len(model.axes) == 1 else "mom" + axis
        one_sided.add("flux_" + momentum)
    report["missing_sign_coverage"] = [
        field for field, counts in signs.items()
        if field not in one_sided and not (counts["+"] and counts["-"])
    ]
    report["status"] = "equal_within_tolerance"
    if report["exclusions"] or report["mismatches"] or report["missing_sign_coverage"]:
        report["status"] = "mismatch"
    return report


def longitudinal_probe(call, model):
    """Evaluate a local pinned-GR cleaning eigenpair at fixed geometry."""
    values = dict.fromkeys(model.axes + model.parameters + model.state, 0.0)
    values.update(alpha=0.25, c=1.0, chi=1.0, gamma=1.0)
    base_status, base = native_flux(call, model, "x", values)
    values.update(Dx=1.0, phi=0.5)
    status, flux = native_flux(call, model, "x", values)
    difference = {field: flux[field] - base[field] for field in flux}
    expected = dict.fromkeys(flux, 0.0) | {"flux_Dx": 0.5, "flux_phi": 0.25}
    verified = status == base_status == 0 and not any(base.values()) and difference == expected
    return {
        "status": "distinct_eigenvalues" if verified else "mismatch",
        "displayed_spectrum_status": "mismatch" if verified else "unresolved",
        "native_status": status,
        "stationary_native_status": base_status,
        "fixed_geometry": {"alpha": "1/4", "beta": ["0", "0", "0"]},
        "parameters": {"c": "1", "chi": "1", "gamma": "1"},
        "nonzero_input": {"Dx": "1", "phi": "1/2"},
        "stationary_base_flux_hex": {field: value.hex() for field, value in base.items()},
        "native_flux_difference_hex": {field: value.hex() for field, value in difference.items()},
        "native_eigenvalue": "1/2" if verified else None,
        "displayed_eigenvalue_magnitude_chi_c_alpha": "1/4",
    }


def audit_variant(pin, data, compiler):
    """Build each exact axis row even if another axis has a mismatch."""
    observed = blob_hash(data) if data is not None else None
    base = {
        "repository": pin.repository, "revision": pin.revision, "variant": pin.variant,
        "source": pin.source_path, "source_url": pin.url,
        "git_blob_sha1": pin.expected_blob, "observed_git_blob_sha1": observed,
    }
    try:
        model = model_for(pin.repository, pin.variant)
    except ValueError as exc:
        return [base | {"axis": None, "status": "unsupported",
                        "exact": {"status": "unsupported", "reason": str(exc)},
                        "compiled": {"status": "not_run", "credited_samples": 0}}]
    rows = {}
    for axis in model.axes:
        rows[axis] = base | {
            "axis": axis,
            "function": f"{model.prefix}_{axis}_flux",
            "claim_scope": "gr_convention_only" if model.relativistic else "physical_convective_flux",
            "convention": source_convention(model),
            "denominator_obligations": [],
            "exact": {"status": "not_run"},
            "compiled": {"status": "not_run", "credited_samples": 0},
            "status": "blocked",
        }

    if observed != pin.expected_blob:
        for row in rows.values():
            row["status"] = "hash_mismatch" if data is not None else "missing_pin"
        return list(rows.values())

    try:
        source, includes = source_text(data)
        check_structs(source, model)
        check_axis_set(source, model)
    except Unsupported as exc:
        for row in rows.values():
            row["status"] = "unsupported"
            row["exact"] = {"status": "unsupported", "reason": str(exc)}
        return list(rows.values())

    parsed = {}
    for axis, row in rows.items():
        try:
            parsed[axis] = Body(model, flux_tokens(source, model, axis)[1]).run()
        except Unsupported as exc:
            row["exact"] = {"status": "unsupported", "reason": str(exc)}
            row["status"] = "unsupported"

    expected = {}
    for axis, (outputs, obligations) in parsed.items():
        row = rows[axis]
        expected[axis] = {name: Polynomial.coerce(value) for name, value in reference(model, axis).items()}
        row["denominator_obligations"] = obligations
        row["exact"] = exact_verdict(outputs, expected[axis])
        if model.relativistic and model.cleaning:
            alternate = constraint_fluxes(axis)
            row["cleaning_constraint_comparison"] = {
                "scope": "replace effective E_n,H_n with D_n,B_n at fixed scalar prefactors",
                "source_minus_D_B_convention": exact_verdict(outputs, alternate)["source_minus_reference"],
            }
        if row["exact"]["status"] == "mismatch":
            row["status"] = "mismatch"

    if len(parsed) != len(rows):
        for row in rows.values():
            row["compiled"]["reason"] = "source subset check failed"
        return list(rows.values())

    try:
        call = compiler.compile(model, data, source, includes, pin.variant)
    except (CompilerError, Unsupported, OSError) as exc:
        for row in rows.values():
            row["compiled"] = {"status": "blocked", "credited_samples": 0, "reason": str(exc)}
            if row["status"] == "blocked":
                row["status"] = "unsupported" if isinstance(exc, Unsupported) else "compile_error"
        return list(rows.values())

    for axis, row in rows.items():
        row["compiled"] = native_verdict(model, axis, expected[axis], call)
        success = row["exact"]["status"] == "equal" and row["compiled"]["status"] == "equal_within_tolerance"
        if pin.variant == "gr_hyperbolic_maxwell_3d" and axis == "x":
            row["longitudinal_cleaning_probe"] = longitudinal_probe(call, model)
            success = success and row["longitudinal_cleaning_probe"]["status"] == "distinct_eigenvalues"
        row["status"] = ("convention_match" if model.relativistic else "pass") if success else "mismatch"
    return list(rows.values())


def save(path, result):
    data = (json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()
    atomic_write(path, data)
    return hashlib.sha256(data).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=CACHE, help="offline corpus cache")
    parser.add_argument("--cc", default=os.environ.get("CC", "clang"), help="C11 compiler")
    parser.add_argument("--results", type=Path, default=HERE / "results.json")
    parser.add_argument("--provenance", type=Path, default=HERE / "compiler-provenance.json")
    args = parser.parse_args()
    if args.results.resolve() == args.provenance.resolve():
        parser.error("results and provenance must use different paths")
    pins, digest = read_manifest()
    pins = sorted((pin for pin in pins if pin.kind == "C"), key=lambda p: (p.repository, p.variant))
    rows = []
    with TemporaryDirectory(prefix="ck-flux-audit-") as temp:
        compiler = Compiler(args.cc, Path(temp).resolve())
        for pin in pins:
            try:
                data = pin.cache_path(args.cache).read_bytes()
            except FileNotFoundError:
                data = None
            rows.extend(audit_variant(pin, data, compiler))
        provenance_digest = save(args.provenance, compiler.provenance)
    save(args.results, {"format": 1, "manifest_sha256": digest, "sample_generator": SAMPLE_GENERATOR,
                        "compiler_provenance_sha256": provenance_digest,
                        "term_scaled_tolerance": str(TOLERANCE), "rows": rows})
    print(f"Wrote {len(rows)} axis rows for {len(pins)} C pins to {args.results}")
    for row in rows:
        if row["status"] not in SUCCESS:
            print(f"{row['repository']}/{row['variant']}/{row['axis']}: {row['status']}", file=sys.stderr)
    return int(any(row["status"] not in SUCCESS for row in rows))


if __name__ == "__main__":
    sys.exit(main())
