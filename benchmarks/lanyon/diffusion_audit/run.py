#!/usr/bin/env python3
"""Replay scalar-state diffusion checks against the 28 immutable offline C pins."""
import argparse
from collections import Counter
from copy import deepcopy
from dataclasses import replace
from fractions import Fraction as Q
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from model import (EXCLUDED, RANDOM_CASES, admissible_parameters, flux, geometry, gradient,
                   gradient_inputs, inventory_keys, model_for, stencil_inputs, symmetric_positive,
                   tensor, validator_cases, variants)
from native import MUTANTS, Public, compiler_provenance

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from inventory import CACHE, MANIFEST, atomic_write, blob_hash, read_manifest

TOLERANCE = Q(1, 10**12)


def pairs_without_duplicates(items):
    result = dict(items)
    if len(result) != len(items):
        raise ValueError("repeated key in pin manifest")
    return result


def selected_pins():
    json.loads(MANIFEST.read_bytes(), object_pairs_hook=pairs_without_duplicates)
    pins, digest = read_manifest()
    all_keys = inventory_keys()
    excluded = {(repo, name) for repo, family in EXCLUDED.items() for name in variants(family)}
    family_pins = {(p.repository, p.variant): p for p in pins if p.kind == "C" and p.repository in EXCLUDED}
    if set(family_pins) != all_keys | excluded:
        raise ValueError("missing or unexpected files in the scalar PDE manifest")
    return {key: family_pins[key] for key in sorted(all_keys)}, digest


class Evidence:
    def __init__(self):
        self.seen = set()
        self.worst_absolute = None
        self.worst_scaled = None
        self.failures = []

    def add(self, sample, result, reference, scale):
        if sample in self.seen:
            raise ValueError(f"repeated sample {sample}")
        self.seen.add(sample)
        if math.isfinite(result):
            error = abs(Q(result) - reference)
            if self.worst_absolute is None or error > Q(self.worst_absolute["value"]):
                self.worst_absolute = {"sample": sample, "value": str(error)}
            if scale:
                scaled = error / scale
                if self.worst_scaled is None or scaled > Q(self.worst_scaled["value"]):
                    self.worst_scaled = {"sample": sample, "value": str(scaled)}
            if error <= TOLERANCE * scale:
                return
        self.failures.append({"sample": sample, "actual_hex": float(result).hex(),
                              "reference": str(reference), "term_scale": str(scale)})

    def result(self, required):
        observed = len(self.seen)
        return {"required": required, "observations": observed, "deficit": max(0, required - observed),
                "unexpected": max(0, observed - required), "worst_absolute_error": self.worst_absolute,
                "worst_scaled_error": self.worst_scaled, "failed_samples": self.failures,
                "status": "pass" if required == observed and not self.failures else "mismatch"}


def group_counts(n):
    return {"manufactured": 4 + n + n * (n - 1) // 2, "cancellation": 2 * (n - 1),
            "impulse": 4 * n - 2, "random_signed": RANDOM_CASES}


def required_counts(model):
    n = len(model.axes)
    params = 1 if model.tensor and n == 1 else 2
    grids = 2 if n == 1 else 3
    stencil = {kind: count * params * grids for kind, count in group_counts(n).items()}
    return params * (4 * n + 3), stencil


def validator_report(model, public):
    rows = []
    for label, q, expected in validator_cases(model):
        domain = symmetric_positive(model, q)
        upstream = public.valid(q)
        rows.append({"sample": label, "input_hex": [f.hex() for f in q],
                     "harness_admissible": domain, "harness_expected": expected,
                     "public_accepted": upstream, "contract_difference": upstream != domain,
                     "numeric_use": "eligible" if domain and upstream else "excluded"})
    return rows


def update_digest(digest, sample, *vectors):
    line = [sample, *[[float(x).hex() for x in v] for v in vectors]]
    digest.update((json.dumps(line, separators=(",", ":")) + "\n").encode())


def guarded_parameters(model, q):
    if not symmetric_positive(model, q):
        raise ValueError("diffusion requires finite positive scalar or positive definite symmetric part")
    return tensor(model, q)


def axis_report(model, normal, public):
    n = len(model.axes)
    direct_required, families_required = required_counts(model)
    stencil_required = sum(families_required.values())
    grad_evidence = [Evidence() for _ in range(n)]
    direct = Evidence()
    composed = Evidence()
    calls = Counter()
    exclusions = []
    digest = hashlib.sha256()
    geometries = [("equal", geometry(n, normal, True)), ("unequal", geometry(n, normal, False))]
    if n > 1:
        geometries.append(("side_stretched", geometry(n, normal, False, stretched=True)))
    for parameter_name, q in admissible_parameters(model).items():
        try:
            matrix = guarded_parameters(model, q)
        except ValueError as exc:
            exclusions.append({"sample": parameter_name, "reason": str(exc)})
            continue
        if not public.valid(q):
            exclusions.append({"sample": parameter_name, "reason": "public parameter validator"})
            continue
        for label, g in gradient_inputs(n):
            sample = f"{parameter_name}/{label}"
            update_digest(digest, sample, q, g)
            reference, scale = flux(matrix, normal, g)
            direct.add(sample, public.flux(normal, q, g), reference, scale)
        for geometry_name, geo in geometries:
            coords = tuple(x for point in geo.coordinates for x in point)
            for label, kind, u in stencil_inputs(geo):
                sample = f"{parameter_name}/{geometry_name}/{label}"
                update_digest(digest, sample, q, coords, u)
                try:
                    expected = gradient(geo, u)
                except ValueError as exc:
                    exclusions.append({"sample": sample, "reason": str(exc)})
                    continue
                actual = public.gradient(geo, q, u)
                calls[kind] += 1
                for evidence, value, (reference, scale) in zip(grad_evidence, actual, expected, strict=True):
                    evidence.add(sample, value, reference, scale)
                if not all(map(math.isfinite, actual)):
                    exclusions.append({"sample": sample, "reason": "nonfinite public gradient before flux"})
                    continue
                reference, _ = flux(matrix, normal, tuple(value for value, _ in expected))
                scale = sum(abs(coefficient) * pair[1]
                            for coefficient, pair in zip(matrix[normal], expected, strict=True))
                composed.add(sample, public.flux(normal, q, actual), reference, scale)

    checks = {"prescribed_flux": direct.result(direct_required), "interface_flux": composed.result(stencil_required),
              "interface_gradient": {axis: evidence.result(stencil_required)
                                     for axis, evidence in zip(model.axes, grad_evidence, strict=True)}}
    stats = (checks["prescribed_flux"], checks["interface_flux"], *checks["interface_gradient"].values())
    matched = not exclusions and calls == Counter(families_required) and all(r["status"] == "pass" for r in stats)
    return checks | {"stencil_families": {k: {"required": count, "observed": calls[k],
                                            "deficit": max(0, count - calls[k])}
                                          for k, count in families_required.items()},
                     "input_sha256": digest.hexdigest(), "rejected_inputs": exclusions,
                     "status": "pass" if matched else "mismatch"}


def coverage_issues(rows):
    expected = {(key[0], key[1], axis): model_for(*key) for key in inventory_keys()
                for axis in model_for(*key).axes}
    seen = set()
    issues = []
    for row in rows:
        key = (row["repository"], row["variant"], row["axis"])
        if key in seen or key not in expected:
            issues.append(f"repeated or unexpected axis {'/'.join(key)}")
            continue
        seen.add(key)
        if row["status"] in ("missing_pin", "hash_mismatch", "source_or_build_error"):
            issues.append(f"unavailable evidence {'/'.join(key)}")
            continue
        model = expected[key]
        direct, counts = required_counts(model)
        stencil = sum(counts.values())
        gradient_map = row.get("interface_gradient", {})
        if set(gradient_map) != set(model.axes):
            issues.append(f"wrong gradient components {'/'.join(key)}")
        checks = (("prescribed_flux", row.get("prescribed_flux", {}), direct),
                  ("interface_flux", row.get("interface_flux", {}), stencil),
                  *((axis, gradient_map.get(axis, {}), stencil) for axis in model.axes))
        for name, observed, required in checks:
            if observed.get("required") != required or observed.get("observations") != required:
                issues.append(f"missing, excessive or unverified observations {'/'.join(key)}/{name}")
            elif observed.get("status") not in ("pass", "mismatch") or observed.get("worst_absolute_error") is None:
                issues.append(f"missing result {'/'.join(key)}/{name}")
        stencil_map = row.get("stencil_families", {})
        if set(stencil_map) != set(counts) or any(
                stencil_map[name].get("required") != count or stencil_map[name].get("observed") != count
                for name, count in counts.items() if name in stencil_map):
            issues.append(f"wrong stencil family counts {'/'.join(key)}")
    issues.extend(f"missing axis {'/'.join(key)}" for key in sorted(expected.keys() - seen))
    return issues


def pin_report(pin, cc, cache, work):
    model = model_for(pin.repository, pin.variant)
    identity = {"repository": pin.repository, "variant": pin.variant, "revision": pin.revision,
                "source_url": pin.url, "git_blob_sha1": pin.expected_blob, "observed_git_blob_sha1": None,
                "coefficient_kind": "tensor" if model.tensor else "isotropic"}
    rows = [identity | {"axis": a, "interface_gradient_function": f"{model.prefix}_centered_diffusion_{a}_interface_gradient",
                         "diffusive_flux_function": f"{model.prefix}_{a}_diffusive_flux"} for a in model.axes]
    details = identity | {"parameter_fields": model.parameter_names}
    try:
        data = pin.cache_path(cache).read_bytes()
    except FileNotFoundError:
        return [r | {"status": "missing_pin"} for r in rows], details | {"status": "missing_pin"}
    observed = blob_hash(data)
    details["observed_git_blob_sha1"] = observed
    for row in rows:
        row["observed_git_blob_sha1"] = observed
    if observed != pin.expected_blob:
        return [r | {"status": "hash_mismatch"} for r in rows], details | {"status": "hash_mismatch"}
    try:
        public = Public(cc, model, data, work)
    except (ValueError, OSError, subprocess.TimeoutExpired) as exc:
        error = {"status": "source_or_build_error", "reason": str(exc).replace(str(work), "<build>")}
        return [r | error for r in rows], details | error
    validations = validator_report(model, public)
    validator_ok = all(r["harness_expected"] == r["harness_admissible"]
                       and (r["public_accepted"] or not r["harness_admissible"]) for r in validations)
    details |= {"status": "pass" if validator_ok else "mismatch", "validator_cases": validations}
    return [r | axis_report(model, i, public) for i, r in enumerate(rows)], details


def record_mutations(cc, pins, cache, work, rows):
    key = ("AdvectionDiffusion", "advection_diffusion_full_3d")
    model = model_for(*key)
    pin = pins[key]
    data = pin.cache_path(cache).read_bytes()
    if blob_hash(data) != pin.expected_blob:
        raise ValueError("unverified negative-control fixture")
    q = admissible_parameters(model)["nonsymmetric_spd_part"]
    matrix = guarded_parameters(model, q)
    geo = geometry(3, 0, False)
    controls = {}
    for name in MUTANTS:
        faulty = Public(cc, model, data, work, name)
        evidence = Evidence()
        if name in ("wrong_sign", "wrong_row", "transpose"):
            probe = (2 ** -46, 0.0, 0.0) if name == "wrong_sign" else (0.0, 0.75, 0.0)
            reference, scale = flux(matrix, 0, probe)
            evidence.add(name, faulty.flux(0, q, probe), reference, scale)
        else:
            # Slot 3 is upper transverse y on the low side of an x interface.
            u = tuple(1.0 if i in (1, 3) else 0.0 for i in range(len(geo.slots)))
            component = 0 if name == "wrong_spacing" else 1
            reference, scale = gradient(geo, u)[component]
            evidence.add(name, faulty.gradient(geo, q, u)[component], reference, scale)
        controls[name] = {"detected": bool(evidence.failures), "failed_samples": evidence.failures}
    for name in ("missing_axis", "repeated_axis", "missing_component", "missing_observation"):
        mutant = deepcopy(rows)
        first = next(row for row in mutant if row.get("interface_gradient"))
        if name == "missing_axis":
            mutant.remove(first)
        elif name == "repeated_axis":
            mutant.append(first.copy())
        elif name == "missing_component":
            del first["interface_gradient"]["x"]
        else:
            first["prescribed_flux"]["observations"] -= 1
        issues = coverage_issues(mutant)
        controls[name] = {"detected": bool(issues), "diagnostic": issues}
    return controls


def invalid_geometry_controls():
    geo = geometry(3, 0, False)
    controls = {}
    for failure in ("nonfinite_state", "nonfinite_coordinate", "zero_spacing", "negative_spacing"):
        coords = [list(p) for p in geo.coordinates]
        u = [1.0] * len(coords)
        if failure == "nonfinite_state":
            u[0] = math.inf
        elif failure == "nonfinite_coordinate":
            coords[0][0] = math.nan
        elif failure == "zero_spacing":
            coords[1][0] = coords[0][0]
        else:
            coords[1][0] = coords[0][0] - 0.25
        try:
            gradient(replace(geo, coordinates=tuple(tuple(p) for p in coords)), u)
        except ValueError as exc:
            controls[failure] = {"detected": True, "reason": str(exc)}
        else:
            controls[failure] = {"detected": False}
    return controls


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=CACHE)
    parser.add_argument("--cc", default=os.environ.get("CC", "clang"))
    parser.add_argument("--results", type=Path, default=HERE / "results.json")
    args = parser.parse_args()
    pins, manifest_digest = selected_pins()
    compiler = compiler_provenance(args.cc)
    rows, parameters = [], []
    with TemporaryDirectory(prefix="ck-diffusion-audit-") as scratch:
        work = Path(scratch).resolve()
        for pin in pins.values():
            checks, validators = pin_report(pin, args.cc, args.cache, work)
            rows.extend(checks)
            parameters.append(validators)
        coverage = coverage_issues(rows)
        controls = invalid_geometry_controls()
        if not coverage:
            controls |= record_mutations(args.cc, pins, args.cache, work, rows)
    source_hashes = {name: hashlib.sha256((HERE / name).read_bytes()).hexdigest()
                     for name in ("model.py", "native.py", "run.py")}
    report = {"format": 1, "scope": "scalar-state diffusion components",
              "manifest_sha256": manifest_digest, "audit_source_sha256": source_hashes,
              "tolerance": str(TOLERANCE), "compiler_provenance": compiler,
              "coverage_issues": coverage, "parameter_validators": parameters,
              "negative_controls": controls, "rows": rows}
    atomic_write(args.results, (json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n").encode())
    counts = Counter(r["status"] for r in rows)
    print(f"{len(pins)} pins, {len(rows)} axis rows: {dict(counts)}")
    print(f"Wrote {args.results}")
    return int(bool(coverage) or counts["pass"] != len(rows) or any(r["status"] != "pass" for r in parameters)
               or any(not r["detected"] for r in controls.values()))


if __name__ == "__main__":
    sys.exit(main())
