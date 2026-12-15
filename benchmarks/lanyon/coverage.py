"""Build a per-pair index. A local adapter exercises only the listed components."""
import argparse
import hashlib
import json
import re
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent

# One entry per pinned component used. Keep changes local to the cited reports.
CASES = {
    "linear_advection_1d": ("wave1", "Limited pulse and signed sine"),
    "linear_advection_1d_dg_p1": ("dg", "Gaussian, inferred width"),
    "linear_advection_1d_dg_p2": ("dg", "Gaussian, inferred width"),
    "linear_advection_2d": ("fv2", "Rigid rotation"),
    "linear_advection_3d": ("advection_cube", "Signed periodic transport and analytic translation"),
    "linear_advection_2d_dg_p2": ("dg2", "Faces only, volume probe failed"),
    "advection_diffusion_iso_1d": ("fv", "Sine with diffusion"),
    "advection_diffusion_iso_2d": ("../chebyshev", "CK variable-flow coefficient experiment"),
    "advection_diffusion_full_2d": ("fv2", "Y arithmetic only, validator excludes zero Dxx"),
    "advection_diffusion_iso_3d": ("ad3", "Periodic isotropic diffusion with advection"),
    "advection_diffusion_full_3d": ("ad3", "Periodic full tensor with advection"),
    "maxwell_2d": ("maxwell", "Plane wave with projected and original components"),
    "hyperbolic_maxwell_2d": ("pec", "Cavity pulse, one convergence gate failed"),
    **{f"es_vlasov_{x}x{v}v": ("vlasov", "Pinned flux probes and independent CK transport")
       for v in range(1,4) for x in range(1,v+1)},
    **{f"inviscid_burgers_1d_dg_p{p}": ("burgers_dg", "Sine and pulse, zero-speed guard")
       for p in (1,2)},
    **{f"inviscid_burgers_2d_dg_p{p}": ("burgers2_probe", "Guarded faces, volume discrepancies")
       for p in (1,2)},
    "inviscid_burgers_2d": ("burgers_plane", "Unsplit finite volume with periodic and copied endpoints"),
    "inviscid_burgers_3d": ("burgers_cube", "Periodic cube with line, wave and rational checks"),
    "viscous_burgers_isotropic_1d": ("viscous_line", "Periodic line with constant scalar viscosity"),
    "viscous_burgers_isotropic_2d": ("viscous_grids", "Periodic square with axial and diagonal reference fields"),
    "viscous_burgers_isotropic_3d": ("viscous_grids", "Periodic cube with axial and diagonal reference fields"),
    "viscous_burgers_full_1d": ("viscous_line", "Same four problems with the full viscosity file"),
    "inviscid_burgers_1d": ("burgers", "Sine shock and open pulse"),
    "hyperbolic_ideal_mhd_2d": ("mhd2", "Orszag–Tang, symmetry and wave speed failures"),
    "ideal_mhd_1d": ("mhd1", "Brio–Wu, wave speed probe failed"),
    "compressible_euler_2d": ("euler", "Four quadrants and thin grids"),
}


def axes(name):
    phase = re.fullmatch(r"es_vlasov_([123])x([123])v", name)
    if phase:
        nx, nv = map(int, phase.groups())
        return tuple("xyz"[:nx]) + tuple("v" + a for a in "xyz"[:nv])
    dim = re.search(r"_([123])d(?:_|$)", name)
    if not dim:
        raise ValueError(f"unknown axes for {name}")
    return tuple("xyz"[:int(dim[1])])


def raw_fluxes(audit, pins, digest):
    """Check archived evidence against the inventory independently of the parser."""
    if audit["manifest_sha256"] != digest:
        raise ValueError("flux manifest changed")
    provenance = (HERE/"flux_audit/compiler-provenance.json").read_bytes()
    if audit["compiler_provenance_sha256"] != hashlib.sha256(provenance).hexdigest():
        raise ValueError("flux compiler provenance changed")
    expected = {(repo, name, axis): (pin["revision"], pair["C"])
                for repo, pin in pins.items() for name, pair in pin["variants"].items()
                for axis in axes(name)}
    seen = set()
    for row in audit["rows"]:
        key = row["repository"], row["variant"], row["axis"]
        if key not in expected or key in seen:
            raise ValueError(f"unexpected flux evidence for {key}")
        seen.add(key)
        revision, blob = expected[key]
        if (row["revision"] != revision or row["git_blob_sha1"] != blob
                or row["observed_git_blob_sha1"] != blob):
            raise ValueError(f"incorrect flux pin for {key}")
        numeric = row["compiled"]
        gr = key[0] == "GeneralRelativisticMaxwell"
        if (row["status"] != ("convention_match" if gr else "pass")
                or gr != (row["claim_scope"] == "gr_convention_only")
                or numeric["missing_sign_coverage"]
                or row["exact"]["status"] != "equal"
                or row["exact"]["source_minus_reference"]
                or numeric["status"] != "equal_within_tolerance"
                or numeric["mismatches"] or numeric["exclusions"]
                or numeric["credited_samples"] != 40 or numeric["requested_samples"] != 40
                or not 0 <= Fraction(numeric["worst_term_scaled_error"]["value"]) <= Fraction(1, 10**12)):
            raise ValueError(f"unresolved raw flux check for {key}")
    if seen != set(expected):
        raise ValueError("missing flux evidence")
    return len(seen)


def diffusion_axes(report, pins, digest):
    """Keep scalar centered-difference evidence separate from complete solves."""
    expected = {(repo, name, axis): (pin["revision"], blobs["C"])
                for repo, pin in pins.items() for name, blobs in pin["variants"].items()
                if name.startswith(("advection_diffusion_", "viscous_burgers_"))
                for axis in axes(name)}
    if report["manifest_sha256"] != digest or report["coverage_issues"]:
        raise ValueError("diffusion inventory changed")
    for name in ("model.py", "native.py", "run.py"):
        actual = hashlib.sha256((HERE/"diffusion_audit"/name).read_bytes()).hexdigest()
        if report["audit_source_sha256"][name] != actual:
            raise ValueError("diffusion audit source changed")
    seen = set()
    for row in report["rows"]:
        key = row["repository"], row["variant"], row["axis"]
        if key not in expected or key in seen:
            raise ValueError(f"unexpected diffusion evidence for {key}")
        seen.add(key)
        revision, blob = expected[key]
        gradients = row["interface_gradient"]
        if (row["revision"] != revision or row["git_blob_sha1"] != blob or
                row["observed_git_blob_sha1"] != blob or row["status"] != "pass" or
                row["rejected_inputs"] or set(gradients) != set(axes(key[1]))):
            raise ValueError(f"incomplete diffusion evidence for {key}")
        for stat in (row["prescribed_flux"], row["interface_flux"], *gradients.values()):
            if (stat["status"] != "pass" or stat["failed_samples"] or
                    not stat["observations"] == stat["required"] > 0 or
                    not 0 <= Fraction(stat["worst_scaled_error"]["value"]) <= Fraction(1, 10**12)):
                raise ValueError(f"failed diffusion check for {key}")
    if seen != set(expected):
        raise ValueError("missing diffusion evidence")
    return {name for _, name, _ in seen}, len(seen)


def fluctuation_axes(audit, pins, digest):
    """Count only full, independently checked scalar-direction records."""
    import gzip
    from collections import Counter

    if audit["manifest_sha256"] != digest:
        raise ValueError("fluctuation manifest changed")
    actual = gzip.decompress((HERE / "lf_audit/samples.json.gz").read_bytes())
    if hashlib.sha256(actual).hexdigest() != audit["detail_sha256"]:
        raise ValueError("fluctuation records changed")
    entries = {(repo, name): (entry["revision"], pair["C"])
               for repo, entry in pins.items() for name, pair in entry["variants"].items()}
    classes = {}
    for item in audit["inventory"]:
        key = item["repository"], item["variant"]
        if key in classes or entries.get(key) != (item["revision"], item["git_blob_sha1"]):
            raise ValueError("wrong fluctuation pin")
        if tuple(item["axes"]) != axes(key[1]):
            raise ValueError("fluctuation directions changed")
        classes[key] = item["classification"]
    if entries.keys() != classes.keys() or Counter(classes.values()) != {
        "standard_lf": 65, "scalar_dg_named": 6, "wave_propagation": 1
    }:
        raise ValueError("fluctuation inventory changed")
    expected = {(repo, name, axis) for repo, name in entries
                if repo in ("BurgersEquation", "AdvectionDiffusion") for axis in axes(name)}
    seen = set()
    for row in audit["rows"]:
        key = row["repository"], row["variant"], row["axis"]
        if key not in expected or key in seen:
            raise ValueError("unexpected fluctuation evidence")
        if row["classification"] != classes[key[:2]]:
            raise ValueError("wrong fluctuation interface")
        raw, guarded = row["lines"]["raw"], row["lines"]["guarded"]
        finite = 1 if key[0] == "BurgersEquation" else 2
        if raw != {"fail_nonfinite": 1, "pass": finite} or guarded != {"pass": finite + 1}:
            raise ValueError("unaccounted line failure")
        if row["raw_nonfinite"] <= 0 or row["guarded_pass"] != row["probes"]:
            raise ValueError("missing zero-speed witness or guard failure")
        seen.add(key)
    if seen != expected:
        raise ValueError("missing fluctuation direction")
    return {name for _, name, _ in seen}, len(seen)


def vector_waves(report, pins, digest):
    """Render recorded failures even when the CK path passed."""
    import gzip
    if report["mismatches"] or report["sources"]["benchmarks/lanyon/upstream.json"] != digest:
        raise ValueError("vector source or outcome mismatch")
    payload = gzip.decompress((HERE / "vector_lf/samples.json.gz").read_bytes())
    if hashlib.sha256(payload).hexdigest() != report["detail_sha256"]:
        raise ValueError("vector evidence changed")
    expected = {(repo, name, normal) for repo, config in pins.items()
                if repo not in ("AdvectionDiffusion", "BurgersEquation")
                for name in config["variants"] if name != "compressible_euler_2d" for normal in axes(name)}
    labels = {}
    for row in report["rows"]:
        name = row["variant"]
        expected.remove((row["repository"], name, row["axis"]))
        if row["ck_pass"] != 40 or row["ck_step_pass"] != row["lines"] or not row["lines"]:
            raise ValueError("incomplete vector check")
        if row["raw_nonfinite"]:
            label = "Raw NaN at rest"
        elif row["speeds"].get("under"):
            label = "Raw speed too low in some cases"
        else:
            label = "Raw speed matched"
        if labels.setdefault(name, label) != label:
            raise ValueError("vector directions need separate labels")
    if expected or len(labels) != 29 or len(report["rows"]) != 70:
        raise ValueError("missing vector direction")
    return labels


def render():
    source = (HERE/"upstream.json").read_bytes()
    pins = json.loads(source)
    inventory = json.loads((HERE/"inventory-check.json").read_text())
    if hashlib.sha256(source).hexdigest()!=inventory["manifest_sha256"]:
        raise ValueError("pinned inventory changed")
    audit = json.loads((HERE/"flux_audit/results.json").read_text())
    n_flux = raw_fluxes(audit, pins, inventory["manifest_sha256"])
    diff = json.loads((HERE/"diffusion_audit/results.json").read_text())
    diffusion, n_diff = diffusion_axes(diff, pins, inventory["manifest_sha256"])
    lf_report = json.loads((HERE/"lf_audit/results.json").read_text())
    lf, n_lf = fluctuation_axes(lf_report, pins, inventory["manifest_sha256"])
    vector = vector_waves(json.loads((HERE/"vector_lf/results.json").read_text()), pins, inventory["manifest_sha256"])
    files = {(f["repository"],f["variant"],f["kind"]): f for f in inventory["files"]}
    lines = ["# Public component coverage", "",
             f"The [flux audit](flux_audit/README.md) checked {n_flux} directional formulas",
             f"and {40*n_flux:,} compiled samples. Each flux entry lists the axes checked.",
             "For 12 relativistic Maxwell directions the match covers only a local",
             "[formula convention](../../docs/GR-FLUX-CHECK.md). A longitudinal speed",
             "differs from the published spectrum. The other 132 directions match the",
             "specified convective fluxes. Only the final column counts extra experiments.",
             "A raw flux match gives",
             "no evidence about the full solver, diffusion, limiters or speed.", "",
             f"The [diffusion audit](diffusion_audit/README.md) checked {n_diff} directions in",
             f"{len(diffusion)} files. It checks scalar gradients and diffusive fluxes.",
             "A file with DG functions can also contain scalar functions. A scalar",
             "pass gives no evidence about modal diffusion or jump terms.", "",
             f"The [wave audit](lf_audit/README.md) tested {n_lf} scalar directions",
             f"in {len(lf)} files. Every direction had a raw zero-speed failure.",
             "The separate guard passed. These are scalar convective components.",
             "The [vector audit](vector_lf/README.md) checked 70 more directions in",
             "29 files. The CK split used the same physical fluxes. All 160 CK line",
             "steps passed. The speed labels compare with endpoint magnitudes,",
             "using the local convention for GR. A [separate audit](euler_waves/README.md)",
             "tested both axes of the 2D Euler wave propagation interface.", "",
             "Each row has a C syntax check and a Lean source check. Lean source presence",
             "does not establish proof validity. The [inventory](CORPUS.md) records warnings.",
             "The [comparison index](README.md) explains outstanding differences.", "",
             "| Repository | Component | C syntax | Lean file | Convective flux | Scalar diffusion | LF wave tests | Additional numerical work |",
             "|---|---|---|---|---|---|"]
    names = set()
    for repo, pin in pins.items():
        for name, blobs in pin["variants"].items():
            if name in names:
                raise ValueError("ambiguous component")
            names.add(name)
            for lang in ("C","Lean"):
                f = files[repo,name,lang]
                if f["revision"]!=pin["revision"] or f["git_blob_sha1"]!=blobs[lang]:
                    raise ValueError("wrong pin")
            ok = files[repo,name,"C"]["c_syntax"]["returncode"]==0
            ref = "No additional run"
            if name in CASES:
                path,text = CASES[name]
                if not (HERE/path/"README.md").is_file():
                    raise ValueError("missing numerical report")
                ref = f"[{text}]({path}/README.md)"
            url = f"https://github.com/lanyonai/{repo}/blob/{pin['revision']}"
            label = ", ".join(axes(name))
            wave_label = "Raw NaN, guard passed" if name in lf else vector.get(name, "[Separate Euler tests](euler_waves/README.md)")
            diff_label = label if name in diffusion else "—"
            if repo == "GeneralRelativisticMaxwell":
                label += " (convention only)"
            lines.append(f"| {repo} | [`{name}`]({url}/implementations/{name}.c) | "
                         f"{'Accepted' if ok else 'Failed'} | [Present]({url}/proofs/{name}.lean) | {label} | {diff_label} | {wave_label} | {ref} |")
    if len(files)!=len(inventory["files"]) or len(files)!=2*len(names) or CASES.keys()-names:
        raise ValueError("inventory mismatch")
    lines.insert(2,f"Beyond the component audits, numerical studies cover {len(CASES)} of {len(names)} component pairs.\n")
    return "\n".join(lines)+"\n"


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    path=HERE/"COVERAGE.md"
    text=render()
    if parser.parse_args().write:
        path.write_text(text)
    elif path.read_text()!=text:
        raise ValueError("regenerate the coverage index")
    print(text.splitlines()[2])
