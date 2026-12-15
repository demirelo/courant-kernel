"""Build a per-pair index. A local adapter exercises only the listed components."""
import argparse
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent

# One entry per pinned component used. Keep changes local to the cited reports.
CASES = {
    "linear_advection_1d": ("wave1", "Limited pulse and signed sine"),
    "linear_advection_1d_dg_p1": ("dg", "Gaussian, inferred width"),
    "linear_advection_1d_dg_p2": ("dg", "Gaussian, inferred width"),
    "linear_advection_2d": ("fv2", "Rigid rotation"),
    "linear_advection_2d_dg_p2": ("dg2", "Faces only, volume probe failed"),
    "advection_diffusion_iso_1d": ("fv", "Sine with diffusion"),
    "advection_diffusion_iso_2d": ("../chebyshev", "CK variable-flow coefficient experiment"),
    "advection_diffusion_full_2d": ("fv2", "Y arithmetic only, validator excludes zero Dxx"),
    "maxwell_2d": ("maxwell", "Plane wave with projected and original components"),
    "hyperbolic_maxwell_2d": ("pec", "Cavity pulse, one convergence gate failed"),
    "inviscid_burgers_1d": ("burgers", "Sine shock and open pulse"),
    "hyperbolic_ideal_mhd_2d": ("mhd2", "Orszag–Tang, symmetry and wave speed failures"),
    "ideal_mhd_1d": ("mhd1", "Brio–Wu, wave speed probe failed"),
    "compressible_euler_2d": ("euler", "Four quadrants and thin grids"),
}


def render():
    source = (HERE/"upstream.json").read_bytes()
    pins = json.loads(source)
    inventory = json.loads((HERE/"inventory-check.json").read_text())
    if hashlib.sha256(source).hexdigest()!=inventory["manifest_sha256"]:
        raise ValueError("pinned inventory changed")
    files = {(f["repository"],f["variant"],f["kind"]): f for f in inventory["files"]}
    lines = ["# Public component coverage", "",
             "A linked experiment uses part of a public C implementation in a local driver.",
             "Each row has a C syntax check and a Lean source check. Lean source presence",
             "does not establish proof validity. The [inventory](CORPUS.md) records warnings.",
             "The [comparison index](README.md) explains outstanding differences.", "",
             "| Repository | Component | C syntax | Lean file | Local numerical work |",
             "|---|---|---|---|---|"]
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
            ref = "No run"
            if name in CASES:
                path,text = CASES[name]
                if not (HERE/path/"README.md").is_file():
                    raise ValueError("missing numerical report")
                ref = f"[{text}]({path}/README.md)"
            url = f"https://github.com/lanyonai/{repo}/blob/{pin['revision']}"
            lines.append(f"| {repo} | [`{name}`]({url}/implementations/{name}.c) | "
                         f"{'Accepted' if ok else 'Failed'} | [Present]({url}/proofs/{name}.lean) | {ref} |")
    if len(files)!=len(inventory["files"]) or len(files)!=2*len(names) or CASES.keys()-names:
        raise ValueError("inventory mismatch")
    lines.insert(2,f"Local numerical work touches {len(CASES)} of {len(names)} component pairs.\n")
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
