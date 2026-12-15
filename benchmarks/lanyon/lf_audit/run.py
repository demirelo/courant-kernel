"""Inventory pinned fluctuation routines and audit the scalar interfaces."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import formula
import records
import native_lf
import scalar
import step

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
MANIFEST = HERE.parent / "upstream.json"


def require(test, label):
    if not test:
        raise ValueError(label)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def sources():
    files = [HERE / name for name in ("run.py", "records.py", "native_lf.py", "formula.py", "scalar.py", "step.py")]
    files += [MANIFEST, HERE.parent / "inventory.py", ROOT / "docs/LF-AUDIT-PRD.md"]
    files.extend(HERE.parent / "flux_audit" / name for name in ("models.py", "rational.py", "native.py", "subset.py"))
    return {str(p.relative_to(ROOT)): digest(p.read_bytes()) for p in files}


def encode(value):
    return (json.dumps(value, ensure_ascii=False, sort_keys=True, allow_nan=False, separators=(",", ":"))
            + "\n").encode("utf-8")


def candidate(pin):
    return pin.entry.repository in ("BurgersEquation", "AdvectionDiffusion")


def run(cache, cc, scratch):
    before = sources()
    pins = native_lf.inventory(cache)
    require(len(pins) == 72, "incomplete corpus")
    inventory = [pin.record() for pin in pins]
    classifications = Counter(p.classification for p in pins)
    require(classifications == {"standard_lf": 65, "scalar_dg_named": 6, "wave_propagation": 1},
            "unexpected inventory classification")
    scalar_counts = Counter(p.classification for p in pins if candidate(p))
    require(scalar_counts == {"standard_lf": 36, "scalar_dg_named": 6}, "scalar classification changed")
    compiler = native_lf.Compiler(cc, scratch)
    details, summary = [], []
    controls = scalar.negative_controls()
    builds = {}

    def order(pin):
        name = pin.entry.variant
        return (name not in ("inviscid_burgers_1d", "inviscid_burgers_2d"),
                pin.entry.repository != "BurgersEquation", name)

    for pin in sorted(filter(candidate, pins), key=order):
        entry = pin.entry
        data = entry.cache_path(cache).read_bytes()
        require(digest(data) == pin.source_sha256, "pinned input changed")
        formulas = {axis: formula.check(data.decode(), pin.model, axis) for axis in pin.axes}
        require(all(data["prefix"] == pin.routine_prefix + "_" + axis + "_"
                    for axis, data in formulas.items()), "inconsistent source and compiled interface")
        call = compiler.compile(pin)
        builds[entry.variant] = call.metadata["adapter_sha256"]
        checks = scalar.run_pin(pin, call)
        records.check_parameters(entry.variant, pin.axes, checks["parameter_controls"])
        if len(details) == 1:
            scalar.verify_required_zero_witnesses([details[0]["interfaces"], checks])
        lines = step.audit(pin, call)
        details.append({"interfaces": checks, "lines": lines, "formulas": formulas, "build": call.metadata})
        for axis in pin.axes:
            matching = [row for row in lines if row["axis"] == axis]
            summary.append(records.summarize(entry.repository, entry.variant, axis, checks["axes"][axis],
                                             matching, formulas[axis]))
            require(summary[-1]["classification"] == pin.classification, "row classification differs from pin")
    require(Counter(r["repository"] for r in summary) == {"BurgersEquation": 36, "AdvectionDiffusion": 36},
            "wrong number of directions per family")
    require(len(details) == 42 and len(summary) == 72, "missing scalar variant or direction")
    scalar.verify_required_zero_witnesses([pin["interfaces"] for pin in details])
    require(Counter(r["classification"] for r in summary) == {"standard_lf": 64, "scalar_dg_named": 8},
            "wrong number of scalar directions by interface")
    print("Tested all scalar directions", flush=True)
    for pin in pins:
        if not candidate(pin) and pin.classification in native_lf.RUNNABLE:
            builds[pin.entry.variant] = compiler.compile(pin).metadata["adapter_sha256"]
    require(len(builds) == 71, "missing compiled LF interfaces")
    require(before == sources(), "audit source changed")
    return (dict(format=1, sources=before, manifest_sha256=digest(MANIFEST.read_bytes()), inventory=inventory,
                 classifications=dict(classifications), scalar_file_counts=dict(scalar_counts),
                 compiled_adapters=builds, negative_controls=controls, rows=summary, compiler=compiler.provenance),
            details)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=ROOT / ".lake/public-pde")
    parser.add_argument("--cc", default="clang")
    parser.add_argument("--out", type=Path, required=True, help="New directory for summary and complete records")
    args = parser.parse_args()
    require(not args.out.exists(), "choose a new output directory")
    with TemporaryDirectory(prefix="ck-lf-") as folder:
        summary, details = run(args.cache.resolve(), args.cc, Path(folder).resolve())
    payload = encode(details)
    args.out.mkdir(parents=True)
    summary["detail_sha256"] = digest(payload)
    with (args.out / "samples.json.gz").open("xb") as f:
        with gzip.GzipFile(filename="", mode="wb", fileobj=f, mtime=0) as archive:
            archive.write(payload)
    with (args.out / "results.json").open("x") as f:
        f.write(json.dumps(summary, indent=2, sort_keys=True, allow_nan=False) + "\n")
    print(f"{len(summary['inventory'])} pinned files classified, {len(details)} scalar files tested, "
          f"{len(summary['rows'])} directions")


if __name__ == "__main__":
    main()
