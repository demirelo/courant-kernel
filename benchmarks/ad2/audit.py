"""Check the matched record and reproduce the published table offline."""
import argparse
import json
from pathlib import Path
import re

import numpy as np

from trial import HERE, NAMES, CASES, SEED, SHA, URL, MIB, ad2, check_metrics, hashes, schedule

FILE = HERE/"matched-m4-max.json"
MARK = "<!-- matched data -->"


def require(ok, text):
    if not ok:
        raise ValueError(text)


def validate(data):
    m = data["metadata"]
    require(m["hashes"] == hashes(), "measured sources have changed")
    require((m["source"], m["upstream_sha256"], m["sweep_mib"], m["seed"],
             m["flags"], m["threads"]) == (URL, SHA, MIB, SEED, ad2.FLAGS, 1),
            "invalid source, build, conditioning or order")
    require(0 <= m["vortex_change"] <= 1e-5 and 0 <= m["shear_change"] <= 1e-5,
            "reference refinement failed")
    require(len(data["batches"]) == 50, "incomplete trial")
    qhash = data["batches"][0]["inputs"][:2]
    require(len(set(qhash)) == 2, "warm-up input equals test input")
    shear = dict(process=4,index=None,shift=[0,0],cases=list(CASES),
                 first=dict(fresh="ck",reused="lanyon"))
    for plan,row in zip([*schedule(),shear],[*data["batches"],data["shear"]],strict=True):
        require(all(row[k] == v for k,v in plan.items()), "unexpected order or shift")
        require(len(row["inputs"]) == 4 and row["inputs"][:2] == qhash
                and all(re.fullmatch("[a-f0-9]{64}", x) for x in row["inputs"]), "input hashes")
        require(list(row["measurements"]) == plan["cases"], "condition order")
        for case, record in row["measurements"].items():
            pair = record["pair"]
            require(set(pair) == set(NAMES) and next(iter(pair)) == plan["first"][case]
                    and 0 <= record["gap"] <= 1e-10, "method order or output disagreement")
            for k in ("dt","steps","max_peclet","max_abs_divergence"):
                require(pair["ck"][k] == pair["lanyon"][k], "different problem or time step")
            for x in pair.values():
                check_metrics(x)
                require(all(type(x[k]) is int and x[k] > 0 for k in ("ns","apply_ns")),
                        "nonpositive time")
                if case=="fresh":
                    require(all(type(x[k]) is int and x[k]>=0 for k in ("setup_ns","disposal_ns"))
                            and x["ns"]==x["apply_ns"]+x["setup_ns"]+x["disposal_ns"],"fresh time")
                else:
                    require(x["setup_ns"] is x["disposal_ns"] is None and
                            x["ns"]==x["apply_ns"], "reused time")


def stats(data, case):
    rows = data["batches"]
    pairs = [r["measurements"][case]["pair"] for r in rows]
    times = np.array([[p[n]["ns"] for n in NAMES] for p in pairs])/1e6
    ratios = times[:,1]/times[:,0]
    idx = np.random.default_rng(714209).integers(0,10,(10000,10))
    samples = np.median(ratios.reshape(10,5)[idx].reshape(-1,50),axis=1)
    first = np.array([next(iter(p)) for p in pairs])
    return dict(ms=np.median(times,axis=0), ratio=np.median(ratios),
                interval=np.percentile(samples,[2.5,97.5]), bounds=[min(ratios),max(ratios)],
                order=[np.median(ratios[first==n]) for n in NAMES],
                processes=np.median(ratios.reshape(5,10),axis=1),
                setup=[np.median([p[n]["setup_ns"] for p in pairs])/1e6 for n in NAMES]
                if case=="fresh" else None)


def report(data):
    validate(data)
    lines = ["| Condition | CK ms | Lanyon-derived ms | Paired ratio | Descriptive 95% interval | Min–max |",
             "|---|---:|---:|---:|---:|---:|"]
    results = {c:stats(data,c) for c in CASES}
    for c,s in results.items():
        x,y = s["ms"]
        a,b = s["interval"]
        lo,hi = s["bounds"]
        lines.append(f"| {c.title()} | {x:.2f} | {y:.2f} | {s['ratio']:.4f}× | {a:.4f}–{b:.4f} | {lo:.4f}–{hi:.4f} |")
    lines.extend(["","| Condition | CK first | Lanyon-derived first | Paired median in each process |",
                  "|---|---:|---:|---|"])
    for c,s in results.items():
        x,y = s["order"]
        v = ", ".join(f"{r:.4f}" for r in s["processes"])
        lines.append(f"| {c.title()} | {x:.4f} | {y:.4f} | {v} |")
    x,y = results["fresh"]["setup"]
    lines.extend(["",f"Descriptive median plan setup took {x:.3f} ms for CK and {y:.3f} ms for Lanyon-derived coefficients.",
                  "", "| Case | Largest absolute error | Largest relative mass drift | Largest paired difference |",
                  "|---|---:|---:|---:|"])
    for kind,rows in (("Vortex",data["batches"]),("Shear",[data["shear"]])):
        records = [v for r in rows for v in r["measurements"].values()]
        all_m = [m for v in records for m in v["pair"].values()]
        error = max(m["error"] for m in all_m)
        drift = max(m["drift"] for m in all_m)
        gap = max(v["gap"] for v in records)
        lines.append(f"| {kind} | {error:.7g} | {drift:.5g} | {gap:.5g} |")
    return "\n".join(lines)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("record", nargs="?", type=Path, default=FILE)
    args = p.parse_args()
    table = report(json.loads(args.record.read_text()))
    if args.record.resolve() == FILE.resolve():
        parts = (HERE/"README.md").read_text().split(MARK)
        require(len(parts)==3 and table==parts[1].strip(), "published table differs")
    print(table)
