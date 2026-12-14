"""Recheck the source snapshot, all accuracy gates and the published tables."""
import argparse
import json
from pathlib import Path

import numpy as np

if __package__:
    from . import run_trial as trial
else:
    import run_trial as trial
from benchmarks.synthesis.design import ARMS, CASES, RATIOS, SEED, schedule

FILE = trial.HERE/"measurements.json"
MARK = "<!-- measured tables -->"


def check(b,why):
    if not b:
        raise ValueError(why)


def validate(record):
    m = record["metadata"]
    check(m["hashes"]==trial.hashes(),"stale sources")
    check((m["flags"],m["threads"],m["sweep_mib"],m["source"],m["sha256"],m["seed"])==
          (trial.ad2.FLAGS,1,512,trial.URL,trial.SHA,SEED),"wrong protocol")
    rows = record["rows"]
    check(len(rows)==24,"missing trials")
    for row,plan in zip(rows,schedule(),strict=True):
        check(all(row[k]==v for k,v in plan.items()),"plan mismatch")
        check(list(row["data"])==list(plan["order"]),"condition order changed")
        check(len(row["inputs"])==4 and row["inputs"][0]!=row["inputs"][1],"inputs")
        for case,r in row["data"].items():
            check(list(r["methods"])==plan["order"][case],"method order changed")
            check(0<=r["gap"]<=1e-10,"inconsistent methods")
            for name,x in r["methods"].items():
                trial.validate(x,name,case)
                check(x["max_peclet"]==max(map(abs,row["velocity"]))/(trial.ref.D*trial.ref.N),
                      "velocity mismatch")
                if name.endswith("auto"):
                    check(x["eligible"] and x["reason"]=="power_selected"
                          and x["threshold_steps"]==68.625,"wrong automatic choice")


def stats(rows,case,a,b):
    methods = [row["data"][case]["methods"] for row in rows]
    ratios = np.array([p[a]["ns"]/p[b]["ns"] for p in methods])
    idx = np.random.default_rng(714209).integers(0,6,(10000,6))
    dist = np.median(ratios.reshape(6,4)[idx].reshape(-1,24),axis=1)
    order = [list(p).index(a)<list(p).index(b) for p in methods]
    return dict(median=np.median(ratios),interval=np.percentile(dist,[2.5,97.5]),
                low=min(ratios),high=max(ratios),a_first=np.median(ratios[order]),
                b_first=np.median(ratios[np.logical_not(order)]))


def tables(record):
    validate(record)
    rows = record["rows"]
    lines = ["| Condition | Coefficients | Algorithm | Median ms | Median setup ms |",
             "|---|---|---|---:|---:|"]
    names = dict(ck_repeat="CK repeat",ck_auto="CK power",lanyon_repeat="Lanyon-derived repeat",
                 lanyon_auto="Lanyon-derived power")
    for case in CASES:
        for name in ARMS:
            ms = [r["data"][case]["methods"][name] for r in rows]
            elapsed = np.median([m["ns"] for m in ms])/1e6
            setup = np.median([m["setup_ns"] for m in ms])/1e6
            src,algo = names[name].split()
            lines.append(f"| {case.title()} | {src} | {algo} | {elapsed:.3f} | {setup:.3f} |")
    lines+=["","| Condition | Numerator / denominator | Median | Descriptive 95% interval | Range | Numerator first | Denominator first |",
            "|---|---|---:|---:|---:|---:|---:|"]
    for a,b in RATIOS:
        for case in CASES:
            s = stats(rows,case,a,b)
            lo,hi = s["interval"]
            lines.append(f"| {case.title()} | {names[a]} / {names[b]} | {s['median']:.3f}× | "
                         f"{lo:.3f}–{hi:.3f} | {s['low']:.3f}–{s['high']:.3f} | "
                         f"{s['a_first']:.3f} | {s['b_first']:.3f} |")
    trials = [t for row in rows for t in row["data"].values()]
    all_m = [m for t in trials for m in t["methods"].values()]
    lines+=["", "| Largest absolute error | Largest relative mass drift | Largest pairwise gap |",
            "|---:|---:|---:|",f"| {max(m['error'] for m in all_m):.7g} | "
            f"{max(m['drift'] for m in all_m):.6g} | {max(t['gap'] for t in trials):.6g} |"]
    return "\n".join(lines)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("record",nargs="?",type=Path,default=FILE)
    path = p.parse_args().record
    table = tables(json.loads(path.read_text()))
    if path.resolve()==FILE.resolve():
        parts = (trial.HERE/"README.md").read_text().split(MARK)
        check(len(parts)==3 and parts[1].strip()==table,"published table differs")
    print(table)
