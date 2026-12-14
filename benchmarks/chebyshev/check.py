"""Recompute trial gates and summarize all eight matched comparisons."""
import argparse
import collections
import itertools
import json
import math
from pathlib import Path
import statistics

if __package__:
    from . import run
else:
    import run


def need(value, message):
    if not value:
        raise ValueError(message)


def evaluate(d):
    meta = d["metadata"]
    need(meta["flags"]==run.ad2.FLAGS and meta["upstream"]==run.baseline.SHA,"build")
    need(meta["hashes"]==run.hashes(),"source changed")
    need(0 <= meta["max_change"] <= 1e-5,"reference")
    records = d["rows"]
    arms = ("ck_chebyshev","ck_repeat","lanyon_chebyshev","lanyon_repeat")
    fallback = collections.Counter()
    accepted = []
    all_runs = []
    hashes = {}
    for plan,row in zip(run.design(),records,strict=True):
        need(all(row[k]==v for k,v in plan.items()),"schedule")
        need(list(row["data"])==list(plan["order"]) and row["inputs"][0]!=row["inputs"][1],"input")
        for case,data in row["data"].items():
            need(list(data)==plan["order"][case],"order")
            for arm,m in data.items():
                need(all(isinstance(v,(int,float)) and math.isfinite(v)
                         for k,v in m.items() if k!="output"),"nonfinite metrics")
                need(all(type(m[k]) is int and m[k]>=0
                         for k in ("ns","setup","solve","warm","dispose")),"time")
                need(m["solve"]>0 and (m["ns"]==m["solve"] and m["warm"]>0 if case=="reused"
                     else m["ns"]==m["setup"]+m["solve"]+m["dispose"] and m["warm"]==0),
                     "timer accounting")
                need(m["steps"]==146 and 0<=m["divergence"]<=1e-11 and
                     0<=m["error"]<=.0099 and m["minimum"]<=m["maximum"] and
                     0<=m["drift"]<=1e-10,"accuracy")
                key = (row["shear"],tuple(row["mode"]),row["phase"],arm)
                need(len(bytes.fromhex(m["output"]))==32 and
                     hashes.setdefault(key,m["output"])==m["output"],"result changed")
                if arm.endswith("chebyshev"):
                    need(m["degree"]==56 and 1<=m["rho"]<=1+1e-11 and
                         3.54e-6<=m["escape"]<=3.55e-6,"setup")
                    ref = data[arm.split("_")[0]+"_repeat"]
                    if m["accepted"]==1:
                        need(m["fallback"]==0 and m["backend"]==1 and m["reason"]==0 and
                             0<=m["gap"]<=m["estimate"]<=.001 and 0<=m["norm"]<=m["ceiling"],
                             "estimate")
                        accepted.append(m)
                    else:
                        need(m["accepted"]==0 and m["fallback"]==1 and m["reason"] in range(1,5)
                             and m["backend"]==2 and m["gap"]==0 and m["output"]==ref["output"],
                             "fallback")
                        fallback[m["reason"]] += 1
                else:
                    need(all(m[k]==0 for k in ("accepted","fallback","degree","backend","reason")),
                         "repetition")
                all_runs.append(m)
    print("Accepted",len(accepted),"fallback reasons",dict(fallback))
    print("Max error and relative mass drift",*(max(m[k] for m in all_runs) for k in ("error","drift")))
    if accepted:
        print("Accepted maxima", {k:max(m[k] for m in accepted)
                                  for k in ("gap","estimate","norm","escape","error")})
    ratios = []
    losses = 0
    for shear, case in itertools.product((False,True),("fresh","reused")):
        items = [r["data"][case] for r in records if r["shear"]==shear]
        need(collections.Counter(tuple(a) for a in items)==
             collections.Counter(itertools.permutations(arms)),"balance")
        for src in ("ck","lanyon"):
            a,b = src+"_repeat", src+"_chebyshev"
            losses += sum(x[a]["ns"]<=x[b]["ns"] for x in items)
            ratios.append(statistics.median(x[a]["ns"]/x[b]["ns"] for x in items))
            print("shear" if shear else "vortex",case,src,
                  *[round(statistics.median(x[key]["ns"] for x in items)/1e6,4) for key in (a,b)],
                  round(ratios[-1],4))
    success = not fallback and min(ratios)>1
    print("Losses or ties",losses,"of",len(records)*4)
    print("Timing checks only. Run audit.py with the four records for a verified comparison.")
    return success


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("path",nargs="?",type=Path,default=run.HERE/"results.json")
    evaluate(json.loads(p.parse_args().path.read_text()))
