"""Recompute the Arnoldi gates. Keep negative timing results visible."""
import argparse
import json
import math
import statistics
from pathlib import Path

if __package__:
    from . import run
else:
    import run


def require(ok,why):
    if not ok:
        raise ValueError(why)


def evaluate(d):
    meta=d["metadata"]
    require(meta["flags"]==run.ad2.FLAGS and meta["upstream"]==run.baseline.SHA,"settings")
    require(meta["hashes"]==run.hashes(),"source changed")
    require(0<=meta["max_change"]<=1e-5,"unresolved continuum reference")
    records=d["rows"]
    ms=[]
    for p,r in zip(run.design(),records,strict=True):
        require(all(r[k]==v for k,v in p.items()) and list(r["data"])==list(p["order"]),"schedule")
        for case,a in r["data"].items():
            require(list(a)==p["order"][case] and r["inputs"][0]!=r["inputs"][1],"order or input")
            for arm,m in a.items():
                require(all(isinstance(v,(int,float)) and math.isfinite(v) for v in m.values()),"nonfinite")
                require(all(type(m[k]) is int and m[k]>=0 for k in ("ns","setup","solve","warm","dispose")),"times")
                require(0<=m["drift"]<=1e-11,"mass regression")
                require(m["steps"]==146 and 0<=m["divergence"]<=1e-11 and
                        0<=m["error"]<=.0099 and m["minimum"]<=m["maximum"]
                        and 0<=m["drift"] and m["solve"]>0,"accuracy or time")
                require((m["ns"]==m["solve"] and m["warm"]>0) if case=="reused" else
                        (m["ns"]==m["setup"]+m["solve"]+m["dispose"] and m["warm"]==0),
                        "timer accounting")
                if arm.endswith("krylov"):
                    require(1<=m["rho"]<=1+1e-11 and m["accepted"]==1 and m["fallback"]==0,"unscorable fallback")
                    require(0<=m["gap"]<=m["estimate"]<=.001 and 1<=m["degree"]<=64,"estimate")
                else:
                    require(all(m[k]==0 for k in ("accepted","fallback","degree","rho","estimate")),"reference")
                ms.append(m)
    print("Maximum error, relative mass drift, difference vs repetition",
          max(m["error"] for m in ms),max(m["drift"] for m in ms),max(m.get("gap",0) for m in ms))
    print("Output range",min(m["minimum"] for m in ms),max(m["maximum"] for m in ms))
    for shear in (False,True):
        for case in ("fresh","reused"):
            items=[r["data"][case] for r in records if r["shear"]==shear]
            for src in ("ck","lanyon"):
                a,b=src+"_repeat",src+"_krylov"
                print("shear" if shear else "vortex",case,src,
                      *[round(statistics.median(x[key]["ns"] for x in items)/1e6,4) for key in (a,b)],
                      round(statistics.median(x[a]["ns"]/x[b]["ns"] for x in items),4))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path",nargs="?",type=Path,default=run.HERE/"results.json")
    args=parser.parse_args()
    evaluate(json.loads(args.path.read_text()))
