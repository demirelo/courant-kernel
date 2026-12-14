"""Check both recorded schedules and the four independently replayable examples."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

if __package__:
    from . import run, check
else:
    import run, check
from tools.verify_chebyshev import verify


def digest(data):
    return hashlib.sha256(data).hexdigest()


def audit(directory):
    manifest = json.loads((run.HERE/"evidence.json").read_text())
    for name,sha in manifest["analysis"].items():
        check.need(digest((run.ROOT/name).read_bytes())==sha,"changed analysis or timing file")
    trials=[]
    for name in ("results.json","replication.json"):
        trial=json.loads((run.HERE/name).read_text())
        trials.append(trial)
        check.need(check.evaluate(trial),"timing gates failed")
    for a,b in zip(*(t["rows"] for t in trials),strict=True):
        for cond,arms in a["data"].items():
            for arm,m in arms.items():
                check.need(m["output"]==b["data"][cond][arm]["output"],"replication differs")
    expected = {f"chebyshev-{source}-{flow}.npz" for source in ("ck","lanyon")
                for flow in ("shear","vortex")}
    check.need(set(manifest["examples"])==expected,"expected exactly four records")
    for name,sha in manifest["examples"].items():
        path=directory/name
        check.need(digest(path.read_bytes())==sha,"changed evidence")
        _,src,flow=path.stem.split("-")
        with np.load(path,allow_pickle=False) as d:
            q,out=d["initial"],d["output"]
            steps=d["steps"].item()
            check.need(steps==146 and d["basis"].shape==(58,128,128),"wrong dimensions")
            bound,replay=verify(d["rows"],q,out,steps,d["basis"],d["mean"].item(),".001")
            for trial in trials:
                rows=[r for r in trial["rows"] if r["shear"]==(flow=="shear")
                      and r["phase"]==0 and r["mode"]==[2,1]]
                check.need(len(rows)==2,"missing case")
                for r in rows:
                    check.need(digest(q.tobytes())==r["inputs"][0],"different input")
                    for cond in ("fresh","reused"):
                        arm=r["data"][cond][src+"_chebyshev"]
                        check.need(digest(out.tobytes())==arm["output"],"different output")
                        check.need(max(bound,replay)<=arm["estimate"],"estimate exceeded")
            print(name,"trajectory",float(bound),"replay",float(replay))
    print("Both schedules and four selected output replays passed.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    audit(p.parse_args().directory)
