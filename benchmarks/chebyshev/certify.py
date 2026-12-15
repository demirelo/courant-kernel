"""Reproduce one timed input, export its full basis and check two enclosures."""
import argparse
import json
import sys
import tempfile
from pathlib import Path

import numpy as np

import run
from tools.verify_chebyshev import verify


def example(fn,provider,shear,trial):
    z=run.ref.plane(run.N,2,1)
    q=.5+.5*z.real
    warm=.5+.5*z.imag
    out=np.empty_like(q)
    rows=np.full((*q.shape,5),np.nan)
    basis=np.full((58,*q.shape),np.nan)
    sweep=np.ones(1,dtype=np.uint8)
    faces=run.ref.faces(run.N,shear)
    arm=provider+"_chebyshev"
    info=run.apply(fn,arm,False,q,warm,out,faces,sweep,rows,basis=basis)
    if info["accepted"]!=1:
        raise ValueError("example required fallback")
    if trial is not None:
        records=[r for r in trial["rows"] if r["shear"]==shear and
                 r["mode"]==[2,1] and r["phase"]==0]
        digest=run.baseline.digest(out.tobytes())
        if trial["metadata"]["hashes"]!=run.hashes() or len(records)!=2 or any(
                r["data"][c][arm]["output"]!=digest for r in records for c in ("fresh","reused")):
            raise ValueError("output differs from timed run")
    direct=np.empty_like(q)
    run.apply(fn,arm,False,q,warm,direct,faces,sweep)
    if direct.tobytes()!=out.tobytes():
        raise ValueError("observation changed the result")
    data=dict(initial=q,output=out,rows=rows,basis=basis,steps=info["steps"],mean=info["mean"])
    bound,replay=verify(**data,tolerance=".001")
    if max(bound,replay)>info["estimate"]:
        raise ValueError("independent enclosure larger than estimate")
    print(provider,"shear" if shear else "vortex","estimate",info["estimate"],
          "trajectory",float(bound),"replay",float(replay),flush=True)
    return data


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path)
    p.add_argument("--trial",type=Path,help="also require the same bits as an archived run")
    p.add_argument("--provider",choices=("ck","lanyon"),default="ck")
    p.add_argument("--shear",action="store_true")
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    with tempfile.TemporaryDirectory() as td:
        # compare.c includes string.h before matched.c selects the POSIX API.
        # Set it before any libc headers for the strict C11 Linux replay.
        flags = run.ad2.FLAGS
        try:
            if sys.platform.startswith("linux"):
                run.ad2.FLAGS = [*flags, "-D_POSIX_C_SOURCE=200809L"]
            run.build(Path(td),args.source)
        finally:
            run.ad2.FLAGS = flags
        data=example(run.load(Path(td)),args.provider,args.shear,
                     json.loads(args.trial.read_text()) if args.trial else None)
        with args.out.open("xb") as stream:
            np.savez_compressed(stream,**data)
