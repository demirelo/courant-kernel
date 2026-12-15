"""Save and independently enclose one computed variable-flow output."""
import argparse
import tempfile
from pathlib import Path

import numpy as np

import run
from tools.verify_krylov import check


def demo(folder,source,provider,path):
    run.build(folder,source)
    fn=run.load(folder)
    n=run.N
    q=.5+.5*run.ref.plane(n,2,1).real
    faces=run.ref.faces(n)
    out=np.empty_like(q)
    rows=np.empty(q.shape+(5,))
    sweep=np.ones(1,dtype=np.uint8)
    info=run.apply(fn,provider+"_krylov",False,q,q.copy(),out,faces,sweep,rows)
    if info["accepted"]!=1:
        raise ValueError("expected Arnoldi")
    record=dict(initial=q,output=out,rows=rows,steps=info["steps"])
    bound=check(**record,tolerance=".001")
    if bound>info["estimate"]:
        raise ValueError("measured estimate below independent enclosure")
    print(provider,info,"upper bound",bound,float(bound))
    altered=out.copy()
    altered[2,4]+=.01
    try:
        check(rows,q,altered,info["steps"],".001")
    except ValueError:
        pass
    else:
        raise AssertionError("changed result passed")
    rough=np.random.default_rng(158).normal(size=q.shape)
    control=run.apply(fn,provider+"_krylov",False,rough,q,altered,faces,sweep,degree=1)
    repeat=np.empty_like(q)
    run.apply(fn,provider+"_repeat",False,rough,q,repeat,faces,sweep)
    if control["fallback"]!=1 or not np.array_equal(repeat,altered):
        raise ValueError("missing rough-input fallback")
    with path.open("xb") as f:
        np.savez_compressed(f,**record)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path)
    p.add_argument("--provider",choices=("ck","lanyon"),default="ck")
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    with tempfile.TemporaryDirectory() as td:
        demo(Path(td),args.source,args.provider,args.out)
