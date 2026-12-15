"""Reproduce the opt-in Chebyshev trial on the frozen AD2 velocity fields."""
import argparse
import ctypes as ct
import hashlib
import json
import platform
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(ROOT))
from benchmarks.synthesis import run_trial as baseline
from benchmarks.synthesis.design import VELOCITIES, schedule
from benchmarks.ad2 import reference as ref
from tools import ad2

N=128
SOURCES=["solver/ck_cheb.c","solver/ck_cheb.h","benchmarks/chebyshev/compare.c",
         "benchmarks/chebyshev/run.py","docs/CHEBYSHEV-PRD.md","solver/ck_ad2.c","solver/ck_ad2.h",
         "benchmarks/ad2/adapter.c","benchmarks/ad2/matched.c","tools/ad2.py",
         "benchmarks/ad2/reference.py","benchmarks/synthesis/design.py","benchmarks/synthesis/run_trial.py"]


def hashes():
    return {s:hashlib.sha256((ROOT/s).read_bytes()).hexdigest() for s in SOURCES}


class Options(ct.Structure):
    _fields_=[("tolerance",ct.c_double),("limit",ct.c_size_t)]


class Info(ct.Structure):
    _fields_=[("base",ad2.Info),("rho",ct.c_double),("delta",ct.c_double),("escape",ct.c_double),
              ("estimate",ct.c_double),
              ("degree",ct.c_size_t),("accepted",ct.c_size_t),("fallback",ct.c_size_t)]


class Detail(ct.Structure):
    _fields_=[("estimate",ct.c_double),("mean",ct.c_double),("norm",ct.c_double),
              ("ceiling",ct.c_double),("degree",ct.c_size_t),("backend",ct.c_int),
              ("reason",ct.c_int)]


def build(folder,source):
    if source:
        data=source.read_bytes()
    else:
        with urllib.request.urlopen(baseline.URL,timeout=30) as f:
            data=f.read()
    if baseline.digest(data)!=baseline.SHA:
        raise ValueError("incorrect upstream digest")
    (folder/baseline.SOURCE).write_bytes(data)
    subprocess.run(["cc",*ad2.FLAGS,"-I",str(ROOT/"solver"),"-I",str(folder),
                    str(HERE/"compare.c"),"-o",str(folder/"driver.so"),"-lm"],check=True)


def load(folder):
    f=ct.CDLL(str(folder/"driver.so")).project
    f.argtypes=[ct.c_int]*3+[ct.POINTER(ad2.Config),ct.POINTER(Options)]+[ad2.PTR]*3+[
        ct.POINTER(Info),ct.POINTER(ct.c_uint64),ad2.PTR,ct.POINTER(Detail),ad2.PTR]
    f.restype=ct.c_int
    return f


def apply(fn,name,reuse,q,warm,out,faces,sweep,rows=None,degree=56,basis=None):
    n=len(q)
    if any(x.shape!=(n,n) or x.dtype!=np.float64 or not x.flags.c_contiguous
           or not x.flags.aligned for x in (q,warm,out,*faces)):
        raise ValueError("bad arrays")
    if rows is not None and (rows.shape!=(n,n,5) or rows.dtype!=np.float64 or
                             not rows.flags.c_contiguous or not rows.flags.writeable):
        raise ValueError("bad row storage")
    if basis is not None and (basis.shape!=(degree+2,n,n) or basis.dtype!=np.float64 or
                              not basis.flags.c_contiguous or not basis.flags.writeable):
        raise ValueError("bad basis storage")
    detail=Detail()
    cfg=ad2.Config(n,1,.002,1,1e-11,*map(ad2.ptr,faces))
    options=Options(.001,degree)
    rep,t=Info(),(ct.c_uint64*6)()
    args=(name.startswith("lanyon"),name.endswith("chebyshev"),reuse,ct.byref(cfg),
          ct.byref(options),ad2.ptr(q),ad2.ptr(warm),ad2.ptr(out),ct.byref(rep),t,
          ad2.ptr(rows) if rows is not None else None,ct.byref(detail),
          ad2.ptr(basis) if basis is not None else None)
    out.fill(np.nan)
    if not reuse:
        np.bitwise_xor(sweep,1,out=sweep)
    rc=fn(*args)
    if rc or not np.isfinite(out).all():
        raise ValueError(f"invalid solve {rc}")
    return dict(ns=t[4]-t[3] if reuse else t[5]-t[0],setup=t[1]-t[0],warm=t[2]-t[1],
                solve=t[4]-t[3],dispose=t[5]-t[4],steps=rep.base.steps,
                divergence=rep.base.max_abs_divergence,degree=rep.degree,rho=rep.rho,
                estimate=rep.estimate,accepted=rep.accepted,fallback=rep.fallback,delta=rep.delta,
                escape=rep.escape,mean=detail.mean,norm=detail.norm,ceiling=detail.ceiling,
                reason=detail.reason,backend=detail.backend)


def design():
    for plan in schedule():
        i=4*VELOCITIES.index(tuple(plan["velocity"]))+plan["phase"]
        for shear in (False, True) if plan["process"]%2==0 else (True, False):
            yield dict(process=plan["process"],shear=shear,mode=[[1,0],[2,1]][i//6%2],
                       phase=i%6,replicate=i//12,order={k:[n.replace("auto","chebyshev") for n in a]
                                                       for k,a in plan["order"].items()})


def measure(fn,plan,sweep,basis):
    mode=plan["mode"]
    phase=np.exp(1j*plan["phase"]*np.pi/6)
    z=ref.plane(N,*mode)*phase
    q=.5+.5*z.real
    warm=.5+.5*z.imag
    target=.5+.5*(phase*basis).real
    faces=ref.faces(N,plan["shear"])
    fingerprints=lambda:[baseline.digest(a.tobytes()) for a in (q,warm,*faces)]
    original=fingerprints()
    out=np.empty_like(q)
    data={}
    for case,order in plan["order"].items():
        stats,outputs={},{}
        for name in order:
            m=apply(fn,name,case=="reused",q,warm,out,faces,sweep)
            if original!=fingerprints():
                raise ValueError("changed inputs")
            m.update(output=baseline.digest(out.tobytes()),error=float(np.max(abs(out-target))),minimum=float(out.min()),
                     maximum=float(out.max()),drift=float(abs(out.mean()-q.mean())/q.mean()))
            outputs[name]=out.copy()
            stats[name]=m
        for src in ("ck","lanyon"):
            k,r=src+"_chebyshev",src+"_repeat"
            stats[k]["gap"]=float(np.max(abs(outputs[k]-outputs[r])))
        data[case]=stats
    return dict(plan,data=data,inputs=original)


def worker(folder,pid):
    fn=load(folder)
    sweep=np.ones(512*1024**2,dtype=np.uint8)
    rows=[]
    for plan in design():
        if plan["process"]!=pid:
            continue
        basis=np.load(folder/(str(plan["shear"])+str(plan["mode"][0])+".npy"),allow_pickle=False)
        if len(rows)<2:
            measure(fn,plan,sweep,basis)
        rows.append(measure(fn,plan,sweep,basis))
    (folder/f"{pid}.json").write_text(json.dumps(rows,allow_nan=False))


def run(path,source):
    if path.exists():
        raise ValueError("use new file")
    meta=dict(hashes=hashes(),flags=ad2.FLAGS,upstream=baseline.SHA,platform=platform.platform(),
              compiler=subprocess.check_output(["cc","--version"],text=True).splitlines()[0],
              numpy=np.__version__,python=platform.python_version(),max_change=0.)
    with tempfile.TemporaryDirectory() as td:
        folder=Path(td)
        build(folder,source)
        for shear in (False,True):
            for m,l in [(1,0),(2,1)]:
                a=ref.evolve(m,l,32,600,shear,N)
                b=ref.evolve(m,l,48,1200,shear,N)
                delta=float(np.max(abs(a-b)))
                if not delta<=1e-5:
                    raise ValueError("reference refinement failed")
                meta["max_change"]=max(meta["max_change"],delta)
                np.save(folder/(str(shear)+str(m)+".npy"),b)
        rows=[]
        for i in range(6):
            subprocess.run([sys.executable,str(HERE/"run.py"),"--worker",td,str(i)],check=True)
            rows.extend(json.loads((folder/f"{i}.json").read_text()))
            print(len(rows),"cases",flush=True)
        if hashes()!=meta["hashes"]:
            raise ValueError("sources changed during measurement")
        with path.open("x") as f:
            json.dump(dict(metadata=meta,rows=rows),f,allow_nan=False,indent=2)
            f.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--worker",nargs=2,help=argparse.SUPPRESS)
    p.add_argument("--source",type=Path)
    p.add_argument("--out",type=Path)
    args=p.parse_args()
    if args.worker:
        worker(Path(args.worker[0]),int(args.worker[1]))
    elif args.out:
        run(args.out,args.source)
    else:
        p.error("provide --out")
