"""Time the 32-tracer time loop only on Apple Silicon. Run with --out NEW.json."""
import argparse
import ctypes as ct
import json
import platform
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

from run import HERE, ad2, digest, ref

FLAGS = ["-std=c++17", "-O3", "-mcpu=native", "-ffp-contract=off", "-fno-fast-math",
         "-shared", "-fPIC"]
NAMES = ("cpp", "asm")


def coefficients(e, v, d, dt):
    n = len(e)
    mu = (d*n)*n*dt
    x, y = .5*e*n*dt, .5*v*n*dt
    w, s = np.roll(x,1,1), np.roll(y,1,0)
    return np.ascontiguousarray(np.stack([(1-4*mu)-((x-w)+(y-s)),
                                         mu-x,mu+w,mu-y,mu+s],axis=2))


def summary(rows):
    tables = {}
    for condition in ("swept","primed"):
        r = [v for v in rows if v["condition"] == condition]
        t = np.array([[v["ns"][name] for name in NAMES] for v in r])/1e6
        ratio = t[:,0]/t[:,1]
        tables[condition] = dict(median_ms=np.median(t,axis=0).tolist(),
                                 cpp_over_asm=float(np.median(ratio)),
                                 range=[float(ratio.min()),float(ratio.max())],
                                 by_first={k:float(np.median(ratio[[v["first"]==k for v in r]]))
                                           for k in NAMES})
    return tables


def run(folder):
    source = HERE/"arm64.cpp"
    target = folder/"step.so"
    subprocess.run(["clang++", *FLAGS, str(source), "-o", str(target)], check=True)
    advance = ct.CDLL(str(target)).advance
    advance.argtypes = [ct.c_int,ct.c_size_t,ct.c_size_t]+4*[ad2.PTR]
    advance.restype = None
    ck = ad2.build(folder)
    q = ref.tracers([ref.plane(ref.N,*m) for m in ref.MODES])
    other = np.roll(q,1,axis=2)
    first,second = np.empty_like(q),np.empty_like(q)
    sweep = np.ones(512*1024**2,dtype=np.uint8)
    rng = np.random.default_rng(40319)
    settings = [rng.permutation([0,1]*6) for _ in range(3)]
    rows = []
    for i in range(-1,12):
        e,v = ref.faces(ref.N,shift=(37*i,73*i))
        expected,info = ad2.solve(ck,q,e,v,ref.D,ref.T)
        co = coefficients(e,v,ref.D,info["dt"])
        if (info["steps"] != 583 or q.shape != (256,256,32) or
                any(not a.flags.c_contiguous or a.dtype!=np.float64
                    for a in (q,other,co,first,second))):
            raise ValueError("unexpected layout")
        inputs = [digest(memoryview(a).cast("B")) for a in (q,other,co)]
        for case in (int(settings[0][i]),1-int(settings[0][i])):
            lead = int(settings[case+1][i])
            ns = {}
            for method in (lead,1-lead):
                args = (method,256,583,ad2.ptr(co),ad2.ptr(q),ad2.ptr(first),ad2.ptr(second))
                first.fill(np.nan)
                second.fill(np.nan)
                if case:
                    advance(method,256,583,ad2.ptr(co),ad2.ptr(other),ad2.ptr(first),ad2.ptr(second))
                else:
                    np.bitwise_xor(sweep,1,out=sweep)
                start = time.perf_counter_ns()
                advance(*args)
                ns[NAMES[method]] = time.perf_counter_ns()-start
                if not np.array_equal(first.view(np.uint64),expected.view(np.uint64)):
                    raise ValueError(f"output differs at {i}, {case}, {method}")
                if inputs != [digest(memoryview(a).cast("B")) for a in (q,other,co)]:
                    raise ValueError("inputs changed")
            if i>=0:
                rows.append(dict(batch=i,condition=("swept","primed")[case],
                                 first=NAMES[lead],ns=ns,bitwise_equal=True))
        print(i+1, "of 12",flush=True)
    return dict(flags=FLAGS,os=platform.platform(),source_sha256=digest(source.read_bytes()),
                compiler=subprocess.check_output(["clang++","--version"],text=True).splitlines()[0],
                cpu=subprocess.check_output(["sysctl","-n","machdep.cpu.brand_string"],text=True).strip(),
                rows=rows,summary=summary(rows))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",required=True,type=Path)
    opts=parser.parse_args()
    if platform.system()!="Darwin" or platform.machine()!="arm64":
        parser.error("use Apple Silicon")
    if opts.out.exists():
        parser.error("use a new file")
    with tempfile.TemporaryDirectory() as td:
        record=run(Path(td))
    with opts.out.open("x") as f:
        json.dump(record,f,indent=2,allow_nan=False)
        f.write("\n")
    print(record["summary"])
