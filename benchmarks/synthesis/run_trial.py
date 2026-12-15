"""Measure both time algorithms on both sources of the same centered stencil."""
import argparse
import ctypes as ct
import itertools
import json
import platform
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0,str(ROOT))
from benchmarks.ad2.run import SHA, SOURCE, URL, digest
from benchmarks.ad2 import reference as ref
from benchmarks.synthesis.design import ARMS, CASES, SEED, schedule
from tools import ad2, synthesize as synth

FILES = ("docs/SYNTH-PRD.md", "solver/ck_ad2.c", "solver/ck_ad2.h", "solver/ck_synth.c",
         "solver/ck_synth.h", "tools/ad2.py", "tools/synthesize.py", "benchmarks/ad2/run.py",
         "benchmarks/ad2/reference.py", "benchmarks/ad2/matched.c", "benchmarks/ad2/adapter.c",
         "benchmarks/synthesis/design.py", "benchmarks/synthesis/compare.c",
         "benchmarks/synthesis/run_trial.py")


def hashes():
    return {s:digest((ROOT/s).read_bytes()) for s in FILES}


def compile_driver(folder):
    target = folder/"driver.so"
    subprocess.run(["cc",*ad2.FLAGS,"-I",str(ROOT/"solver"),"-I",str(folder),
                    str(HERE/"compare.c"),"-o",str(target),"-lm"],check=True)
    return target


def build(folder, source):
    if source:
        data = source.read_bytes()
    else:
        with urllib.request.urlopen(URL,timeout=30) as f:
            data = f.read()
    if digest(data)!=SHA:
        raise ValueError("wrong upstream bytes")
    (folder/SOURCE).write_bytes(data)
    return compile_driver(folder)


def load(path):
    lib = ct.CDLL(str(path))
    lib.synth_measure.argtypes = [ct.c_int,ct.c_int,ct.c_int,ct.POINTER(ad2.Config),
                                  ad2.PTR,ad2.PTR,ad2.PTR,ct.POINTER(synth.Info),
                                  ct.POINTER(ct.c_uint64)]
    lib.synth_measure.restype = ct.c_int
    return lib


def measure(lib, provider, repeat, reuse, q, other, out, faces, sweep):
    if (q.ndim!=3 or q.shape[0]!=q.shape[1] or q.shape!=other.shape or q.shape!=out.shape
            or len(faces)!=2 or any(a.shape!=q.shape[:2] for a in faces)
            or any(a.dtype!=np.float64 or not a.flags.c_contiguous or not a.flags.aligned
                   for a in (q,other,out,*faces))
            or any(np.shares_memory(a,out) for a in (q,other,*faces))):
        raise ValueError("invalid field storage")
    info, stamp = synth.Info(), (ct.c_uint64*6)()
    cfg = ad2.Config(len(q),q.shape[2],ref.D,ref.T,1e-11,*map(ad2.ptr,faces))
    args = (provider,repeat,reuse,ct.byref(cfg),ad2.ptr(q),ad2.ptr(other),ad2.ptr(out),
            ct.byref(info),stamp)
    out.fill(np.nan)
    if not reuse:
        np.bitwise_xor(sweep,1,out=sweep)
    synth.check(lib.synth_measure(*args))
    if not np.isfinite(out).all():
        raise ValueError("nonfinite result")
    return dict(synth.describe(info), ns=stamp[4]-stamp[3] if reuse else stamp[5]-stamp[0],
                setup_ns=stamp[1]-stamp[0], warm_ns=stamp[2]-stamp[1],
                reset_ns=stamp[3]-stamp[2], apply_ns=stamp[4]-stamp[3], disposal_ns=stamp[5]-stamp[4])


def fields(velocity, phase):
    vx,vy = velocity
    q = np.empty((ref.N,ref.N,32))
    target = np.empty_like(q)
    for j,(m,l) in enumerate(ref.MODES):
        z = ref.plane(ref.N,m,l)
        factor = np.exp(-ref.T*(ref.D*ref.TAU**2*(m*m+l*l)+1j*ref.TAU*(m*vx+l*vy)))
        for k,theta in enumerate(ref.PHASES+phase*np.pi/16):
            wave = z*np.exp(1j*theta)
            q[:,:,4*j+k] = .5+.5*wave.real
            target[:,:,4*j+k] = .5+.5*(wave*factor).real
    return q, target, tuple(np.full(q.shape[:2],x,dtype=np.float64) for x in velocity)


def validate(m, arm, case):
    path = "repeated" if arm.endswith("repeat") else "fourier"
    if not (m["executed"]==m["selected"]==path and m["steps"]==583 and m["dt"]==1/583
            and m["max_abs_divergence"]==0 and 0<=m["max_peclet"]<=2
            and -1e-11<=m["minimum"]<=m["maximum"]<=1+1e-11
            and 0<=m["error"]<=.01 and 0<=m["drift"]<=1e-11):
        raise ValueError(f"failed solve gate: {arm} {m}")
    keys = ("apply_ns","ns","setup_ns","reset_ns","warm_ns","disposal_ns")
    if not all(type(m[k]) is int and m[k]>=0 for k in keys) or min(m["apply_ns"],m["setup_ns"])<=0:
        raise ValueError("invalid clock")
    if case=="fresh":
        if m["warm_ns"] or m["reset_ns"] or m["ns"]!=m["setup_ns"]+m["apply_ns"]+m["disposal_ns"]:
            raise ValueError("fresh timing")
    elif m["ns"]!=m["apply_ns"] or m["warm_ns"]<=0:
        raise ValueError("reuse timing")


def execute(lib, plan, sweep):
    q,expected,faces = fields(plan["velocity"],plan["phase"])
    means = q.mean(axis=(0,1))
    other = np.roll(q,1,axis=2)
    out = np.empty_like(q)
    def inputs():
        return [digest(memoryview(a).cast("B")) for a in (q,other,*faces)]
    start = inputs()
    if start[0]==start[1] or not np.allclose(means,.5,atol=1e-13,rtol=0):
        raise ValueError("invalid inputs")
    data = {}
    for case,order in plan["order"].items():
        methods, outputs = {}, {}
        for arm in order:
            m = measure(lib,arm.startswith("lanyon"),arm.endswith("repeat"),case=="reused",
                        q,other,out,faces,sweep)
            if inputs()!=start:
                raise ValueError("modified input")
            m.update(minimum=float(out.min()),maximum=float(out.max()),
                     drift=float(np.max(abs(out.mean(axis=(0,1))-means)/means)),
                     error=float(np.max(abs(expected-out))))
            validate(m,arm,case)
            outputs[arm] = out.copy()
            methods[arm] = m
        gap = max(float(np.max(np.abs(outputs[a]-outputs[b])))
                  for a,b in itertools.combinations(ARMS,2))
        if not 0<=gap<=1e-10:
            raise ValueError("methods disagree")
        data[case] = dict(gap=gap,methods=methods)
    return dict(plan,inputs=start,data=data)


def worker(folder, process):
    lib = load(folder/"driver.so")
    sweep = np.ones(512*1024**2,dtype=np.uint8)
    plans = [p for p in schedule() if p["process"]==process]
    execute(lib,plans[0],sweep)
    records = []
    for i,plan in enumerate(plans):
        records.append(execute(lib,plan,sweep))
        print(process*4+i+1,"of 24",flush=True)
    (folder/f"{process}.json").write_text(json.dumps(records,allow_nan=False))


def run(source, path):
    if path.exists():
        raise ValueError("choose a new output filename")
    cpu = platform.processor()
    if sys.platform=="darwin":
        cpu = subprocess.check_output(["sysctl","-n","machdep.cpu.brand_string"],text=True).strip()
    meta = dict(cpu=cpu, os=platform.platform(), python=platform.python_version(),
                numpy=np.__version__, threads=1, flags=ad2.FLAGS, source=URL, sha256=SHA,
                seed=SEED, sweep_mib=512, hashes=hashes(),
                compiler=subprocess.check_output(["cc","--version"],text=True).splitlines()[0])
    with tempfile.TemporaryDirectory() as td:
        folder = Path(td)
        binary = build(folder,source)
        meta["binary_sha256"] = digest(binary.read_bytes())
        rows = []
        for process in range(6):
            subprocess.run([sys.executable,str(HERE/"run_trial.py"),"--worker",td,str(process)],check=True)
            rows.extend(json.loads((folder/f"{process}.json").read_text()))
        if meta["hashes"]!=hashes() or digest(binary.read_bytes())!=meta["binary_sha256"]:
            raise ValueError("source or binary changed during measurement")
    with path.open("x") as f:
        json.dump(dict(metadata=meta,rows=rows),f,indent=2,allow_nan=False)
        f.write("\n")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path)
    p.add_argument("--out",type=Path)
    p.add_argument("--worker",nargs=2,help=argparse.SUPPRESS)
    args = p.parse_args()
    if args.worker:
        worker(Path(args.worker[0]),int(args.worker[1]))
    elif args.out:
        run(args.source,args.out)
    else:
        p.error("provide --out")
