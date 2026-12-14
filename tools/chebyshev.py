"""Apply an opt-in polynomial solver to a batch of periodic AD2 fields."""
import argparse
import ctypes as ct
from fractions import Fraction
import json
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np

if __package__:
    from . import ad2, verify_krylov
else:
    import ad2
    import verify_krylov


class Options(ct.Structure):
    _fields_ = [("tolerance",ct.c_double),("degree",ct.c_size_t)]


class Info(ct.Structure):
    _fields_ = [("ad2",ad2.Info),("rho",ct.c_double),("delta",ct.c_double),
                ("escape",ct.c_double),("estimate",ct.c_double),("degree",ct.c_size_t),
                ("accepted",ct.c_size_t),("fallback",ct.c_size_t)]


class Trace(ct.Structure):
    _fields_ = [("estimate",ct.c_double),("mean",ct.c_double),("boundary_norm",ct.c_double),
                ("ceiling",ct.c_double),("degree",ct.c_size_t),
                ("backend",ct.c_int),("reason",ct.c_int)]


def build(directory):
    dest = Path(directory).resolve()/"chebyshev.so"
    subprocess.run(["cc",*ad2.FLAGS,str(Path(__file__).with_name("chebyshev_bridge.c")),
                    "-lm","-o",str(dest)],check=True)
    lib = ct.CDLL(str(dest))
    ptr = ct.c_void_p
    lib.ck_cheb_plan_create.argtypes = [ct.POINTER(ad2.Config),ct.POINTER(Options),ct.POINTER(ptr)]
    lib.ck_cheb_solve.argtypes = [ptr,ad2.PTR,ad2.PTR]
    lib.ck_cheb_plan_info.argtypes = [ptr]
    lib.ck_cheb_plan_info.restype = Info
    lib.ck_cheb_plan_tracer_info.argtypes = [ptr,ct.c_size_t]
    lib.ck_cheb_plan_tracer_info.restype = Trace
    lib.ck_export_rows.argtypes = [ptr,ad2.PTR]
    lib.ck_export_rows.restype = None
    lib.ck_cheb_plan_destroy.argtypes = [ptr]
    lib.ck_cheb_plan_destroy.restype = None
    return lib


def solve(lib,initial,east,north,diffusivity,time,*,degree=56,tolerance=".001",
          divergence_tol=1e-11,verify=False):
    """Return a binary64 field and diagnostics. Exact replay is optional."""
    if type(degree) is not int or not 1<=degree<=64:
        raise ValueError("degree must be an integer in 1..64")
    tol = Fraction(tolerance)
    if tol<0 or not math.isfinite(float(tol)):
        raise ValueError("expected a nonnegative finite tolerance")
    if any(np.asarray(v).dtype!=np.float64 for v in (initial,east,north)):
        raise ValueError("expected binary64 arrays")
    q,x,y = (np.require(v,requirements=["C","A"]) for v in (initial,east,north))
    if (q.ndim!=3 or q.shape[0]!=q.shape[1] or len(q)<3 or not q.shape[2]
            or q.shape[:2]!=x.shape or x.shape!=y.shape):
        raise ValueError("expected initial [N,N,batch], east and north [N,N]")
    cfg = ad2.Config(len(q),q.shape[2],diffusivity,time,divergence_tol,ad2.ptr(x),ad2.ptr(y))
    opt = Options(float(tol),degree)
    p = ct.c_void_p()
    err = lib.ck_cheb_plan_create(ct.byref(cfg),ct.byref(opt),ct.byref(p))
    if err:
        raise ValueError(ad2.ERRORS[err])
    try:
        result = np.empty_like(q)
        err = lib.ck_cheb_solve(p,ad2.ptr(q),ad2.ptr(result))
        if err:
            raise ValueError(ad2.ERRORS[err])
        stats = lib.ck_cheb_plan_info(p)
        if verify:
            rows = np.empty((*x.shape,5))
            lib.ck_export_rows(p,ad2.ptr(rows))
        traces = []
        for j in range(q.shape[2]):
            t = lib.ck_cheb_plan_tracer_info(p,j)
            item = dict(method=("unused","chebyshev","repeated")[t.backend],
                        reason=("accepted","horizon","nonfinite","growth","tolerance")[t.reason],
                        degree=t.degree,estimate=t.estimate if t.backend==1 else None)
            if verify:
                bound = verify_krylov.check(rows,q[:,:,j],result[:,:,j],stats.ad2.steps,tol)
                item["exact_discrete_bound"] = str(bound)
            traces.append(item)
        return result,dict(steps=stats.ad2.steps,dt=stats.ad2.dt,
                           divergence=stats.ad2.max_abs_divergence,degree=degree,
                           absolute_tolerance=str(tol),tracers=traces,
                           grid="periodic unit square",dx=1/len(q),
                           final_time=time,diffusivity=diffusivity,
                           divergence_tolerance=divergence_tol,
                           estimate_scope="numerical diagnostic for the discrete operator",
                           verified_against_stored_rows=bool(verify))
    finally:
        lib.ck_cheb_plan_destroy(p)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--input",type=Path)
    source.add_argument("--demo",action="store_true")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--diffusivity",type=float,default=.002)
    p.add_argument("--time",type=float,default=1.)
    p.add_argument("--degree",type=int,default=56)
    p.add_argument("--tolerance",default=".001")
    p.add_argument("--verify",action="store_true",help="require exact replay before writing")
    args = p.parse_args()
    try:
        if args.demo:
            n = 128
            y,x = np.mgrid[:n,:n]
            x,y = (x+.5)/n,(y+.5)/n
            east = np.sin(2*np.pi*y)/(2*np.pi)
            north = np.zeros_like(east)
            initial = (.5+.5*np.sinc(2/n)*np.sinc(1/n)*np.cos(2*np.pi*(2*x+y)))[:,:,None]
        else:
            with np.load(args.input,allow_pickle=False) as data:
                initial,east,north = (data[k] for k in ("initial","east","north"))
        with tempfile.TemporaryDirectory() as folder:
            field,report = solve(build(folder),initial,east,north,args.diffusivity,args.time,
                                 degree=args.degree,tolerance=args.tolerance,verify=args.verify)
        message = json.dumps(report,allow_nan=False,indent=2)
        with args.out.open("xb") as f:
            np.save(f,field,allow_pickle=False)
        print(message)
    except (ValueError,KeyError,OSError,OverflowError,ZeroDivisionError,subprocess.CalledProcessError) as e:
        p.error(str(e))
