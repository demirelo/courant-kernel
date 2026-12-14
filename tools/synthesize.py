"""Synthesize a fixed-time AD2 plan and apply it to binary64 cell averages."""
import argparse
import ctypes as ct
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

if __package__:
    from . import ad2
else:
    import ad2

ROOT = ad2.ROOT
POLICIES = ("auto", "repeat", "fourier")
PATHS = ("not_run", "repeated", "fourier")


class Info(ct.Structure):
    _fields_ = [("ad2", ad2.Info), ("selected", ct.c_int), ("last_used", ct.c_int),
                ("threshold", ct.c_double), ("reason", ct.c_int), ("eligible", ct.c_int)]


def build(folder):
    target = Path(folder) / "synth.so"
    subprocess.run(["cc", *ad2.FLAGS, str(ROOT/"solver/ck_synth.c"), "-lm", "-o", str(target)],
                   check=True)
    return ct.CDLL(str(target))


def numeric(a):
    if np.asarray(a).dtype.kind not in "iuf":
        raise ValueError("expected real numeric data")
    return np.require(a, dtype=np.float64, requirements=["C","A"])


def check(code):
    if code:
        raise ValueError(ad2.ERRORS[code] if 0 < code < len(ad2.ERRORS) else "solver rejected input")

REASONS = ("power_selected", "forced_repeat", "unsupported_grid", "variable_faces",
           "variable_weights", "cost", "storage", "unsafe_spectrum", "unsafe_arithmetic")


def describe(info):
    return dict(steps=info.ad2.steps, dt=info.ad2.dt, max_peclet=info.ad2.max_peclet,
                max_abs_divergence=info.ad2.max_abs_divergence, eligible=bool(info.eligible),
                selected=PATHS[info.selected], executed=PATHS[info.last_used],
                reason=REASONS[info.reason], threshold_steps=info.threshold)


class Plan:
    """One grid, batch size, flow, final time and diffusion coefficient."""

    def __init__(self, lib, east, north, batch, diffusivity, final_time, policy="auto"):
        face_x, face_y = numeric(east), numeric(north)
        if (face_x.ndim != 2 or face_x.shape != face_y.shape or
                face_x.shape[0] != face_x.shape[1] or len(face_x) < 3):
            raise ValueError("expected square face arrays of size at least 3")
        if not isinstance(batch,int) or not 0 < batch <= sys.maxsize//(8*face_x.size):
            raise ValueError("invalid batch size")
        self.shape = (*face_x.shape,batch)
        self.lib = lib
        self.handle = ct.c_void_p()
        lib.ck_synth_plan_create.argtypes = [ct.POINTER(ad2.Config), ct.c_int,
                                             ct.POINTER(ct.c_void_p)]
        lib.ck_synth_plan_create.restype = ct.c_int
        lib.ck_synth_solve.argtypes = [ct.c_void_p,ad2.PTR,ad2.PTR]
        lib.ck_synth_solve.restype = ct.c_int
        lib.ck_synth_plan_info.argtypes = [ct.c_void_p]
        lib.ck_synth_plan_info.restype = Info
        lib.ck_synth_plan_destroy.argtypes = [ct.c_void_p]
        lib.ck_synth_plan_destroy.restype = None
        cfg = ad2.Config(len(face_x),batch,diffusivity,final_time,sys.float_info.max,
                         ad2.ptr(face_x),ad2.ptr(face_y))
        check(lib.ck_synth_plan_create(ct.byref(cfg),POLICIES.index(policy),ct.byref(self.handle)))

    def solve(self, initial):
        field = numeric(initial)
        if not self.handle or field.shape != self.shape:
            raise ValueError("closed plan or incompatible field dimensions")
        out = np.empty_like(field)
        check(self.lib.ck_synth_solve(self.handle,ad2.ptr(field),ad2.ptr(out)))
        return out, describe(self.lib.ck_synth_plan_info(self.handle))

    def close(self):
        if self.handle:
            self.lib.ck_synth_plan_destroy(self.handle)
            self.handle = ct.c_void_p()

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--demo",type=int,metavar="N")
    group.add_argument("--input",type=Path,help="NPZ containing initial, east and north")
    parser.add_argument("--time",type=float,default=1.0)
    parser.add_argument("--diffusivity",type=float,default=.002)
    parser.add_argument("--policy",choices=POLICIES,default="auto")
    parser.add_argument("--out",required=True,type=Path,help="new NumPy output file")
    args = parser.parse_args()
    try:
        if args.input:
            with np.load(args.input,allow_pickle=False) as data:
                initial,east,north = (data[k] for k in ("initial","east","north"))
        else:
            initial,east,north = ad2.demo(args.demo)
        initial = numeric(initial)
        if initial.ndim != 3:
            raise ValueError("expected [y,x,tracer] array")
        with tempfile.TemporaryDirectory() as folder, Plan(
                build(folder),east,north,initial.shape[2],args.diffusivity,args.time,args.policy) as p:
            out,report = p.solve(initial)
        delta = out.mean(axis=(0,1))-initial.mean(axis=(0,1))
        report.update(shape=out.shape, policy=args.policy, final_time=args.time,
                      diffusivity=args.diffusivity, minimum=float(out.min()), maximum=float(out.max()),
                      max_abs_mass_drift=float(np.abs(delta).max()),
                      evidence="Numerical output. Lean proves the exact centered operator identity.")
        message = json.dumps(report,indent=2,allow_nan=False)
        with args.out.open("xb") as f:
            np.save(f,out,allow_pickle=False)
        print(message)
    except (ValueError,TypeError,OSError,KeyError,subprocess.CalledProcessError) as exc:
        parser.error(str(exc))


if __name__=="__main__":
    main()
