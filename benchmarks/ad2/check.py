"""Integration tests with the pinned upstream source."""
import argparse
import tempfile
from pathlib import Path

import numpy as np
from run import ad2, ref
import trial
import integration


def limited_oracle(q, east, north, d, dt):
    n = len(q)
    change = np.zeros_like(q)
    for axis, a in [(1, east), (0, north)]:
        left = q - np.roll(q, 1, axis)
        right = np.roll(q, -1, axis) - q
        slope = np.where(left*right > 0, np.sign(left)*np.minimum(abs(left), abs(right)), 0)
        advected = np.where(a[...,None] >= 0, q + slope/2, np.roll(q - slope/2, -1, axis))
        flux = a[...,None]*advected - d*n*right
        change += flux - np.roll(flux, 1, axis)
    return q - n*dt*change


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path)
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as td:
        folder = Path(td)
        trial.build(folder, args.source)
        lib = trial.load(folder/"trial.so")
        integration.integration(folder)
        integration.convergence(lib)
        rng = np.random.default_rng(137)
        for n in (5, 8, 17):
            q = rng.normal(size=(n,n,7))
            for faces in [ref.faces(n), ref.faces(n, True),
                          (np.full((n,n),-0.2), np.full((n,n),.25))]:
                d, dt = .05, .001
                base, info = ad2.solve(lib,q,*faces,d,dt)
                if info["steps"] != 1:
                    raise RuntimeError("expected exactly one step")
                for mode in range(7):
                    out,_ = ad2.solve(lib,q,*faces,d,dt,mode=mode)
                    target = limited_oracle(q,*faces,d,dt) if mode==5 else base
                    np.testing.assert_allclose(out,target,rtol=0,atol=3e-15)
        # Independent side example. No equal-work ratio across different schemes.
        n, d, t = 128, .002, 1.0
        mode = ref.plane(n, 2, -1)
        q = (.5 + .5*mode.real)[:,:,None]
        east, north = np.full((n,n),.125), np.full((n,n),-.0625)
        exact = .5 + .5*(mode*np.exp(-ref.TAU**2*d*5*t - 1j*ref.TAU*(.25+.0625)*t)).real
        # Reproduce the unstable control with an independent oracle only.
        # The upstream library does not choose the time step.
        bad = q
        for _ in range(146):
            bad = limited_oracle(bad,east,north,d,t/146)
        if not (bad.min()<0 and np.max(abs(bad[:,:,0]-exact))>.01):
            raise RuntimeError("expected the centered schedule to fail for minmod")
        print("negative control",146, "min",bad.min())
        for method in (0, 1, 5):
            out,info = ad2.solve(lib,q,east,north,d,t,mode=method)
            if info["steps"] != (253 if method == 5 else 146):
                raise RuntimeError("unexpected manufactured solution step count")
            err = np.max(abs(out[:,:,0]-exact))
            print(["ck","lanyon_flux","limited"][min(2,method)], info["steps"],
                  "error", err, "min", out.min())
            if not (err < .01 and out.min() >= 0 and abs(out.mean() - .5) < 1e-12):
                raise RuntimeError("manufactured solution check failed")


if __name__ == "__main__":
    main()
