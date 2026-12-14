"""Exercise the upstream paths, a third builder and variable-face fallbacks."""
import argparse
import tempfile
from pathlib import Path

import numpy as np

import run_trial as run


def verify(folder,source):
    lib = run.load(run.build(folder,source))
    altered = folder/"changed"
    altered.mkdir()
    text = (folder/run.SOURCE).read_bytes()
    token = b"diffusive_flux->diffusive_flux_f = (D * f_x);"
    if text.count(token)!=1:
        raise ValueError("unexpected upstream flux")
    (altered/run.SOURCE).write_bytes(text.replace(token,token.replace(b"D *",b"1.125 * D *")))
    perturbed = run.load(run.compile_driver(altered))
    rng = np.random.default_rng(514)
    n = 128
    q = rng.normal(size=(n,n,3))
    faces = tuple(np.full((n,n),x) for x in (.125,-.0625))

    def solve(driver,idx,repeat,reuse,field=q,vel=faces):
        a = np.empty_like(field)
        info = run.measure(driver,idx,repeat,reuse,field,np.roll(field,1,axis=2),
                           a,vel,np.ones(1,dtype=np.uint8))
        return a,info

    for reuse in (False,True):
        for idx in range(3):
            a,report = solve(lib,idx,True,reuse)
            b,fast = solve(lib,idx,False,reuse)
            if report["executed"]!="repeated" or fast["executed"]!="fourier":
                raise ValueError("wrong path")
            np.testing.assert_allclose(a,b,rtol=0,atol=1e-10*np.abs(q).max())
            for repeat,original in [(True,a),(False,b)]:
                changed,_ = solve(perturbed,idx,repeat,reuse)
                if idx==1:
                    if not np.max(abs(changed-original))>1e-6:
                        raise AssertionError("Lanyon builder ignored its input")
                else:
                    np.testing.assert_array_equal(changed,original)
            if idx==2:
                expected = q.copy()
                for _ in range(report["steps"]):
                    expected = (.5*expected+.25*np.roll(expected,-1,1)+.125*np.roll(expected,1,1)
                                +.09375*np.roll(expected,-1,0)+.03125*np.roll(expected,1,0))
                np.testing.assert_allclose(expected,b,rtol=0,atol=1e-10*np.abs(q).max())
    print("All three coefficient builders passed. Only the upstream results changed.")
    for shear in (False,True):
        q0 = run.ref.tracers([run.ref.plane(256,*mode) for mode in run.ref.MODES])
        faces0 = run.ref.faces(256,shear)
        for idx in (0,1):
            base,_ = solve(lib,idx,True,False,q0,faces0)
            auto,info = solve(lib,idx,False,True,q0,faces0)
            if info["reason"]!="variable_faces" or info["executed"]!="repeated":
                raise ValueError("missed variable-flow fallback")
            np.testing.assert_array_equal(base,auto)
        print("Shear" if shear else "Vortex","matched forced repetition exactly for both sources.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path)
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        verify(Path(tmp),args.source)
