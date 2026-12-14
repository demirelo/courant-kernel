"""Exercise actual upstream calls, both plan lifetimes and error convergence."""
import subprocess
import tempfile
from pathlib import Path

import numpy as np

import trial
from run import HERE, ROOT, SOURCE, ad2, ref


def all_methods(lib, q, faces, d, t):
    other = np.ascontiguousarray(np.roll(q, 1, axis=2))
    out = np.empty_like(q)
    outputs = {}
    for mode in range(7):
        outputs[mode], _ = ad2.solve(lib, q, *faces, d, t, mode=mode)
    for method in trial.NAMES:
        for case in trial.CASES:
            trial.apply(lib, method, case, q, other, out, faces, d, t, np.zeros(1, np.uint8))
            outputs[method, case] = out.copy()
    return outputs


def sensitivity(folder, lib):
    # Change only the normal x diffusive flux in a temporary, previously
    # digest-checked source. Never use this test library for timings.
    copy = folder/"sensitivity"
    copy.mkdir()
    original = (folder/SOURCE).read_bytes()
    diff = b"diffusive_flux->diffusive_flux_f = (D * f_x);"
    altered = original.replace(diff, diff.replace(b"D *", b"1.25 * D *"))
    if altered == original:
        raise AssertionError("expected upstream assignment absent")
    (copy/SOURCE).write_bytes(altered)
    subprocess.run(["cc", *ad2.FLAGS, "-I", str(ROOT/"solver"), "-I", str(copy),
                    str(HERE/"matched.c"), "-o", str(copy/"test.so"), "-lm"], check=True)
    changed = trial.load(copy/"test.so")
    q = np.random.default_rng(88).normal(size=(17,17,32))
    args = q, ref.faces(17), .05, .001
    before, after = all_methods(lib,*args), all_methods(changed,*args)
    for key in before:
        upstream = key in (1,4,5) or isinstance(key,tuple) and key[0] == "lanyon"
        if upstream:
            if not np.max(abs(before[key]-after[key])) > 1e-6:
                raise AssertionError(f"{key} ignored the upstream perturbation")
        else:
            np.testing.assert_array_equal(before[key], after[key])


def trace_calls(folder):
    # Use a separate executable. The benchmark library never includes hooks.
    text = (HERE/"matched.c").read_text()
    marker = "int matched_solve("
    if text.count(marker) != 1:
        raise ValueError("could not instrument the matched entry point")
    test = folder/"traced.c"
    test.write_text(text.replace(marker, '#include "trace_test.c"\n' + marker))
    subprocess.run(["cc","-std=c11","-O1","-g","-fsanitize=address,undefined",
                    "-fno-sanitize-recover=all","-ffp-contract=off","-fno-fast-math",
                    "-I",str(HERE),"-I",str(ROOT/"solver"),"-I",str(folder),
                    str(test),"-o",str(folder/"traced"),"-lm"],check=True)
    subprocess.run([str(folder/"traced")],check=True)


def integration(folder):
    lib = trial.load(folder/"trial.so")
    trace_calls(folder)
    sensitivity(folder, lib)
    rng = np.random.default_rng(314)
    for n in (15, 16, 33):
        q = rng.normal(size=(n,n,5))
        faces = ref.faces(n, shift=(1,3))
        d, t = .05, .075
        expected = q.copy()
        steps = int(np.ceil(4*d*t*n*n/.9))
        for _ in range(steps):
            change = np.zeros_like(q)
            for axis, a in zip((1,0),faces):
                r = np.roll(expected,-1,axis)
                flux = a[...,None]*(expected+r)/2 - (d*n)*(r-expected)
                change += flux - np.roll(flux,1,axis)
            expected -= (t*n/steps)*change
        for key, out in all_methods(lib,q,faces,d,t).items():
            if key != 5:
                np.testing.assert_allclose(out,expected,rtol=0,atol=3e-14,err_msg=str(key))
        bad = [a.copy() for a in faces]
        bad[0][1,2] += .001
        for name in trial.NAMES:
            try:
                trial.apply(lib,name,"fresh",q,q.copy(),np.empty_like(q),bad,d,t,np.zeros(1,np.uint8))
            except ValueError as e:
                if not str(e).endswith(": 3"):
                    raise
            else:
                raise AssertionError("accepted inconsistent velocity")
    print("Upstream sensitivity, rejection and multistep comparisons passed.")


def convergence(lib):
    # One independently evolved complex mode covers two real initial conditions.
    errors = []
    for n in (64,128,256):
        basis = ref.plane(n, 2, 1)
        q = np.stack([basis.real,basis.imag],axis=2)
        target = ref.evolve(2,1,28,600,False,n=n)
        out, _ = ad2.solve(lib,q,*ref.faces(n),ref.D,ref.T)
        errors.append(float(np.max(abs(out[:,:,0]+1j*out[:,:,1]-target))))
    ratios = np.array(errors[:-1])/errors[1:]
    if not np.all((ratios>3.5)&(ratios<4.5)):
        raise AssertionError(f"vortex convergence: {errors}")
    print("Vortex max errors at 64, 128 and 256 cells per axis", errors)
