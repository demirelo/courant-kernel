"""Paired comparison with the same plan lifetime, memory conditioning and update."""
import argparse
import ctypes as ct
import json
import platform
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path

import numpy as np

from run import HERE, ROOT, SOURCE, SHA, URL, ad2, digest, ref

NAMES = ("ck", "lanyon")
CASES = ("fresh", "reused")
SEED = 822073
MIB = 512
FILES = ("solver/ck_ad2.c", "solver/ck_ad2.h", "tools/ad2.py",
         "benchmarks/ad2/adapter.c", "benchmarks/ad2/matched.c",
         "benchmarks/ad2/run.py", "benchmarks/ad2/reference.py",
         "benchmarks/ad2/trial.py", "benchmarks/ad2/MATCHED.md")


def hashes():
    return {p: digest((ROOT/p).read_bytes()) for p in FILES}


def schedule():
    rng = np.random.default_rng(SEED)
    indices = rng.permutation(50).tolist()
    for block in range(10):
        orders = [rng.permutation([(i + block) % 2 for i in range(5)]).tolist()
                  for _ in range(3)]
        for j in range(5):
            index = indices[5*block+j]
            yield dict(process=block//2, index=index, shift=[37*index % 256, 73*index % 256],
                       cases=list(CASES)[::1-2*orders[0][j]],
                       first={k: NAMES[orders[i+1][j]] for i,k in enumerate(CASES)})


def build(folder, source):
    if source:
        data = source.read_bytes()
    else:
        with urllib.request.urlopen(URL, timeout=30) as stream:
            data = stream.read()
    if digest(data) != SHA:
        raise ValueError("upstream digest mismatch")
    (folder/SOURCE).write_bytes(data)
    start = time.monotonic()
    subprocess.run(["cc", *ad2.FLAGS, "-I", str(ROOT/"solver"), "-I", str(folder),
                    str(HERE/"matched.c"), "-o", str(folder/"trial.so"), "-lm"], check=True)
    return time.monotonic()-start


def load(path):
    lib = ct.CDLL(str(path))
    lib.matched_solve.argtypes = [ct.c_int, ct.c_int, ct.POINTER(ad2.Config),
                                  ad2.PTR, ad2.PTR, ad2.PTR, ct.POINTER(ad2.Info),
                                  ct.POINTER(ct.c_uint64)]
    lib.matched_solve.restype = ct.c_int
    return lib


def apply(lib, method, case, q, other, out, faces, d, t, sweep):
    if (q.ndim != 3 or q.shape[0] != q.shape[1] or q.shape != other.shape
            or q.shape != out.shape or len(faces) != 2 or not out.flags.writeable
            or any(a.shape != q.shape[:2] for a in faces)
            or any(a.dtype != np.float64 or not a.flags.c_contiguous or not a.flags.aligned
                   for a in (q, other, out, *faces))
            or any(np.shares_memory(a, out) for a in (q, other, *faces))):
        raise ValueError("expected separate contiguous binary64 arrays")
    cfg = ad2.Config(len(q), q.shape[2], d, t, 1e-11, *map(ad2.ptr, faces))
    info, stamp = ad2.Info(), (ct.c_uint64*4)()
    out.fill(np.nan)
    if case == "fresh":
        # A full read/modify/write sweep before either method. No privileged first run.
        np.bitwise_xor(sweep, 1, out=sweep)
    status = lib.matched_solve(NAMES.index(method), CASES.index(case), ct.byref(cfg),
                               ad2.ptr(q), ad2.ptr(other), ad2.ptr(out), ct.byref(info), stamp)
    if status or not np.isfinite(out).all():
        raise ValueError(f"failed {method} {case}: {status}")
    return dict(ns=stamp[3]-stamp[0] if case == "fresh" else stamp[2]-stamp[1],
                setup_ns=stamp[1]-stamp[0] if case == "fresh" else None,
                apply_ns=stamp[2]-stamp[1],
                disposal_ns=stamp[3]-stamp[2] if case == "fresh" else None,
                **{key: getattr(info, key) for key, _ in info._fields_})


def assess(out, target, initial_means):
    return dict(minimum=float(out.min()), maximum=float(out.max()),
                error=float(np.max(np.abs(out-target))),
                drift=float(np.max(np.abs((out.mean(axis=(0,1))-initial_means)/initial_means))))


def check_metrics(m):
    if not (m["steps"] == 583 and m["dt"] == 1/583 and 0 <= m["max_peclet"] <= 2
            and 0 <= m["max_abs_divergence"] <= 1e-11
            and 0 <= m["minimum"] <= m["maximum"] <= 1+1e-11
            and 0 <= m["error"] and m["error"]+1e-4 <= .01 and 0 <= m["drift"] <= 1e-11):
        raise ValueError(f"accuracy or admissibility failure: {m}")


def fingerprint(arrays):
    return [digest(memoryview(a).cast("B")) for a in arrays]


def worker(folder, process):
    lib = load(folder/"trial.so")
    q = ref.tracers([ref.plane(ref.N,*m) for m in ref.MODES])
    other = np.roll(q, 1, axis=2)
    out = np.empty_like(q)
    sweep = np.zeros(MIB*1024**2, dtype=np.uint8)
    sweep.fill(1)
    means = q.mean(axis=(0,1))
    if not np.allclose(means, .5, atol=1e-13, rtol=0) or np.array_equal(q, other):
        raise ValueError("invalid tracer set")
    basis = np.load(folder/"vortex.npy", allow_pickle=False)

    def measure(plan, modes):
        shear = plan["index"] is None
        faces = ref.faces(ref.N, shear, plan["shift"])
        target = ref.tracers(modes, plan["shift"])
        arrays = [q, other, *faces]
        initial = fingerprint(arrays)
        result = dict(plan, inputs=initial, measurements={})
        for case in plan["cases"]:
            first = plan["first"][case]
            pair = {}
            for name in (first, NAMES[1-NAMES.index(first)]):
                m = apply(lib, name, case, q, other, out, faces, ref.D, ref.T, sweep)
                if fingerprint(arrays) != initial:
                    raise ValueError("input changed during solve")
                m.update(assess(out, target, means))
                check_metrics(m)
                pair[name] = m
                if name == first:
                    previous = out.copy()
                else:
                    gap = float(np.max(np.abs(out-previous)))
                    if not 0 <= gap <= 1e-10:
                        raise ValueError("methods disagree")
            result["measurements"][case] = dict(pair=pair, gap=gap)
        return result

    plans = [p for p in schedule() if p["process"] == process]
    measure(plans[0], basis)
    records = []
    for n, plan in enumerate(plans):
        records.append(measure(plan, basis))
        print(process*10+n+1, "of 50", flush=True)
    if process == 4:
        plan = dict(process=4, index=None, shift=[0,0], cases=list(CASES),
                    first=dict(fresh="ck", reused="lanyon"))
        records.append(measure(plan, np.load(folder/"shear.npy", allow_pickle=False)))
    (folder/f"{process}.json").write_text(json.dumps(records, allow_nan=False))


def run(source, output):
    if output.exists():
        raise ValueError("choose a new output")
    cpu = platform.processor()
    if sys.platform == "darwin":
        cpu = subprocess.check_output(["sysctl","-n","machdep.cpu.brand_string"], text=True).strip()
    meta = dict(cpu=cpu, os=platform.platform(), python=platform.python_version(),
                numpy=np.__version__, flags=ad2.FLAGS, seed=SEED, sweep_mib=MIB, threads=1,
                source=URL, upstream_sha256=SHA, hashes=hashes(),
                compiler=subprocess.check_output(["cc","--version"],text=True).splitlines()[0])
    with tempfile.TemporaryDirectory() as td:
        folder = Path(td)
        meta["compile_seconds"] = build(folder, source)
        meta["binary_sha256"] = digest((folder/"trial.so").read_bytes())
        for shear, kind in enumerate(("vortex", "shear")):
            basis, changes = ref.refined(bool(shear))
            np.save(folder/(kind+".npy"), basis, allow_pickle=False)
            meta[kind+"_change"] = max(changes)
        rows = []
        for process in range(5):
            subprocess.run([sys.executable, str(HERE/"trial.py"), "--worker", td, str(process)], check=True)
            rows.extend(json.loads((folder/f"{process}.json").read_text()))
        if meta["hashes"] != hashes() or meta["binary_sha256"] != digest((folder/"trial.so").read_bytes()):
            raise RuntimeError("benchmark changed during timing")
    with output.open("x") as f:
        json.dump(dict(metadata=meta, shear=rows.pop(), batches=rows), f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--worker", nargs=2, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        worker(Path(args.worker[0]), int(args.worker[1]))
    elif args.out:
        run(args.source, args.out)
    else:
        parser.error("--out required")
