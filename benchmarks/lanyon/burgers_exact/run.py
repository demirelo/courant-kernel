"""Exercise the Burgers proof coefficients on an exhaustive finite alphabet."""
import argparse
from collections import Counter
import ctypes as ct
from fractions import Fraction as Q
import hashlib
from itertools import product
import json
from pathlib import Path
import runpy
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
BASE = HERE.parent / "burgers"
BENCH = runpy.run_path(str(BASE / "run.py"))
SCALE = Q(1, 4)
TOL = Q(1, 10**12)
VALUES = [Q(i, 2) for i in range(-2, 3)]
NATIVE_SOURCES = [ROOT / "solver/burgers.c", BASE / "adapter.c", BASE / "timing.c"]


def check(condition, detail):
    if not condition:
        raise ValueError(detail)


def differences(q, periodic):
    return [v - u for u, v in zip(q, q[1:])] + [q[0] - q[-1] if periodic else Q(0)]


def variation(q, periodic):
    return sum(map(abs, differences(q, periodic)))


def limited(a, b):
    return min((a, b), key=abs) if a * b > 0 else Q(0)


def flux(x):
    return x * x / 2


def stage(q, periodic, counts):
    delta = differences(q, periodic)
    slope = [limited(delta[i-1], d) for i, d in enumerate(delta)]
    left = [u - s / 2 for u, s in zip(q, slope)]
    right = [u + s / 2 for u, s in zip(q, slope)]
    cf, df, faces = [], [], []
    for i, d in enumerate(delta):
        j = (i + 1) % len(q)
        if not periodic and j == 0:
            cf.append(Q(0))
            df.append(Q(0))
            faces.append(flux(q[-1]))
            continue
        a, b = (slope[i] / d, slope[j] / d) if d else (Q(0), Q(0))
        check(0 <= a <= 1 and 0 <= b <= 1, "invalid slope ratio")
        h = 1 - (a + b) / 2
        l, r = right[i], left[j]
        check(h * d == r - l, "trace difference")
        alpha, z = max(abs(l), abs(r)), (l + r) / 2
        check(abs(z) <= alpha <= 1, "local speed")
        counts["zero_speed_faces" if not alpha else "moving_faces"] += 1
        counts["nonzero_slope_cells"] += int(bool(slope[i]))
        c = (alpha - z) * h / 2 + max(-q[i], 0) * a
        f = (alpha + z) * h / 2 + max(q[j], 0) * b
        check(min(c, f) >= 0 and c + f <= 2, "face coefficient bound")
        cf.append(c)
        df.append(f)
        faces.append((flux(l) + flux(r) - alpha * (r - l)) / 2)
    net = Q(0) if periodic else flux(q[0]) - flux(q[-1])
    out = []
    for i, u in enumerate(q):
        check(cf[i] + df[i-1] <= 3, "row coefficient bound")
        updated = u + SCALE * (cf[i] * delta[i] - df[i-1] * delta[i-1])
        inflow = flux(q[0]) if i == 0 and not periodic else faces[i-1]
        check(updated == u - SCALE * (faces[i] - inflow), "conservative and incremental forms disagree")
        out.append(updated)
    check(sum(out) == sum(q) + SCALE * net, "Euler balance")
    check(min(q) <= min(out) <= max(out) <= max(q), "Euler range")
    check(variation(out, periodic) <= variation(q, periodic), "Euler variation")
    return out, net


def reference(q, periodic, counts, dx):
    first, a = stage(q, periodic, counts)
    second, b = stage(first, periodic, counts)
    final = [(x + y) / 2 for x, y in zip(q, second)]
    transfer = dx * SCALE * (a + b) / 2
    check(dx * (sum(final) - sum(q)) == transfer, "SSPRK2 mass")
    check(variation(final, periodic) <= variation(q, periodic), "SSPRK2 variation")
    check(min(q) <= min(final) <= max(final) <= max(q), "SSPRK2 range")
    if not periodic:
        counts["inflow" if transfer > 0 else "outflow" if transfer < 0 else "balanced"] += 1
        counts["unequal_stage_transfers"] += int(a != b)
    return final, transfer


def compare(observed, expected):
    gap = max(abs(Q(v) - w) for v, w in zip(observed, expected, strict=True))
    check(gap <= TOL, ("absolute error", gap))
    return gap


def negative_controls(observed, expected):
    for i in (0, -1):
        changed = observed.copy()
        changed[i] = Q(changed[i]) + 2 * TOL
        try:
            compare(changed, expected)
        except ValueError:
            continue
        raise AssertionError("accepted a corrupted field or transfer")


def compile_both(folder, source, cc):
    data = source.read_bytes()
    check(source.name == BENCH["SOURCE"] and hashlib.sha256(data).hexdigest() == BENCH["SOURCE_SHA"],
          "wrong public source")
    check(hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest() == BENCH["BLOB_SHA"],
          "wrong public blob")
    shared = BENCH["SHARED"]
    lib = shared["compile_library"](folder, source.parent, [cc], "burgers_exact", NATIVE_SOURCES,
                                    {source.name: BENCH["SOURCE_SHA"]})
    shared["setup"](lib, "ck_burgers", BENCH["Config"])
    lib.ck_burgers_boundary_mass.argtypes = [ct.c_void_p]
    lib.ck_burgers_boundary_mass.restype = ct.c_double
    return lib


def sweep(lib, n, periodic, dx, steps):
    cfg = BENCH["Config"](n, float(n * dx), 1., float(SCALE * dx * steps), .3, int(periodic))
    plans = []
    counts = Counter()
    largest = [Q(0), Q(0)]
    exact = [0, 0]
    try:
        for method in (0, 1):
            plan = BENCH["SHARED"]["plan_create"](lib, method, cfg)
            plans.append(plan)
            info = lib.ck_burgers_plan_info(plan)
            check(info.dx == dx and info.steps == steps and info.dt == SCALE * dx, "wrong schedule")
        for q in product(VALUES, repeat=n):
            state, total = q, Q(0)
            for _ in range(steps):
                state, transfer = reference(state, periodic, counts, dx)
                total += transfer
            check(dx * (sum(state) - sum(q)) == total, "cumulative mass")
            expected = state + [total]
            counts["inputs"] += 1
            for method, plan in enumerate(plans):
                field = (ct.c_double * n)(*q)
                check(lib.ck_burgers_solve(plan, field, field) == 0, "native solve failed")
                observed = list(field) + [lib.ck_burgers_boundary_mass(plan)]
                gap = compare(observed, expected)
                if counts["inputs"] == 1:
                    negative_controls(observed, expected)
                    counts["rejected_controls"] += 2
                exact[method] += int(gap == 0)
                largest[method] = max(largest[method], gap)
    finally:
        for plan in plans:
            lib.ck_burgers_plan_destroy(plan)
    check(counts["inputs"] == 5**n and counts["zero_speed_faces"] and counts["nonzero_slope_cells"],
          "insufficient coverage")
    if not periodic:
        check(min(counts[k] for k in ("inflow", "outflow", "unequal_stage_transfers")) > 0, "uninformative boundary")
    return {"n": n, "periodic": periodic, "steps": steps, "dx": dx, "dt": str(SCALE * dx), **counts,
            "ck_exact_inputs": exact[0], "public_adapter_exact_inputs": exact[1],
            "ck_max_error": float(largest[0]),
            "public_adapter_max_error": float(largest[1])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=ROOT / ".lake/public-pde")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--cc", default="clang")
    args = parser.parse_args()
    check(not args.out.exists(), "choose a new result path")
    source = args.cache / "BurgersEquation" / BENCH["PIN"] / "implementations" / BENCH["SOURCE"]
    files = [*NATIVE_SOURCES, *(ROOT / "solver" / f"burgers{s}.h" for s in ("", "_internal", "_spatial")),
             Path(__file__).resolve(), *(HERE.parent / module / "run.py" for module in ("burgers", "wave1", "fv"))]
    def hashes():
        return {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest() for path in files}
    report = {"public_sha256": BENCH["SOURCE_SHA"], "revision": BENCH["PIN"], "sources": hashes(),
              "compiler": subprocess.check_output([args.cc, "--version"], text=True).splitlines()[0],
              "flags": BENCH["SHARED"]["FLAGS"], "alphabet": [str(x) for x in VALUES],
              "scale": str(SCALE), "common_abs_tol": str(TOL)}
    with TemporaryDirectory() as folder:
        lib = compile_both(Path(folder), source, args.cc)
        report["cases"] = [sweep(lib, n, periodic, dx, steps)
                           for dx, steps in ((1, 1), (2, 2))
                           for n in (3, 4, 5) for periodic in (True, False)]
    check(report["sources"] == hashes(), "source changed")
    with args.out.open("x") as f:
        json.dump(report, f, allow_nan=False, indent=2)
        f.write("\n")
    print(sum(r["inputs"] for r in report["cases"]), "solves per method checked")


if __name__ == "__main__":
    main()
