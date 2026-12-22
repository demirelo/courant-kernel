"""Check byte parity and time the AD3 NumPy reference against its np.roll original."""

import argparse
import json
from statistics import median
from time import perf_counter_ns

import numpy as np

if __package__:
    from . import ad3
else:
    import ad3

MAX_REPEATS = 25
ISO = (0.006, 0.0, 0.0, 0.0, 0.006, 0.0, 0.0, 0.0, 0.006)


def roll_reference(initial, cfg):
    """Keep the original np.roll implementation as the parity oracle."""
    axes = (2, 1, 0)
    n = cfg.n
    D = np.array(cfg.D).reshape(3, 3)

    def rhs(u):
        delta = np.zeros_like(u)
        for i, axis in enumerate(axes):
            plus, minus = np.roll(u, -1, axis), np.roll(u, 1, axis)
            delta += (cfg.dt * D[i, i] * n * n) * ((plus - u) + (minus - u))
            delta -= (cfg.dt * cfg.a[i] * n / 2) * (plus - minus)
            for j in range(i + 1, 3):
                weight = cfg.dt * (D[i, j] + D[j, i]) * n * n / 4
                if weight:
                    difference = plus - minus
                    delta += weight * (np.roll(difference, -1, axes[j]) - np.roll(difference, 1, axes[j]))
        return delta

    u = initial.copy()
    with np.errstate(over="raise", invalid="raise"):
        for _ in range(cfg.steps):
            first = u + rhs(u)
            second = 0.75 * u + 0.25 * (first + rhs(first))
            u = u / 3 + (2 / 3) * (second + rhs(second))
    return u


def fixtures():
    rng = np.random.default_rng(90210)
    for n in (4, 5, 8, 17):
        noise = rng.standard_normal((n, n, n))
        noise[::2, ::3] = -0.0
        yield f"demo-{n}", ad3.demo(n)
        yield f"noise-{n}", noise
        yield f"fortran-big-endian-{n}", np.asfortranarray(noise.astype(">f8"))


def check(label, field, cfg):
    """Require identical result bytes and an untouched input."""
    before = field.tobytes()
    expected, actual = roll_reference(field, cfg), ad3.numpy_reference(field, cfg)
    if (expected.dtype, expected.shape, expected.tobytes()) != (actual.dtype, actual.shape, actual.tobytes()):
        raise SystemExit(f"parity failed for {label}")
    if field.tobytes() != before:
        raise SystemExit(f"input changed for {label}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=32, help="cells per side, 4 to 256")
    parser.add_argument("--steps", type=int, default=8, help=f"n**3 * steps may not exceed {ad3.MAX_VERIFY_WORK}")
    parser.add_argument("--repeats", type=int, default=8, help=f"timed pairs, 1 to {MAX_REPEATS}")
    args = parser.parse_args()
    if not 4 <= args.n <= 256:
        parser.error("use 4 to 256 cells per side")
    if args.steps < 1 or args.steps * args.n**3 > ad3.MAX_VERIFY_WORK:
        parser.error(f"use at least 1 step and at most {ad3.MAX_VERIFY_WORK} cell steps")
    if not 1 <= args.repeats <= MAX_REPEATS:
        parser.error(f"use 1 to {MAX_REPEATS} repeats")

    checked = 0
    for tensor in (ISO, ad3.DEFAULT_D):
        for label, field in fixtures():
            for steps in (1, 3):
                check(f"{label} with {steps} steps", field, ad3.make_config(field, steps, None, ad3.DEFAULT_A, tensor))
                checked += 1

    field = ad3.demo(args.n)
    cfg = ad3.make_config(field, args.steps, None, ad3.DEFAULT_A, ad3.DEFAULT_D)
    check("the timed case", field, cfg)
    solvers = [("roll", roll_reference), ("current", ad3.numpy_reference)]
    times = {name: [] for name, _ in solvers}
    for repeat in range(args.repeats):
        for name, run in solvers[::-1] if repeat % 2 else solvers:
            start = perf_counter_ns()
            run(field, cfg)
            times[name].append(perf_counter_ns() - start)
    print(json.dumps({
        "n": args.n, "steps": args.steps, "repeats": args.repeats, "parity_cases": checked + 1,
        "median_ms": {name: median(values) / 1e6 for name, values in times.items()},
        "median_paired_speedup": median(a / b for a, b in zip(times["roll"], times["current"])),
    }, indent=2))


if __name__ == "__main__":
    main()
