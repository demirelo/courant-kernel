# Comparing time algorithms on uniform flows

Both coefficient sources use the same CK solver. The first comparison
changes the time algorithm for each source. The second changes only the
coefficient source for a fixed algorithm. [Lanyon's pinned C file](https://github.com/lanyonai/AdvectionDiffusion/blob/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations/advection_diffusion_iso_2d.c)
supplies face functions. CK supplies the driver, both time algorithms
and the test cases. This experiment cannot rank production solvers.

## Results

The power algorithm reduced fresh solve time by about 86% with either
source. Replacing the coefficient source while holding the algorithm
fixed changed the paired median by less than 1% in each condition.
This gain comes from changing how the time steps are evaluated.

![Elapsed time by method and plan lifetime](timings.svg)

Each ratio is the median of 24 matched time ratios. A ratio above one
means the denominator took less time. The order columns split the same
pairs by which method ran earlier. Setup time is already inside fresh
time. Reused timing excludes setup and the separate warm-up.
The intervals describe variation in this workload on one machine.

<!-- measured tables -->
| Condition | Coefficients | Algorithm | Median ms | Median setup ms |
|---|---|---|---:|---:|
| Fresh | CK | repeat | 381.108 | 0.345 |
| Fresh | CK | power | 52.884 | 1.022 |
| Fresh | Lanyon-derived | repeat | 383.689 | 0.388 |
| Fresh | Lanyon-derived | power | 52.797 | 1.062 |
| Reused | CK | repeat | 382.717 | 0.347 |
| Reused | CK | power | 51.282 | 1.014 |
| Reused | Lanyon-derived | repeat | 379.249 | 0.382 |
| Reused | Lanyon-derived | power | 51.514 | 1.048 |

| Condition | Numerator / denominator | Median | Descriptive 95% interval | Range | Numerator first | Denominator first |
|---|---|---:|---:|---:|---:|---:|
| Fresh | CK repeat / CK power | 7.267× | 7.220–7.326 | 6.767–7.569 | 7.201 | 7.344 |
| Reused | CK repeat / CK power | 7.506× | 7.465–7.574 | 7.055–7.893 | 7.527 | 7.495 |
| Fresh | Lanyon-derived repeat / Lanyon-derived power | 7.327× | 7.286–7.385 | 7.105–8.201 | 7.285 | 7.385 |
| Reused | Lanyon-derived repeat / Lanyon-derived power | 7.476× | 7.445–7.516 | 6.917–7.799 | 7.495 | 7.457 |
| Fresh | Lanyon-derived repeat / CK repeat | 1.000× | 1.000–1.003 | 0.979–1.090 | 0.998 | 1.007 |
| Reused | Lanyon-derived repeat / CK repeat | 0.995× | 0.988–1.005 | 0.967–1.031 | 0.996 | 0.992 |
| Fresh | Lanyon-derived power / CK power | 0.991× | 0.989–1.005 | 0.913–1.039 | 0.989 | 0.997 |
| Reused | Lanyon-derived power / CK power | 1.005× | 1.003–1.009 | 0.952–1.111 | 1.000 | 1.014 |

| Largest absolute error | Largest relative mass drift | Largest pairwise gap |
|---:|---:|---:|
| 0.002644716 | 6.30607e-14 | 2.79776e-14 |
<!-- measured tables -->

## Scope and controls

The [predeclared plan](../../docs/SYNTH-PRD.md) specifies six constant
velocity pairs and four phase offsets. Each case advances 32 smooth
tracers on a 256 × 256 periodic grid to T = 1 with D = 0.002. Every
algorithm targets exactly 583 Euler steps. The analytic solution
translates and damps each initial Fourier mode. We integrate it over
each cell. All 192 timed solves must pass the analytic error, range,
mass and pairwise agreement limits. Automatic plans must actually
use the power algorithm. No clipping or substitution is allowed.

We used one thread on an Apple M4 Max with Apple Clang 21.0.0.
All four arms use one C11 binary with -O3, disabled fast math and
disabled contraction. Each builds the coefficients at all grid cells.
Each power plan uses only its own stored coefficients to construct the
frequency multipliers. We shuffled all 24 orders of the four arms for
each condition. Every arm took each position once per process. Each
ordered pair of distinct neighbors occurred six times per condition.

Before a fresh solve we wrote 512 MiB of unrelated memory. The sweep
reduces carryover and cannot guarantee empty hardware caches. Before a
reused solve each arm processed a different tracer order with its plan.
The timer excludes compilation, common input generation, cache conditioning,
the analytic reference and comparisons. Six serial processes completed four
cases each. We resampled whole processes 10,000 times for each interval.

These gains apply to uniform flows with final-time output. The original
vortex and shear tests selected ordinary steps and reproduced the forced
repeated results exactly. They do not contribute to these ratios.
The [Lean results](../../CourantKernel/Spectral.lean) establish exact
mathematical equivalence for the rational centered row. They do not
verify either stored binary64 row, the Lanyon builder, or the mapping
from complex characters to the FFT root table. The numerical measurements
test the implementation.

## Reproduce

Use the [solver environment](../../docs/SYNTHESIS.md). Run at the repository
root. The first two commands work offline. The others retrieve the pinned
upstream C file and check its digest. For a local copy, add
`--source /path/to/advection_diffusion_iso_2d.c` to those two commands.

```sh
p=.lake/ad2-env/bin/python
"$p" benchmarks/synthesis/audit_trial.py
"$p" -m unittest tools/test_synthesis.py
"$p" benchmarks/synthesis/check.py
"$p" benchmarks/synthesis/run_trial.py --out .lake/synthesis.json
"$p" benchmarks/synthesis/audit_trial.py .lake/synthesis.json
```

The [record](measurements.json) includes warm-up durations, source digests,
inputs identified by hash, errors, plan choices and raw times. The offline
audit checks the measurements and recomputes the tables. It cannot establish
the authenticity of the clock readings.
