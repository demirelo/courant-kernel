# 2D advection–diffusion benchmark

CK took **420.3 ms** per batch at the median on one Apple M4 Max CPU
thread. The driver using Lanyon flux functions took **1165.0 ms**.
The paired speed ratio was **2.77×** (95% interval 2.762–2.788).
The hand-coded flux comparison gave **2.69×** (2.662–2.716).
The lower end of the primary interval exceeded the preset 2× threshold.

Reusing the coefficients explains most of this speed difference.
When our comparison code also reused coefficients, CK took about
10% less time than our update with Lanyon-derived weights.
This measures two local implementations of the same five-point update.

## Vortex results

![Elapsed times for all 50 primary batches](timings.svg)

| Path | Median ms | Paired time / CK | 95% interval | Min–max ratio |
|---|---:|---:|---:|---:|
| CK | 420.31 | 1.000× | — | — |
| Lanyon flux | 1164.99 | 2.772× | 2.762–2.788 | 2.258–3.237 |
| Hand-coded flux | 1132.05 | 2.691× | 2.662–2.716 | 1.986–3.076 |
| Lanyon-derived weights | 467.31 | 1.115× | 1.110–1.122 | 0.981–1.190 |
| Hand-coded weights | 462.78 | 1.107× | 1.100–1.114 | 0.780–1.229 |

The Lanyon flux driver took 1.031× the time of the hand-coded flux
driver at the paired median. Its interval was 1.027–1.040
and its observed range was 0.955–1.166.
Medians of paired ratios can differ from ratios of median times.

## Accuracy and shear results

All 255 timed solves passed. We added 0.0001 to each maximum absolute
error before testing the 0.01 limit. All cases also passed at 0.005
and 0.02. Refining the independent reference changed its complex cell
averages by at most 3.7352e-11 against a limit of 0.00001.

| Metric across all paths | Vortex, 50 batches | Shear, 1 batch |
|---|---:|---:|
| Largest absolute error | 0.001288123 | 0.001620908 |
| Largest relative mass drift | 2.908784e-14 | 5.77316e-15 |
| Largest absolute difference from CK | 1.088019e-14 | 6.328271e-15 |
| Smallest final cell average | 0.01864764 | 0.03807696 |
| Largest absolute discrete divergence | 6.675216e-15 | 0 |
| Largest estimated growth above one per step | 1.144977e-17 | 0 |
| Largest estimated growth above one for the run | 6.675216e-15 | 0 |

The growth estimates use the measured divergence δ. The exact model gives
a one-step factor of at most 1 + dt δ for nonnegative weights. The full-run
factor uses its 583rd power. The estimates omit floating-point update errors.
The solver applied no clipping.

| Path | Single shear time in ms |
|---|---:|
| CK | 390.75 |
| Lanyon flux | 1119.63 |
| Hand-coded flux | 1096.89 |
| Lanyon-derived weights | 441.83 |
| Hand-coded weights | 444.29 |

Apple Clang 21.0.0 compiled the benchmark library in 0.336 s.
Reference and input preparation took 3.710 s.
The local incremental Lean build with cached dependencies took 23.6 s
for the whole project and tests. The separate module coverage check took
1.1 s. These checks run outside the time loop. Neither check verifies the
floating-point output of a particular solve.
## What ran

The [pinned Lanyon file](https://github.com/lanyonai/AdvectionDiffusion/blob/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations/advection_diffusion_iso_2d.c)
provides numerical components. Its main function supplies no simulation loop.
We chose the centered flux, periodic boundaries, time integrator and driver.
The experiment measures this combination. It gives no speed estimate for a
production Lanyon solver, its code generator or a discontinuous Galerkin method.

All five paths advance the same 32 sinusoidal tracer fields through 583 steps
on a 256 × 256 periodic unit square. Each solve has constant diffusivity 0.002,
final time 1 and one steady velocity field. The 50 primary batches translate
one vortex field on the grid. They test repeatability on this workload.
They do not represent 50 independent flow families.

| Path | Work per solve |
|---|---|
| CK | Build five coefficients per cell and apply the native solver to all tracers. |
| Lanyon flux | Use upstream x/y interface averages, physical fluxes, centered gradients and diffusive fluxes on every step. |
| Hand-coded flux | Evaluate the same face formula directly in our C driver on every step. |
| Lanyon-derived weights | Evaluate the upstream face map on basis states once. Apply our separate five-point update. |
| Hand-coded weights | Build coefficients from the stencil formula once. Apply the same separate update. |

The two flux paths evaluate each face once per step and reuse the result.
Clang vectorized the face and update loops. See the [compiler remarks](vectorization.txt).
The second pair of controls uses the same update routine in [adapter.c](adapter.c).
These comparisons distinguish the benefit of reusing coefficients from the
remaining difference between two implementations of the update.

## Timing and checks

The [protocol](../../docs/AD2-PRD.md) sets the thresholds and lists all inputs.
We used one CPU thread with binary64 data in [y, x, tracer] order. Each
path had one warm-up. We rotated the order of the five timed solves in each
batch. The timer includes Python dispatch, validation, allocation, plan setup,
all steps, copies, output checks and disposal. It excludes input and face
generation, compilation, reference generation and comparisons. The OS controlled
scheduling. We held neither frequency nor core placement fixed.

The ratios use the median of 50 paired time ratios. The descriptive 95%
intervals use 10,000 bootstrap resamples of ten consecutive five-batch blocks
with seed 714209. The separate shear case has one timing per path. It affects
the accuracy decision only. See [raw measurements](results-m4-max.json) for
every solve, source hashes and software versions.

The [reference](reference.py) uses coupled Fourier modes and fourth-order
Runge–Kutta integration. It integrates the modes over each cell. We increased
the mode cutoff from 32 to 48 and the step count from 600 to 1,200.
We tested the complex response before taking its real part for each phase.
The reference check and error allowance give empirical evidence only.
The [Lean proofs](../../CourantKernel/CenteredAD2.lean) cover exact rational
centered updates under their hypotheses. They do not verify the C compiler,
floating-point error, the limited method or continuum accuracy.

## Separate limited-flux check

[check.py](check.py) compares one step on signed random fields against an
independent implementation of the limited flux. It also tests the upstream
minmod and Lax–Friedrichs components with a translating Fourier mode on a
128 × 128 grid. For this test the centered rule took 146 steps and had
maximum error 0.004478. The limited rule took 253 steps with its additional
advective restriction and had maximum error 0.002797. Both stayed positive.

As a negative control, the independent limited implementation took the
centered schedule of 146 steps. Its minimum fell to −0.25948. Our driver
chooses the schedule. We exclude this different method from all speed ratios.

## Reproduce

Use the [solver setup](../../docs/AD2.md) at the repository root.
The first command checks the saved metrics, source hashes and statistics
offline. It cannot establish that the original timings are authentic.
The next two commands fetch the pinned C file and check its SHA-256 digest
before compiling it. Add `--source /path/to/advection_diffusion_iso_2d.c`
to use a local copy. Use a new filename for each run.

```sh
p=.lake/ad2-env/bin/python
"$p" benchmarks/ad2/verify.py
"$p" benchmarks/ad2/check.py
"$p" benchmarks/ad2/run.py --out .lake/ad2-run.json
"$p" benchmarks/ad2/verify.py .lake/ad2-run.json
```

To inspect vectorization, put the pinned file in a directory named by
`LANYON_DIR` and run the following Clang command.

```sh
cc -std=c11 -O3 -fno-fast-math -ffp-contract=off -fPIC -I"$LANYON_DIR" -Isolver \
   -Rpass=loop-vectorize -Rpass-missed=loop-vectorize \
   -c benchmarks/ad2/adapter.c -o .lake/ad2-adapter.o
```
