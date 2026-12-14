# Euler Riemann problems

Courant Kernel ran the published four-quadrant case on 800 × 800 cells to
$t=0.8$ in 7,591 accepted steps. Density and pressure stayed positive at
each accepted stage. The run required no slope flattening and no time-step
retries. The largest absolute conservation residual after accounting for
the outflow flux was $9.38\times10^{-14}$. The final density and pressure
were exactly symmetric under diagonal reflection in the recorded run.
[Density figure](density-800.png) · [Pressure figure](pressure-800.png) · [Recorded checks](results-m4-max.json)

## Initial data and numerical method

Use the states in Lanyon’s prompt on the unit square, with jumps at
$x=y=0.8$. The public note supplies the grid, states and final time. We
choose $\gamma=1.4$, copy outflow ghosts, reconstruct conserved variables
with componentwise minmod, use a local Lax–Friedrichs flux, and advance
with unsplit SSPRK(2,2). The time step targets a summed face-speed Courant
number of 0.40 and checks 0.45 at the second stage. Both flux directions
use the same thermodynamic pressure and wave-speed definitions.
[Frozen plan and quadrant states](PLAN.md) · [Lanyon research note](https://lanyon.ai/research/euler-equations/#2d-riemann-problem)

The finite-volume update combines the incoming left and right fluctuations
with the physical flux difference across each cell’s reconstructed traces.
It evaluates the algebraically equivalent numerical face-flux difference
in C. The balance test uses both Runge–Kutta stage weights and each boundary
face. The positivity guard replaces inadmissible traces with the cell mean
and counts that event. It retries a failed stage with half the time step.
It leaves the cell averages free of positivity floors. [Solver](../../../solver/euler.c)

## Quadrant accuracy and refinement

| Grid | Steps | Density difference from coarser grid, mean absolute | Pressure difference from coarser grid, mean absolute | Native solve, s |
|---:|---:|---:|---:|---:|
| 100 × 100 | 848 | | | 0.26 |
| 200 × 200 | 1,755 | 0.024482 | 0.024147 | 1.22 |
| 400 × 400 | 3,646 | 0.020137 | 0.020925 | 5.49 |
| 800 × 800 | 7,591 | 0.016769 | 0.017431 | 52.05 |

For each adjacent pair, average the fine grid’s conserved quantities over
each 2 × 2 block, then recover pressure from that averaged state. The mean
absolute differences decrease with refinement. The 2D test has no analytic
field reference. These differences quantify self-refinement of this scheme.
At 800 × 800, the final density spans 0.138 to 1.75358 and the final pressure
spans 0.029 to 1.67697. The largest accepted summed Courant number was
0.400318. [All native quadrants](results-m4-max.json)

## Exact thin-grid Riemann checks

Compare against the ideal-gas Riemann solution integrated over each cell.
The reference brackets the star pressure, splits quadrature at the exact
fronts, and calculates pressure from the averaged conserved state. For each
resolution, the x-directed grid is $N\times1$ and the y-directed grid is
$1\times N$. The same density and pressure errors occurred in both axes to
the shown precision. The constant-state and 90° rotation checks had zero
maximum absolute error. [Reference implementation](reference.py) · [Lanyon 1D examples](https://lanyon.ai/research/euler-equations/#1d-riemann-problems)

| Case | Cells along motion | Mean absolute density error | Mean absolute pressure error |
|---|---:|---:|---:|
| Sonic Sod | 100 | 0.011701 | 0.0090735 |
| Sonic Sod | 200 | 0.0063075 | 0.0043410 |
| Sonic Sod | 400 | 0.0038388 | 0.0020893 |
| Double rarefaction | 100 | 0.022628 | 0.0095326 |
| Double rarefaction | 200 | 0.013345 | 0.0050270 |
| Double rarefaction | 400 | 0.0073203 | 0.0025936 |

The double rarefaction used the slope guard four times in each run. The
smallest accepted pressure at 400 cells was 0.0028904. Neither thin-grid
case needed a rejected time step. [All thin-grid checks](results-m4-max.json)

## Pinned components

The component check uses 128 positive-state triples per axis. The largest
absolute disagreements are $1.78\times10^{-15}$ for the directional flux,
$4.44\times10^{-16}$ for the paired speeds, zero for the minmod traces, and
$3.55\times10^{-15}$ for the two fluctuations. The standalone flux and
within-cell fluctuation identity agrees to $1.07\times10^{-14}$.
[Pinned generated C](https://github.com/lanyonai/CompressibleEuler/blob/a736aa5f8b17efd225c4692404e2442361d06729/implementations/compressible_euler_2d.c) · [Probe adapter](probe.c)

The matched variant calls the generated physical flux, point wavespeed and
minmod reconstruction in the same driver. Both variants assemble the LF
flux with the same verified conservative expression. The pinned standalone
fluctuation routines are also probed directly. The C build uses `-O3 -flto
-ffp-contract=off -fno-fast-math` for both variants. The native refinement
run uses eight work partitions on one Apple M4 Max. Grand Central Dispatch
controls which threads run the partitions. The solve time includes solver
allocation and the final copy and excludes plotting and file I/O. The
published Lanyon simulation driver and its final fields remain unavailable
in the pinned C source. [Pinned components in shared driver](euler_pinned.inc)

## Initial matched 800 × 800 comparison

The build with pinned components took less time in both run orders. Every
solve took 7,591 steps with no retries or slope flattening. The largest
paired absolute differences were $5.73\times10^{-12}$ in density,
$4.06\times10^{-12}$ in pressure, and $1.42\times10^{-11}$ in energy.
Both pairs met the shared driver’s workload and numerical checks.

| First method | CK, s | Pinned components, s | Pinned / CK |
|---|---:|---:|---:|
| CK | 42.78 | 33.50 | 0.783 |
| Pinned components | 46.81 | 33.52 | 0.716 |

Each variant runs the same untimed 40 × 40 warmup first. Both orders use
eight GCD work partitions and identical input, boundary rules, time control,
work array sizes, and output checks. Each solve allocates its own buffers.
These two pairs cover the local component implementations and the shared
driver. They leave product timing unresolved. [Paired measurements](paired-m4-max.json) · [Timed source digests](SOURCES.sha256)

## Branch-free minmod in the native path

The initial native build called a branching reconstruction function for
each interior cell and direction. The optimized build computes the positive
and negative parts of the same minmod slope with `fmin` and `fmax`. Under
the same compiler flags, Clang inlines the native reconstruction in both
sweeps and emits two-lane vector min and max instructions. The pinned path,
precision, time step rule, positivity guards, and flux assembly use the
same code as in the initial experiment. The initial sources are archived
in commit `b0e4f70`.

| First method | Optimized CK, s | Pinned components, s | Pinned / CK |
|---|---:|---:|---:|
| CK | 24.52 | 28.76 | 1.173 |
| Pinned components | 28.07 | 29.83 | 1.063 |

Optimized CK took less time in both 800 × 800 pairs on this Apple M4 Max.
Both optimized runs match the archived native field bit for bit, so the
figures also represent the optimized solver. Each variant again took
7,591 steps. The JSON records UTC run times, initial and archived-field
checksums, source hashes, and the end-field comparison for each pair.
[Optimized paired measurements](optimized-paired-m4-max.json)

The additional partition checks compare one and eight work partitions.
The fields agree bit for bit on the 16 × 13 smooth case, the 40 × 40
quadrant case, and the 4 × 3 low-pressure case. The last case exercises one
rejected step and 18 slope flattenings under either partition count.
[Optimized verification and refinement](optimized-refinement-m4-max.json)

## Reproduce

Run from the repository root with a C11 compiler with LTO, Python, and
NumPy. Figure generation also needs Matplotlib. The script downloads the
pinned public C source and checks its digest. Use `--source PATH` for an
offline copy. The native field file contains a row-major array of shape
`[800, 800, 4]` with density, x momentum, y momentum and total energy.

```sh
python benchmarks/lanyon/euler/run.py --checks-only
python benchmarks/lanyon/euler/run.py --workers 8 \
  --raw /tmp/ck-euler-800.npy --figure-dir /tmp/ck-euler-figures \
  --output /tmp/ck-euler-results.json
python benchmarks/lanyon/euler/run.py --compare --grid 800 --workers 8 \
  --baseline-field /tmp/ck-euler-800.npy --output /tmp/ck-euler-paired.json
```

The [limiter identity](../../../CourantKernel/Fluid.lean) proves that
the new expression agrees with the original branches over the reals.
The pressure lemma requires positive input states for the final average.
Use `python3 benchmarks/lanyon/euler/audit.py` to check the optimized
pairs against the current timed source files. The original digest list
applies to commit `b0e4f70` only. Use `--field PATH` to check the raw
native archive against its recorded digest as well.
