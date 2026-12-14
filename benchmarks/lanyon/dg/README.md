# Periodic 1D Gaussian advection with discontinuous Galerkin

The native Courant Kernel solver and the pinned Lanyon components agree to
within $2.7\times10^{-15}$ per modal coefficient at every checked output.
On 32 cells, the relative $L_2$ error at two periods is 10.22% for degree 1
and 0.265% for degree 2. The 12-cell degree-2 run has 9.72% relative error.

| Degree | Cells | Steps | CK relative $L_2$ | CK sampled $L_\infty$ | Largest modal difference at any output | Largest relative mass drift, either method |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 32 | 640 | 0.10224 | 0.11442 | 1.44e-15 | 3.97e-14 |
| 2 | 32 | 640 | 0.0026482 | 0.0035308 | 2.66e-15 | 3.82e-14 |
| 2 | 12 | 240 | 0.097189 | 0.099099 | 1.78e-15 | 1.49e-14 |

The two norm errors in the table are at $t=2$. The relative $L_2$ error
uses 24-point Gauss–Legendre quadrature on each cell. The sampled maximum
error uses 129 equally spaced points per cell, including both traces at
interfaces. The recorded gauges also include the sampled peak and minimum.
Both runs have negative samples at $t=2$ for degree 1 on 32 cells and degree 2
on 12 cells. [All outputs and raw timing pairs](results-m4-max.json)

## Reconstruction of the published case

Lanyon specifies speed 1, a periodic domain, two circuits, and the three grid
and degree combinations. The degree-1 plot shows $t=0,0.5,1,2$. The degree-2
plot also shows $t=1.5$. The figures show the unit domain and a Gaussian
with peak 1 at $x=0.25$ at the start. A standard deviation of 0.06 fits the
visible profile. [Research note](https://lanyon.ai/research/advection-diffusion/#the-results-discontinuous-galerkin-methods) · [Degree-1 plot](https://lanyon.ai/figs/advection-diffusion/advection_gauss_p1.png) · [Degree-2 plot](https://lanyon.ai/figs/advection-diffusion/advection_gauss_p2.png)

The public C files contain the spatial components and empty simulation
drivers. The original Gaussian formula, projection, integrator, step size,
and raw outputs remain unverified. This comparison uses the sum of periodic
Gaussian images with the estimated width. It uses the analytic translated
pulse as the accuracy reference. Both runs start from the same cellwise
$L_2$ projection. They use the same binary64 SSPRK(3,3) stages, Courant
number 0.1, and periodic boundary conditions. They use no limiter.
The degree-2 run on 12 cells uses the same output times as the 32-cell run.
[Pinned degree-1 C components](https://github.com/lanyonai/AdvectionDiffusion/blob/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations/linear_advection_1d_dg_p1.c) · [Pinned degree-2 C components](https://github.com/lanyonai/AdvectionDiffusion/blob/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations/linear_advection_1d_dg_p2.c)

The native solver integrates the Legendre weak form with an upwind face
flux and analytic volume terms. The adapter uses the pinned endpoint
reconstruction, physical flux and volume quadrature on every stage. Both
paths evaluate one upwind flux per face, use the diagonal Legendre mass
inverse, and call the same time integration driver. The adapter applies the
sign of the constant speed directly to select the upwind state.
[Native solver](../../../solver/dg1.c) · [Adapter](adapter.c)

## Local component timing

| Degree | Cells | CK median, µs | Adapted components median, µs | Median paired ratio | Pair ratio range | CK first / adapted components first |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 32 | 42.90 | 58.26 | 1.361 | 1.286–1.395 | 1.358 / 1.363 |
| 2 | 32 | 71.31 | 103.20 | 1.440 | 1.291–1.550 | 1.432 / 1.453 |
| 2 | 12 | 12.83 | 18.01 | 1.413 | 1.186–1.670 | 1.415 / 1.413 |

The ratio divides adapted-component time by CK time within each pair.
Measurements used one CPU thread on an Apple M4 Max. Both builds used
Apple Clang with `-O3 -ffp-contract=off -fno-fast-math`. Each case has 20
pairs, with each method first in 10 pairs in seeded random order. Each block
starts with one untimed solve using the same buffers and data as the 100
timed solves. Every solve advances the original projected state through all
steps. Both methods reuse allocated buffers. The timer includes validation
and the final copy. It excludes projection, allocation, diagnostics, and
Python calls. These times cover warm solves with the public C components
in our shared driver. Lanyon's generated simulation driver and service
performance remain unmeasured. [C timer](timer.c) · [Raw results](results-m4-max.json)

## Reproduce

Run from the repository root with a C11 compiler and Python with NumPy.
The script downloads both sources from the pinned commit and checks their
SHA-256 digests. Use `--source-dir PATH` for an offline run with the pinned
files. The source files stay outside the repository.

```sh
python benchmarks/lanyon/dg/run.py --check-only
python benchmarks/lanyon/dg/run.py --output /tmp/ck-dg-results.json
```

Checks cover the analytic pulse, snapshot agreement, mass conservation,
constant states, both flow directions, in-place solves and rejected input.

## Compiler sensitivity

We repeated the run with `CC="cc -flto"` for both paths. This gives the
compiler an opportunity to inline across source files. The compiler
command supplies the extra flag in addition to the flags array in the
[second record](lto.json). Paired median adapted-component time divided
by CK time fell within 1.34–1.45 across these cases. The comparison includes
the cost of the adapter and the benefit of specializing for constant
velocity. These ratios apply only to this local driver.
