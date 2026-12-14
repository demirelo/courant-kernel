# Perfectly hyperbolic Maxwell pulse in a conducting cavity

The local case uses a square cavity `[-1,1]²`, a primary grid of `100²` cells, and initial `E_z = exp(−25(x²+y²))`. The initial electric and magnetic fields apart from `E_z` and both cleaning fields are zero. The input uses analytic cell averages from the error function. The public scenario specifies the pulse and grid. This benchmark selects unit light and cleaning speeds, vacuum without charge or damping, perfect electric conductor (PEC) reflection, and output times `0.4` and `1.5`. These times sample outward propagation and the field after wall reflections. [Lanyon metal-box scenario](https://lanyon.ai/research/maxwell-equations/#electromagnetic-pulse-in-a-metal-box)

The C solver advances `Ex, Ey, Ez, Bx, By, Bz, φ, ψ` using characteristic minmod, the two signed face fluctuations, the within-cell flux difference, and unsplit SSPRK2. The discrete time step divides the requested final time and keeps the sum of the two Courant numbers at or below `0.4`. The pinned flux uses `φ` for electric divergence cleaning and `ψ` for magnetic divergence cleaning. [Pinned public eight-field C components](https://github.com/lanyonai/MaxwellEquations/blob/801558f7f5e5f47398f9be0b6365c0193dcb2691/implementations/hyperbolic_maxwell_2d.c)

## Wall rule and reference

| Wall normal | Ex | Ey | Ez | Bx | By | Bz | φ | ψ |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| x | Even | Odd | Odd | Odd | Even | Even | Odd | Even |
| y | Odd | Even | Odd | Even | Odd | Even | Odd | Even |

The solver reflects each ghost average and exterior wall trace with the indicated sign. For each wall reflection `R`, the normal flux matrix `A` satisfies `RA = −AR`. The tangential flux matrix commutes with `R`. The native tests check these identities on all eight coordinate vectors and check the boundary reconstruction against an explicit reflected neighborhood. They also check both matrix squares equal the identity. In the continuum the wall rule makes the normal quadratic energy flux zero, including the cleaning terms. The finite-volume run measures numerical dissipation. The system has no mass variable. Wall flux can change individual spatial field integrals.

The reference expands the Gaussian in products of `sin(mπ(x+1)/2)` and `sin(nπ(y+1)/2)`. Odd indices suffice for the centered initial profile. Each mode uses its exact frequency and analytic cell integrals. The corresponding differentiated modes give `B_x` and `B_y`. At the wall the Gaussian's maximum trace is `exp(−25)`. The sine expansion treats this small incompatible trace through odd reflection and agrees with the direct cell integrals to the measured tolerance. The reference also computes the even-wall modal solution as a negative control and evaluates an independent superposition of TE, TM, electric-cleaning, and magnetic-cleaning modes with nonzero electric and magnetic divergence.

## Matched public components

At unit speeds the two directional flux matrices have only the `−1` and `+1` speeds. Their signed matrices are `(A−I)/2` and `(A+I)/2`, which agree with the pinned Lax–Friedrichs fluctuation functions on all eight components. The adapter calls the pinned limiter on characteristic amplitudes and calls the pinned physical fluxes and fluctuations on the resulting physical states. Both providers share the PEC wall rule, driver, time integrator, and memory layout. The component probe uses deterministic random states, including wall-reflected pairs. This establishes local component agreement for these tests. It does not compare against a hosted Lanyon simulation driver.

## Reproduce the checks

Use Python 3 with NumPy and a C11 Clang compiler. `--source-dir` accepts a local copy of the pinned C file. The script always verifies its SHA-256 before compiling the native and public paths in one translation unit. Optional `--plot` uses Matplotlib.

```sh
python3 benchmarks/lanyon/pec/run.py --fine-post --output /tmp/pec-results.json
clang -std=c11 -O3 -ffp-contract=off -fno-fast-math -Wall -Wextra -Wpedantic -Werror \
  solver/pec_test.c -lm -o /tmp/ck-pec-test
/tmp/ck-pec-test
```

The gates require an absolute maximum pin-probe difference below `1e−13` and provider difference below `3e−13`. They require the `160`-mode initial reference to match the exact Gaussian cell averages within `2e−11`, and the `96`- and `160`-mode solutions to agree within `2e−12`. Gaussian symmetry error must remain below `1e−12`, and a complete-step energy increase must stay under `5e−13` of initial energy. `Ex`, `Ey`, `Bz`, and `φ` must stay zero. The mean absolute values of `ψ` and centered magnetic divergence must decrease on refinement. At `t=1.5`, the even-wall `Ez` error must be at least four times the PEC `Ez` error on the `100²` and `200²` grids. The two `Ez` convergence orders at each time must exceed `1.5`.

The `50²` to `100²` convergence order at `t=1.5` missed the fixed threshold. The check records this failure, returns a nonzero exit status, and gates off timing. The optional `400²` run checks later refinement for Courant Kernel alone and leaves the original gate in place.

## Recorded results

| Time | Cells per axis | Mean absolute `Ez` error | Mean absolute `ψ` | Mean absolute centered `div B` | Energy loss |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.4 | 50 | 0.0048763 | 0.0004028 | 0.010067 | 11.734% |
| 0.4 | 100 | 0.0015487 | 0.0001880 | 0.006335 | 2.908% |
| 0.4 | 200 | 0.0004731 | 0.0000621 | 0.002503 | 0.644% |
| 1.5 | 50 | 0.0176858 | 0.0005905 | 0.009945 | 33.366% |
| 1.5 | 100 | 0.0064573 | 0.0003846 | 0.009887 | 11.413% |
| 1.5 | 200 | 0.0022089 | 0.0002054 | 0.006920 | 2.621% |
| 1.5 | 400 | 0.0006538 | — | — | — |

Before reflection the two `Ez` orders were 1.655 and 1.711. After reflection the first two orders were 1.454 and 1.548. The separate `200²` to `400²` refinement gave 1.756. The even-wall reference error was 20.55 times the PEC error at `100²`. The Gaussian kept its four inactive fields zero. Maximum symmetry error was `8.61e−16`, and energy decreased at every checked step. The native/pinned maximum difference was zero in the Gaussian and manufactured cases and the component probe. The manufactured solution excited all eight fields. Its largest component mean absolute error was 0.00390, and its mean absolute centered divergence errors were 0.00931 for `E` and 0.03362 for `B`. [Raw numerical checks and failed gate](results-m4-max.json)
