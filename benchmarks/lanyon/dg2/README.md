# Degree-2 DG rigid rotation of a cosine hump

The native solver’s relative $L_2$ error on the 32 × 32 grid was 0.210% after
a quarter turn and 0.381% after one full turn. The solver with the pinned
Lanyon face components gave identical modal coefficients in the recorded
run. Both used CK's volume operator. The pinned Lanyon volume components
fail the weak-form checks below.

## Published case and inputs

The velocity is $(u_x,u_y)=(0.5-y,x-0.5)$ on the unit square. We start with a
cosine hump centered at $(0.25,0.5)$ with peak 0.5 and zero values outside its
support. The center rotates counterclockwise about $(0.5,0.5)$, reaching
$(0.5,0.25)$ at $t=\pi/2$ and returning at $2\pi$. The primary run uses radius
0.20 from Hakim’s description. The linked `s120` input instead uses radius
0.15, copy boundary conditions, and two rotations. We also check radius 0.15
for one rotation. [Lanyon research note](https://lanyon.ai/research/advection-diffusion/#the-results-discontinuous-galerkin-methods) · [Hakim’s description](https://ammar-hakim.org/sj/je/je12/je12-poisson-bracket.html#rigid-body-rotating-flow) · [Hakim’s input file](https://ammar-hakim.org/sj/sims/s120/s120-pb-advection-rb.html)

We select periodic scalar fluxes, no limiter, an $L_2$ projection, and
SSPRK(3,3) with $\Delta t/h \le 0.1$. The velocity component normal to each
pair of opposite faces has the same value in the coordinate direction.
The exact hump stays at least 0.05 away from the square boundary for both
radii. The published Lanyon driver, projection and time step remain
unverified. The pinned C file defines nine tensor Legendre modes and a stub
main. [Pinned C components](https://github.com/lanyonai/AdvectionDiffusion/blob/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations/linear_advection_2d_dg_p2.c)

## Accuracy and refinement

| Grid | Radius | Steps | Final relative $L_2$ | Final relative $L_2$ against projected reference | Final sampled $L_\infty$ | Final sampled peak |
|---:|---:|---:|---:|---:|---:|---:|
| 16 × 16 | 0.20 | 1,008 | 0.0178394 | 0.0175324 | 0.0074993 | 0.502531 |
| 32 × 32 | 0.20 | 2,012 | 0.0038061 | 0.0037460 | 0.0019004 | 0.500253 |
| 64 × 64 | 0.20 | 4,024 | 0.0008817 | 0.0008745 | 0.0005689 | 0.500017 |
| 32 × 32 | 0.15 | 2,012 | 0.0080730 | 0.0079449 | 0.0035781 | 0.500814 |

The observed orders for the radius-0.20 full-turn errors were 2.23 and 2.11
as the time step and grid spacing decreased. Checks compare the field with
the translated radial formula at all four quarter turns. The initial
projection uses 20-point Gauss–Legendre quadrature per axis, the projected
reference uses 34 points, and the continuous $L_2$ integral uses 22 points.
Maximum error, peak and minimum use a 13 × 13 sample grid per cell.

On the primary 32 × 32 run, the quarter-turn centroid error was
$2.55\times 10^{-6}$ in domain units. The largest relative mass drift was
$1.21\times 10^{-13}$. The sampled minimum after one turn was −0.001780.
The initial projected mass differs from the analytic mass by
$9.11\times 10^{-9}$ in relative terms. [All quarter-turn and refinement data](results-m4-max.json)

## Pinned volume checks

The probe sets the speed to one and supplies each of the nine basis vectors
as the input field. It compares the generated output with independent
Gauss–Legendre integration of the test derivative times that field. The C
and Lean basis definitions agree on $P_0(z)=1$, $P_1(z)=z$, and
$P_2(z)=(3z^2-1)/2$. With output row $k=3j+i$ for test $P_i(\xi)P_j(\eta)$,
the $x$ volume differs in rows 2, 4, 5 and 8. The $y$ volume differs in rows
4, 6, 7 and 8. Two individual probes show the discrepancy.

| Direction | Input | Test | Weak integral | Pinned C output |
|---|---|---|---:|---:|
| $x$ | $P_1(\xi)$ | $P_2(\xi)$ | 4 | 6.666667 |
| $y$ | $P_2(\xi)$ | $P_2(\xi)P_2(\eta)$ | 0 | 0.860663 |

The first discrepancy follows from the generated factor $\sqrt{5/3}$
where the three-point Gauss rule uses $\sqrt{3/5}$. The second integral
vanishes because its integrand is odd in $\eta$. The corresponding Lean
volume definitions carry the same factor. The four volume theorems check
selected output rows 0, 1 and 3 for a constant input.
[Pinned C volume definitions](https://github.com/lanyonai/AdvectionDiffusion/blob/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations/linear_advection_2d_dg_p2.c#L765) · [Pinned Lean volume definitions and theorems](https://github.com/lanyonai/AdvectionDiffusion/blob/71d2724e9d5bee03913a5a0fd151255f0478feed/proofs/linear_advection_2d_dg_p2.lean#L925)

## Local timing with pinned face components

| Condition | CK median, ms | Pinned faces median, ms | Median paired ratio | Pair ratio range | CK first / pinned faces first |
|---|---:|---:|---:|---:|---:|
| Warm | 86.18 | 95.92 | 1.117 | 1.097–1.135 | 1.113 / 1.121 |
| Cache sweep | 86.58 | 95.94 | 1.106 | 1.095–1.112 | 1.105 / 1.106 |

The ratio divides pinned-face time by CK time. Both variants use the same
affine-velocity projection, face quadrature, diagonal mass inverse, time
loop, input and workspace. The adapter calls the pinned reconstruction and
directional physical flux at each face quadrature point. The timed variants
use the same exact Legendre volume moments. The raw volume probe runs
outside timing and leaves the pinned source intact.
[Native code](../../../solver/dg2.c) · [Common assembly](../../../solver/dg2_spatial.inc) · [Face adapter and raw probe](adapter.c)

The run uses one Apple M4 Max CPU thread. Both paths build with Clang
`-O3 -flto -ffp-contract=off -fno-fast-math` in one library. Each condition
has eight pairs, with four pairs per order. The seeded schedule mixes both
conditions. Before a warm measurement, each path performs one untimed solve.
Before a cache-sweep measurement, the timer reads and writes a separate
128 MiB buffer. Hardware cache contents remain unknown. Each measurement
advances the same 32 × 32 radius-0.20 field through all 2,012 steps and
checks the output against the verified field. The time includes solver
validation and output copy. It excludes conditioning and diagnostics.
These times measure a face-component substitution in the CK driver.
[C timer](timer.c) · [Raw paired measurements](results-m4-max.json)

## Reproduce

Run from the repository root with Python, NumPy, and a C11 compiler with LTO.
The script uses the pinned source and checks its SHA-256 digest. Pass
`--source PATH` to use a local copy.

```sh
python benchmarks/lanyon/dg2/run.py --check-only
python benchmarks/lanyon/dg2/run.py --output /tmp/ck-dg2-results.json
```
