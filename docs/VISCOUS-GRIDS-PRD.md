# Synthesize periodic viscous Burgers solvers in 2D and 3D

## Scope

Use one generator for the two isotropic finite-volume files in the [pinned
Burgers
repository](https://github.com/lanyonai/BurgersEquation/tree/dd9b081228ea598daa1a097726a84246f94c075d/implementations).
Require manifest Git blobs for viscous_burgers_isotropic_2d.c and
viscous_burgers_isotropic_3d.c. Confirm f(u) = u²/2 and the centered
normal viscous flux ν Δu/Δx in each direction. Check all components of the
public gradient separately, including tangential components. Use correct
periodic neighbors and unwrapped coordinates in the adapter. Supply the
public stencil with valid neighbors even for transverse gradients. Allow
Clang to eliminate unused components on both paths. Require the same
active fluxes, faces, time steps, stage counts, layout, allocation policy
and traversal. Only use the normal component in the timed flux. Both paths
must address the same cells. Require the compiler to remove transverse
calculations from both paths, including unnecessary transverse loads.
Withhold any timing if the compiler leaves that work on either side.
Exclude full tensors, which require separate cross-derivative tests.

Reuse the [line plan](VISCOUS-LINE-PRD.md) for exact signed split and
diffusion searches, checking source bindings and exact regeneration. Use
minmod, the within-cell flux change, face diffusion and unsplit SSPRK2 on
a unit periodic square or cube. Combine d directional steps with step size
d Δt by averaging for each Euler stage. Prove the relation to the sum of
the d discrete flux divergences and prove mass and range through repeated
real steps in Lean. Use ν > 0, Δt ≥ 0, Δx > 0, initial |u| ≤ M and d (3 M
Δt/Δx + 2 ν Δt/Δx²) ≤ 1. Avoid a multidimensional TV claim.

## Analytic and numerical checks

Take ν = 1/64, T = 1/16 and M = |b| + 1/4. Let U(s,z) be the
[one-dimensional solution](COLE-HOPF-PRD.md) with background b. Check
U(t,xᵢ) for every single axis and U(d t, Σᵢ xᵢ) for the diagonal against
the continuous equation using the chain rule. Compute actual cell
averages. The [line bound](../CourantKernel/ColeHopf.lean) gives |U−b| ≤
π/16 < 1/4 in both cases. Single-axis data use the endpoint-log average at
time t, or one sinc(kπ/N) factor in a Fourier evaluation. For the
diagonal, integrate the Fourier series of log(1+A cos θ), with
r=A/(1+√(1−A²)). For harmonic k ≥ 1 the coefficient of cos(kθ) is
2(−1)^(k+1) r^k/k. Differentiate to form U and multiply each harmonic by
sinc(kπ/N)^d, with sinc(x)=sin(x)/x and sinc(0)=1. Bound the omitted field
by 8πν r^(K+1)/(1−r) after K terms. Require a tail below 10⁻³⁰. Use high
precision and an independent quadrature check on representative cells. Use
backgrounds 0 and ±1/2 for both diagonal and single-axis data. Test
N=32,64,128 for d=2 and N=16,32,64 for d=3. Require decreasing mean errors
and final order ≥1.3. Use ceil(T d (3 M N + 2 ν N²)/0.9) steps, with the
stored step checked as a fraction. Check each stage against an independent
conservative calculation, including nonsymmetric signed data on small
rational grids and a localized zero-exterior patch. Require field gap
≤10⁻¹¹, mean drift ≤10⁻¹², range excess ≤10⁻¹¹, plain and observed
endpoint bit equality, raw zero-pair failure, zero-only guards, distinct
seam, axis, sign and viscosity mutations, and rollback on rejection.
Require every axis mutation to fail on nonsymmetric data.

## Timing

Use the original public functions on diagonal b = ±1/2 at the two finest
grids per dimension. Give eight decisions. Limit timing claims to these
strictly signed inputs. The zero-background checks establish accuracy
only. Keep every spatial solve on the full grid, with no detection or
precomputation of diagonal solutions. Follow the [cube
rules](BURGERS-CUBE-PRD.md#timing) and the [line timing
checks](../benchmarks/lanyon/viscous_line/README.md). Use shifts (j,2j) or
(j,2j,4j), with j = 0 through 23 and warm-up 25. The sums 3j and 7j give
distinct phases modulo both grid sizes. Require all observed cells and
reconstructed traces to keep the sign of b on timed runs. Require distinct
inputs, a matched C clock, identical allocations and work, two
order-balanced processes, independent preflight, and all archived
intervals and order medians. No claim of parity with the hosted generator.
