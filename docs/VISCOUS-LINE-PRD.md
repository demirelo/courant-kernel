# Verify and synthesize a periodic viscous Burgers step

## Scope

Start with the two pinned one-dimensional finite-volume files for
[isotropic viscosity](https://github.com/lanyonai/BurgersEquation/blob/dd9b081228ea598daa1a097726a84246f94c075d/implementations/viscous_burgers_isotropic_1d.c)
and [full viscosity](https://github.com/lanyonai/BurgersEquation/blob/dd9b081228ea598daa1a097726a84246f94c075d/implementations/viscous_burgers_full_1d.c).
Require positive constant viscosity ν in each adapter. Validate the
Git blobs, parameter checks, minmod, flux, Lax–Friedrichs split,
centered interface state and gradient, and viscous flux. Unwrap the
right coordinate at the periodic seam. Keep each source in a separate
translation unit with the same optimization and link settings.
Use the same call boundaries and granularity for CK and both public
adapters. Disable fast math and floating-point contraction throughout.
Before comparing solutions, establish from each file that the flux
uses exactly ν times the centered gradient with no extra factor.
Lines 115 and 493 of the pinned files provide the two expressions.
Withhold the study if either coefficient differs. Report four
physical cases with two baselines. They represent the same equation
in 1D and do not give independent evidence.

## Synthesis and proof

Search a bounded expression set for the signed fluctuation pair
and the centered diffusive flux. Certify the selected expressions
by exact polynomial identities after separating signs and maxima.
Let z = (L+R)/2 and α be the upper wave speed. Check the split
identity for |z| ≤ α ≤ M when α > 0. Bind the actual update and
its variation proof to the pinned α = max(|L|, |R|). Check the
division-free zero-pair extension separately. Generate the
spatial code and require exact regeneration. Bind the checked formulas
to all emitted directions. Reject wrong signs, powers of Δx, stencil
indices and wrap. Keep the diffusion term at the face in all methods.

Use the unit periodic line, minmod reconstruction, the within-cell
flux difference and unsplit SSPRK2. In Lean, write the Euler update
as a convex combination of an inviscid Burgers step and neighbor
averaging. Prove the relation with the sum of the two flux differences.
Use a fixed initial bound |u| ≤ M. Require Δx > 0, Δt ≥ 0, ν > 0
and 3 M Δt/Δx + 2 ν Δt/Δx² ≤ 1. Handle the endpoints separately.
Prove mass, range and nonincrease of periodic total variation through
both Euler stages, the blend and repeated steps. Include grids of
one and two cells. Limit proof claims to exact arithmetic.

## Numerical tests

Test the analytic solution u = b − 2ν ∂x log φ, where
φ = 1 + (1/2) exp(−4π²νt) cos(2π(x−bt)). Evaluate each cell
average by the log difference at its endpoints. Check it against a
second high-precision evaluation. Use ν = 1/64, b = 0 and ±1/2,
M = |b| + 1/4 and final time 1/4. Test 32, 64, 128 and 256 cells.
Set the step count to ceil(T(3 M N + 2 ν N²)/0.9) and check the
stored binary64 step by exact fractions. Use one fixed schedule.
Require decreasing mean absolute errors and a final order ≥ 1.5
for each provider. Check zero and constant solutions on 1, 2, 3 and
5 cells. Add sign-changing rational data from two cells onward.
Include a pulse with a zero-pair face on three and five cells.
Include exact rational checks
at equality in the step bound. Verify the pure averaging endpoint
when M = 0 and the state is zero. Test the unmodified zero-pair
failure separately. Guard only a true zero pair and check tiny nonzero inputs and rollback.

Compare every stage against independent conservative flux differences.
Require field error at most 10⁻¹¹, mean drift at most 10⁻¹²,
range excess and TV growth at most 10⁻¹¹. Check plain and observed
endpoints bit for bit. Reject incorrect coefficients, seams and slopes.

## Local timing

Use only b = ±1/2 with N = 128 and 256. Each solution stays away
from zero. Compare CK with each unmodified public component in the
same driver. Make eight decisions across four physical cases. Follow the [cube rules](BURGERS-CUBE-PRD.md#timing)
for two processes, 24 balanced pairs per process, the 2% band,
separate warm-ups and fresh computation. Use periodic shifts 0–23
and warm-up shift 25. Certify every shifted field before timing,
freeze all sources, one strict binary and all input and result hashes.
Check work counters in an untimed build. Check vectorization, calls,
actual divisions and dispatch on the measured image. Withhold
comparisons with different step, stage or face counts. Report
arithmetic differences, including removal of division. Publish all results by process
and order. Make no claim about the hosted benchmark.
