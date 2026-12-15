# Generate a second flux for the periodic cube

## Aim

Use the same stencil description for two scalar flux laws. Preserve
the [Burgers cube](BURGERS-CUBE-PRD.md) generator and all measured source
bytes. Make a new generator select either Burgers flux or signed constant
transport. Require exact regeneration of the old Burgers spatial update.
Use the pinned [3D linear advection file](https://github.com/lanyonai/AdvectionDiffusion/blob/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations/linear_advection_3d.c).
Check Git blob df5d9b5e72769d1a61a92f2f4cf839d5f808f2a6.
Lines 302, 304, 324, 326, 346 and 348 divide by the absolute
directional speed. Determine separately which divisions remain in
the measured machine code. Predict no minimum speedup.

## Numerical contract

Use a periodic unit cube and runtime velocities. Prove the signed
fluctuation identity for each axis. If its speed is zero, both
fluctuations vanish. Include the same runtime guard on every axis in
the guarded adapter. Activate it exactly when the corresponding
velocity component is zero. Record unmodified zero-speed failures separately.
Use the same minmod reconstruction and unsplit SSPRK2 formula for
all methods. Prove a convex combination of line updates, periodic
mass and range preservation for Δt ≥ 0, Δx > 0 and a Courant sum at most 1/3.
When S = |ax| + |ay| + |az| is positive, use weights |ai|/S
and omit zero-speed axes in the proof. The normalized line Courant
number is S Δt/Δx on each active axis. When S = 0 the step is the
identity. The timed code still traverses every axis.
Exclude compiler correctness and floating-point stability from
these real-arithmetic claims.

Test grids 16³, 32³ and 64³. Use N steps to t = 1/8 for N cells on
each edge. Test velocity (1,−1/2,1/4), its negative, (1,0,−1/2), each signed unit
axis and zero velocity. Use exact cell averages of the positive mixture
and the cube patch from the Burgers study. Compute the reference by
translating the analytic data by velocity times elapsed time, including
periodic wrap and partial-cell overlap. Require decreasing mean errors,
final order at least 1.3 on the smooth mixture and 0.35 on the patch
for each nonzero velocity. Require unchanged data for zero velocity.
On 1³, 2³, 3³ and 5³ check rational stencils with both signs and
repeated neighbors. Reject wrong speed signs, seam offsets and slopes.

Apply the accuracy gates to CK and guarded functions on all velocities.
Apply them to the raw functions only when all components are nonzero.
Test the other raw calls separately for nonfinite fluctuations and
record unmodified failures without giving them a timing ratio.
Before timing, independently check each eligible provider against conservative
flux differences on the accuracy cases at both Euler stages and the
blend. Require maximum error ≤ 10⁻¹¹, mean drift and range excess
≤ 10⁻¹². Compare plain and instrumented endpoints bit for bit.
Test isolated zero axes, tiny nonzero speeds and output rollback.
Require each timed field to reproduce its own prior output hash.

## Matched work

Apply the [cube timing rules](BURGERS-CUBE-PRD.md#timing), including
the two processes, fixed binary, same input addresses, freshly allocated
work, 24 matches in balanced order per process and separate warm-ups.
Use N steps to t = 1/8 in all timed trials, with N = 32 or 64.
Use both input fields and raw public functions for
(1,−1/2,1/4) and its negative, and a separate guarded comparison for
(1,0,−1/2). That gives 12 decisions. Use one thread and the same
traversal, including the zero axis. Inspect the compiled loops for
specialization and branch motion. Withhold the affected comparison
if the compiler removes a directional sweep or changes the required
traversal on either path. Use velocity parameters supplied
at runtime to both methods. Disallow precomputed solutions, a special
translation path, and tuning against the measured trials. Use distinct
random streams for each process and interval. Publish each result,
including losses and inconclusive runs. Limit comparisons to local
components in the common driver.

## Decision before measurement

Apple Clang at the original settings emitted two calls to `_bzero`
in each guarded sweep. In untimed diagnostics, suppressing that
optimization still moved the guard outside the wave loop. Preventing
that motion also removed vector divisions on the guarded path alone.
Keep the original settings on all translation units and at link time.
Collect all 300 correctness records. Withhold the four comparisons
with a stationary axis. Time only the eight cases with all components
nonzero against the original public functions. Keep the shared driver,
dispatch code, stages and sweeps in the assembly record. Check
per-axis counts in a separate instrumented build and compare its
field hashes with those from the timed image. Check every scratch
field by calling the actual sweep symbols in that image.
