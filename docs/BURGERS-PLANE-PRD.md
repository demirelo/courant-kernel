# A generated finite-volume update for planar Burgers flow

## Problem

Support periodic or copied endpoints per axis on the unit square. Use
the scalar flux (u²/2, u²/2).
Use the [pinned 2D source](https://github.com/lanyonai/BurgersEquation/blob/dd9b081228ea598daa1a097726a84246f94c075d/implementations/inviscid_burgers_2d.c).
This is a local experiment. The public file supplies components. CK supplies
the driver, grid, steps and diagnostics for both paths.

## Exact method

At each Euler stage compute both minmod reconstructions from the same
input. Add both directional changes, including the two within-cell flux
changes. Use the same two-stage Runge–Kutta blend as the line solver.
Prove in Lean that the square-grid Euler stage is the mean of the two
line Euler stages at twice the scale. Prove preservation of the periodic sum
and any initial range for any number of steps when the scale is
nonnegative and 2 M Δt/Δx ≤ 1/3 with |u| ≤ M initially.
Prove reduction to the line update for data constant along one axis.
For open axes prove physical mass balance with net endpoint
flux times Δx Δt summed over all lines on each open axis. Use equal
stage weights. Do not infer a two-dimensional total variation bound.

## Synthesis and comparison

Generate a straight-line C evaluator for the two directional contributions
from one stencil description. Use the proved wave identity to remove the
two divisions. Compare with a separate code path calling both axes of
the pinned minmod, flux and LF fluctuations directly. The adapter returns
zero for the two zero states, as on the line. Both paths use the same
stencil, layout, stage loops, buffers, flags, time steps and boundary rule.
Keep source digests and verify regeneration. Inspect the public zero case
without the guard separately. At the pinned revision the four divisions
(lines 212, 215, 232 and 235) all use max(|L|, |R|). Its only zero
is L = R = 0. Prove this in Lean and test equal nonzero positive
and negative traces too. The main function at line 730 has no driver.

## Numerical gates

Use M = 1, N = 32, 64, 128 and number of steps ceil(2 N T / 0.3).
Use exact initial cell averages and test all of the following cases.

- Use sin(2πx) and sin(2πy) at T = 0.30. Compare with the line solver
  at the same step count. Require a maximum difference ≤ 1e−11.
- Use sin(2π(x+y)) at T = 0.04. Compute smooth cell averages independently
  from characteristics with speed 2u in x+y and quadrature with a refinement
  check. Require
  mean absolute error to decrease with order ≥ 1.4 on the last refinement.
- Use sin(2π(x−y)), a stationary solution, at T = 0.1. Require decreasing
  mean absolute error and final order ≥ 1.3.
- Use a mixed field and a discontinuous square patch at T = 0.1.
  Check against a separate conservative numerical flux implementation.
  Include zero, constants, negative velocity and wraparound probes.

Use periodic boundaries above. Include open and mixed axes with
smooth monotone profiles and both signs of net transfer. Check every
step against a separate physical mass balance with both stage fluxes.
For the mixed field use a positive offset and amplitudes that keep
all states within [1/8, 7/8], with dependence on both axes. Include
a separate sign-changing mixed field for correctness.

Reject nonfinite outputs, any range overshoot, periodic mean drift or open mass
residual above 1e−11,
and any cross-method maximum error above 1e−10. Compare one-step
results to a separate rational stencil test with nonzero slopes and
wraparound, including deliberate sign, neighbor and volume errors.
Check initial data and all steps on both implementations before timing.

## Timing

If the checks pass, measure full solves on the mixed field and patch
at N = 64 and 128. Use two independent runs with at least 20 balanced,
randomized pairs each. Use distinct matched inputs, one thread and
one binary. Also run a separate unguarded public comparison on the
strictly positive mixed field after checking every stage and trace
for positive lower bounds. Preserve the guarded comparison. Inspect
the disassembly for every timed implementation. Require no function
calls in the inner stencil loops. Include setup, allocation, evolution and a full field
write to caller memory on both sides. Give each path equal warm-up with separate data. Exclude input
generation and result checking equally. Validate every timed pair and
keep all raw durations, step counts and failures. Publish paired medians
and 95% paired bootstrap intervals, with separate medians for each
execution order to expose allocation and page fault effects.
Label any inconsistent ordering inconclusive. Do not claim a speed ratio for Lanyon's hosted solver.

### Decision rule

Use 24 pairs per condition and process, with 12 in each order. Include
a warm-up for each method and condition with separate data. Shuffle
pairs with a fixed seed per process. Reuse the same input and output
addresses within each pair and touch both just before each solve. Write
a nonfinite sentinel into each output cell before the timer starts.
Check the input digest and the output against a separate untimed pass.

Use the ratio of public time to CK time for each pair. Compute the
median and a percentile interval from 10,000 paired bootstrap resamples,
stratified by order. Require both process intervals and the four order
medians to exceed 1.02 for a CK win. Use the reciprocal threshold for a
public win. Call the result a match only if both intervals and all four
order medians stay within the band. Otherwise report it as inconclusive.
These intervals describe the two local runs. The study does not estimate
uncertainty across machines.

### Failure policy and scope

Freeze one shared library before measurements and verify its digest
in both processes. Each verdict applies only to this binary and host.
Report six separate decisions. Do not pool them or infer a ranking for
other builds. Keep every duration. If any timed pair fails validation,
stop the campaign, retain the partial data and give no timing verdict
for any condition. Do not exclude pairs or rerun a timed campaign
to replace its results. A failed correctness check before timing
prevents measurement until the cause is resolved and documented.
