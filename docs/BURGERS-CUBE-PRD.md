# Test generated Burgers kernels on periodic cubes

Use the [pinned three-dimensional functions](https://github.com/lanyonai/BurgersEquation/blob/dd9b081228ea598daa1a097726a84246f94c075d/implementations/inviscid_burgers_3d.c).
Solve the inviscid scalar equation with flux u²/2 in each direction on
the periodic unit cube. This is a local component substitution experiment.
Use the [planar protocol](BURGERS-PLANE-PRD.md) with these changes.

## Proof and generation

Generate each directional term from the same stencil description.
Keep the minmod slopes, signed fluctuations, within-cell flux changes
and unsplit SSPRK2 stages. Prove that each real Euler stage equals the
mean of three line stages at triple scale. Prove range and periodic
mass preservation through any list of steps when 3 M Δt/Δx ≤ 1/3,
|u| ≤ M initially and Δt ≥ 0. Prove reduction to a single active
axis. At the pinned revision, lines 278, 281, 300, 303, 322 and
325 all divide by max(|L|, |R|). Check those sites against the pin.
Use the Lean theorem `localSpeed_eq_zero_iff` for all three axes. It
proves this denominator vanishes exactly when L = R = 0.
Use the line fluctuation identity to prove the real division-free
expression for every axis, including the guarded zero pair.
Treat C evaluation and binary64 rounding separately.

## Accuracy

Use M = 1 on N = 16, 32 and 64. Set the step counts with integer
arithmetic. Use 3N at T = 0.30, N at T = 0.1 and N/4 at T = 0.025.
Use exact initial cell averages for these tests.

- Run sin(2πx), sin(2πy) and sin(2πz) to T = 0.30.
  Require agreement with the line solver within 10⁻¹¹ in maximum norm.
- Use sin(2π(x+y+z)) at T = 0.025. Compare against independent
  characteristic integration with speed 3u using tensor quadrature.
  Require a reference change below 10⁻¹¹ when doubling quadrature order.
  Check sin(2π(x+y−2z)) as a stationary solution at T = 0.1.
  Require decreasing mean errors and last orders ≥ 1.3 on both tests.
- Use 0.5 + 0.125(sin(2πx) + cos(2πy) + sin(4πz)) and a unit
  patch on [1/4,1/2)³ at T = 0.1. Compare CK and the guarded public
  paths against an independent conservative implementation. Include
  zero, negative, constant, seam and small-grid tests with repeated
  neighbors. Require maximum final differences ≤ 10⁻¹¹, mean drift
  and range excess ≤ 10⁻¹². Check each stage for finiteness and range.
- Add the signed field 0.25 sin(2πx) − 0.375 cos(4πy) + 0.125 sin(6πz)
  at T = 0.1 to the conservative checks. On N = 1, 2, 3 and 5 also
  check one unsplit two-stage step against independently evaluated
  rational fluxes on signed dyadic stencils at Δt/Δx = 1/16.
  Require maximum error ≤ 10⁻¹².
- Probe raw zero pairs separately on each axis. Permit only the
  zero-zero guard on the guarded path. Require raw agreement with
  the guarded path on the positive mixture. A mismatch blocks timing.

## Timing

Use N = 32 and 64 for the positive mixture and patch at T = 0.1. Compare both
with guarded public functions. Also compare the positive mixture
with the original raw functions. Require the same public pin digest,
layout, allocations, traversal, time integration, step count and flags.
Apply the complete planar timing, decision and failure rules, including
two processes, 24 balanced pairs per condition in each, separate warm-up
data and one fixed binary. Record assembly, toolchain, machine, system
load and all trials. Reuse the same addresses within each pair.
Never reuse computed solutions. For pair index j from 0 through 23,
translate both prescribed fields periodically by (j,3j,5j) cells
before the paired solves. Use the same input bytes in each pair.
Use shift (25,75,125) for warm-up. Check these translated fields
against their unshifted outputs after reversing the translation.
Use the same maximum error threshold as for the conservative checks. Report all six local
decisions separately. Keep measurements separate from hosted performance.
