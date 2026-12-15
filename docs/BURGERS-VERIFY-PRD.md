# Verify the Burgers finite-volume solver

## Match the existing numerical method

Use the [native stepper](../solver/burgers.c) and its
[spatial update](../solver/burgers_spatial.h) unchanged. Apply the
[original test schedules](BURGERS-PRD.md) for a periodic sine wave before
and after shock formation and an open pulse before and after the first
interaction of the shock and the rarefaction fan. The
[published cases](https://lanyon.ai/research/nonlinear-benchmarking/)
motivate these tests. The grid sizes, time schedule and test thresholds
belong to this local study.

## Exact arithmetic

Represent the grid by cyclic indices. For open boundaries, cut the face
between the last and first cells. Use zero differences across that face
in the minmod slopes, zero incoming waves there and no term there in the
total variation. This implements copied endpoint values. Retain the
within-cell flux change on every cell.

Write the cell jump as d and the minmod slopes on either side of a face
as a d and b d. Use zero ratios at a zero jump. Bound a and b between
zero and one. The reconstructed jump is h d with h = 1 − (a+b)/2.
For traces L and R, use the secant speed z = (L+R)/2 and local wave
speed α = max(|L|, |R|). Bound both speeds using a bound M on the
absolute cell values. Account for the flux change inside each cell by
the identity f(u+s/2) − f(u−s/2) = u s, where f(u) = u²/2.

Use the following coefficients on an active face between i and i+1.

- C = (α−z)h/2 + max(−uᵢ,0) a
- D = (α+z)h/2 + max(uᵢ₊₁,0) b

Both coefficients vanish across the cut. Show that the Euler stage
equals uᵢ + (Δt/Δx)(Cᵢ dᵢ − Dᵢ₋₁ dᵢ₋₁). Prove nonnegativity and
bounds sufficient for nonincreasing variation and preservation of the
input range under (Δt/Δx) M ≤ 1/3. Prove the variation and range results
through both Euler stages, the half blend and repeated complete steps.
Use the same speed bound at the intermediate stage and justify that use.

Prove the mass balance for the Euler stage and the full SSPRK2 update.
For periodic boundaries, the total stays constant. For open boundaries,
multiply each net physical flux by half the step duration and sum over
both stages. Accumulate the transfers over time. Use Δx times the sum
of all cell averages for physical mass. Require Δx > 0.

## Native execution

Replay the finite binary64 operations independently in Lean Float with
fast math and FP contraction disabled in both builds. Run all four cases
on 64, 128, 256 and 512 cells. Check the native step schedule independently.
The requested CFL limit is 0.3. The stored scale can round slightly above
that nominal ratio for M = 1. Compare the exact rational product of the
stored binary64 scale and M against 1/3. Treat the Lean Float replay as
a test. Keep C operand order and disable fused multiply-add contraction.
Compare every completed step, its boundary transfer, the final field and
the accumulated transfer against the complete native solve. Record the
sign of zero separately if necessary. Require exact bit equality on
all other finite outputs. Exercise nonzero inflow and outflow, stationary
and signed inputs, reversed gradients, endpoint changes and altered
records. Bind solver, fixture and replay sources to the evidence.

The real proofs cover the discrete method. The replay covers the recorded
inputs and builds. Neither establishes entropy convergence, compiler
correctness or hosted benchmark parity. Do not infer speed from the replay.
