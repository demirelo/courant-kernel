# R10 · Signed upwind under grid refinement

[Seven theorem statements](R10-STATEMENTS-v1.txt) extend R2, R6, R7 and R9.
The [signature tests](../Tests/R10Signatures.lean) check their types.

## Discretization

Take a periodic grid with positive spacing Δx and nonnegative step Δt.
Set ν = |a| Δt / Δx and assume ν ≤ 1. Let f be C² on ℝ, periodic with
period N Δx, with |f″| ≤ M. Let wₙ sample f(x − a n Δt) at the grid points.
For any starting state v and any real velocity a, the exact upwind map U satisfies

    ‖Uⁿ v − wₙ‖∞ ≤ ‖v − w₀‖∞ + (M/2)(1 − ν)|a|(n Δt) Δx.

The two functions M x²/2 ± f(x) are convex. Apply both chord inequalities at
x + ν d, with d equal to +Δx or −Δx according to the upwind direction.
This bounds each local error by (M/2)ν(1 − ν) Δx². Quadratics attain the
scalar interpolation bound. This example makes no sharpness claim for the
accumulated error on periodic data.

The generic lemma `GridOperator.iterate_error_le` adds at most n τ to the
initial error for any nonexpansive map whose one-step defect is at most τ.
R2 supplies nonexpansiveness for signed upwind. When v = w₀, the new bound
vanishes at ν = 1 and at zero velocity or zero time step.

## Limit

Let the grids, spacings, time steps and step counts vary with k. Keep f, a and
M fixed. Each grid must satisfy the hypotheses above. Assume Δxₖ → 0 and
nₖ Δtₖ ≤ T for some common T. With exact initial samples, the sup error tends
to zero by comparison with (M/2)|a| T Δxₖ. Each comparison uses the exact
solution at that grid's elapsed time. A common final time is a special case.

[The sine test](../Tests/R10Refinement.lean) uses k + 1 cells on a period of
2π, a = −1, Δt = Δx/2 and k + 1 steps. The final time is π on every grid.

## Modeled arithmetic

For a > 0, R9 gives the extra term ((1 + γ₂(u))ⁿ − 1) ‖v‖∞ for the computed
trajectory starting at v. The triangle inequality adds it to the first bound.
This assumes the R8 relative rounding model, 2u < 1 and exact stencil weights.
The term can grow with n at fixed precision. Only the exact-real result
establishes convergence. Hardware behavior remains outside the model.
