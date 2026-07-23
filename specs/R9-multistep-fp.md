# R9 — multi-step floating-point error bound (informal spec)

Signed bundle: [`R9-STATEMENTS-v1.txt`](R9-STATEMENTS-v1.txt).
Module: [`CourantKernel/FloatBridgeMultiStep.lean`](../CourantKernel/FloatBridgeMultiStep.lean).
Depends on: R8 (`flUpdate_error_le_update`), R2 (`update_supNormNonexpansive`,
`update_global_range`).

## Statement questions

- **SQ-R9-01** (`update_supNorm_le`) — one exact-real `update` step does not increase
  the sup norm: `‖update a Δt Δx w‖∞ ≤ ‖w‖∞` under CFL. (Single-state nonexpansiveness,
  from the range contract; the operator fixes `0` and is a convex combination.)
- **SQ-R9-02** (`iteratedUpdate_supNorm_le`) — the exact-real trajectory never exceeds
  the initial sup norm: `‖(update a Δt Δx)^[n] v₀‖∞ ≤ ‖v₀‖∞`.
- **SQ-R9-03** (`flUpdate_iterate_error_le`, **headline**) — under the assumed `(1+δ)`
  binary64 rounding model (`RoundingModel R`, `2u < 1`), for `a > 0`, CFL, and
  `ν = courant a Δt Δx`:
  `‖(flUpdate R ν)^[n] v₀ − (update a Δt Δx)^[n] v₀‖∞ ≤ ((1 + γ₂(u))ⁿ − 1)·‖v₀‖∞`,
  where `γ₂(u) = 2u/(1−2u)`. For small `γ₂` this is `≈ n·γ₂·‖v₀‖∞`.

## Method

Lax-style composition of the R8 *local* one-step rounding error with R2 *stability*:

```
e_{n+1} = (T wₙ − S wₙ) + (S wₙ − S sₙ)        S = update, T = flUpdate, wₙ = Tⁿv₀
‖e_{n+1}‖∞ ≤ γ₂‖wₙ‖∞ (R8) + ‖eₙ‖∞ (R2 nonexpansive)
‖wₙ‖∞ ≤ ‖sₙ‖∞ + ‖eₙ‖∞ ≤ ‖v₀‖∞ + ‖eₙ‖∞ (SQ-R9-02 + triangle)
⇒ ‖e_{n+1}‖∞ ≤ (1+γ₂)‖eₙ‖∞ + γ₂‖v₀‖∞,  e₀ = 0
⇒ ‖eₙ‖∞ ≤ ((1+γ₂)ⁿ − 1)‖v₀‖∞.
```

## Claim boundary

- **Conditional** on the `(1+δ)` model — an assumed real-arithmetic contract, NOT a
  theorem about Lean `Float` / IEEE-754 / hardware.
- **Computed-vs-exact-scheme**, not computed-vs-true-PDE. Composing with R6/R7 would
  give computed-vs-true-solution, but only under the model; that composition is a
  remark, not a signed theorem.
- Scope `a > 0` (inherits R8). Signed `a` is a future extension.
- No new numerical-analysis mathematics; a machine-checked accumulation result.

Project extension (no upstream driver); see [`SOURCE-MAP.md`](SOURCE-MAP.md).
