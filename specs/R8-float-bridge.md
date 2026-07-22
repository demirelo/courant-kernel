# R8 floating-point bridge specification

**Bundle:** the exact R8 v1 declaration bundle is
[`R8-STATEMENTS-v1.txt`](R8-STATEMENTS-v1.txt), SHA-256 pinned in
`tools/check_repo_contracts.py`. Its fourteen theorem targets, together with the
`RoundingModel` structure and the `RelativeRoundAt`/`gamma`/`binary64UnitRoundoff`/
`flCombine`/`flUpdate`/`flUpdateRoundedW0` definitions, are implemented locally in
`CourantKernel/FloatBridge.lean` (namespace `CourantKernel.FloatBridge`).
**Definition boundary:** R8 introduces the rounding-model structure and the computed-update
definitions above; it reuses the R2 signed-upwind step `SignedUpwind.update` and
`courant`/`CFL` verbatim (frozen in `R2-STATEMENTS-v3.txt`).
**Source boundary:** the headline theorems tie the computed update to the already-certified
exact-real step via `SignedUpwind.update_of_nonnegativeVelocity` and `courant_nonnegative`
(frozen in R2). The `(1+δ)` relative rounding contract is project-original and cites no
external solver; it is an **assumption**, not a theorem about any concrete float type.

This is the first result in the library that says anything about floating-point execution.
It is a **conditional** forward rounding-error bound for **one** signed-upwind step (`a > 0`)
evaluated as two rounded multiplications then one rounded addition, stated under the standard
Higham `(1+δ)` relative rounding model as a hypothesis over `ℝ`. The computed result differs
from the exact-real update at a cell by at most `γ₂(u)·U` for exactly prepared weights, and by
at most `γ₃(u)·U` for the variant that rounds the `1 − ν` weight at runtime.

## Definitions

R8 adds a rounding oracle and the computed-update evaluation order a real code uses, over a
periodic grid \(G\) with \(N>0\) cells and the R2 signed-upwind forward-Euler step
`update a dt dx`:

- `RelativeRoundAt fl u x` is Higham's relative-error predicate \(fl(x) = x(1+\delta)\),
  \(|\delta|\le u\), at one exact real argument.
- `RoundingModel` bundles a rounding function `fl`, a positive `unitRoundoff`, and the
  **assumed** contract `round_spec` that `fl` satisfies `RelativeRoundAt` at every argument.
- `gamma k u = k·u / (1 − k·u)` is Higham's \(\gamma_k\).
- `binary64UnitRoundoff = 2⁻⁵³` is the binary64 round-to-nearest unit roundoff.
- `flCombine R w0 w1 x y = R.fl (R.fl (w0*x) + R.fl (w1*y))` is two rounded multiplications
  then one rounded addition.
- `flUpdate R ν v j = flCombine R (1-ν) ν (v j) (v (j-1))` is the computed one-step update with
  exactly prepared weights (3 flops).
- `flUpdateRoundedW0 R ν v j = flCombine R (R.fl (1-ν)) ν (v j) (v (j-1))` also rounds `1-ν` at
  runtime (center path: three roundings).

## Statement identities

- **SQ-R8-01/02/03 `binary64UnitRoundoff_pos`, `binary64_two_mul_lt_one`,
  `binary64_three_mul_lt_one`.** The concrete binary64 unit roundoff `2⁻⁵³` is positive and
  satisfies `2u < 1` and `3u < 1`, so the abstract bounds specialize to binary64.
- **SQ-R8-04 `two_factor_error_le`.** Two `(1+δ)` factors compose with error
  \(|(1+\delta_1)(1+\delta_2)-1| \le 2u+u^2\).
- **SQ-R8-05 `three_factor_error_le`.** Three factors compose with error
  \(\le 3u+3u^2+u^3\).
- **SQ-R8-06/07 `two_factor_le_gamma`, `three_factor_le_gamma`.** Those polynomial errors are
  dominated by \(\gamma_2\) resp. \(\gamma_3\) when \(2u<1\) resp. \(3u<1\).
- **SQ-R8-08 `convex_two_abs_le`.** Convexity: \((1-\nu)|x|+\nu|y| \le U\) for \(0\le\nu\le1\),
  \(|x|,|y|\le U\).
- **SQ-R8-09 `flCombine_error_le`.** Core combine bound: the 3-flop combine deviates from the
  exact weighted sum by at most \((2u+u^2)(|w_0 x|+|w_1 y|)\), for arbitrary weights.
- **SQ-R8-10 `flUpdate_error_weighted`.** Prepared-weight one-step bound, weighted form:
  \(\le \gamma_2(u)\,((1-\nu)|v_j|+\nu|v_{j-1}|)\) (needs \(0\le\nu\le1\), \(2u<1\)).
- **SQ-R8-11 `flUpdate_error_le`.** The same in terms of a sup bound \(U\): \(\le \gamma_2(u)\,U\).
- **SQ-R8-12 `flUpdate_error_le_update`.** **Headline**: for \(0<a\), `CFL a dt dx`,
  \(\nu = \) `courant a dt dx`, \(2u<1\), \(\forall i,|v_i|\le U\), the computed prepared-weight
  step differs from the certified exact-real `SignedUpwind.update` by at most \(\gamma_2(u)\,U\).
- **SQ-R8-13 `flUpdateRoundedW0_error_le`.** Runtime-`1−ν` variant: the center path carries
  three roundings, giving \(\le \gamma_3(u)\,U\) (needs \(3u<1\)).
- **SQ-R8-14 `flUpdateRoundedW0_error_le_update`.** The runtime-`1−ν` variant tied to the
  certified exact-real `SignedUpwind.update`, \(\le \gamma_3(u)\,U\).

## Constant boundary

For binary64 (\(u = 2^{-53}\)), \(\gamma_2(2^{-53}) = 2^{-52}/(1-2^{-52}) = 1/(2^{52}-1)
\approx 2.22\cdot10^{-16}\), and \(\gamma_3 \approx 3u\). The certified per-cell bounds are
\(\gamma_2(u)\,U\) for the exactly-prepared-weight path and \(\gamma_3(u)\,U\) for the
runtime-`1−ν` path, where \(U\) is any sup bound on the state. These constants are copied
verbatim from `FloatBridge.lean` into `R8-STATEMENTS-v1.txt`.

## Hypothesis boundary

Every headline theorem assumes:

- a `RoundingModel R` whose `round_spec` holds — i.e. the **assumed** `(1+δ)` relative rounding
  contract with unit roundoff `R.unitRoundoff` at every real argument (round-to-nearest);
- \(0 \le \nu \le 1\), delivered by \(0<a\), `CFL a dt dx`, and \(\nu = \) `courant a dt dx`;
- the smallness condition \(2u<1\) (γ₂ path) resp. \(3u<1\) (γ₃ path);
- a uniform sup bound \(\forall i,\,|v_i| \le U\) on the state.

## Certified claim boundary

The R8 result certifies a **conditional, one-step forward rounding-error bound**: under any
real-valued rounding oracle satisfying Higham's relative-error model with unit roundoff `u`
(and `2⁻⁵³` in particular), the specified 3-flop evaluation of one signed-upwind step
(\(a>0\), \(\nu = \) `courant a dt dx`) differs from the exact prepared-weight update
`SignedUpwind.update` at a cell by at most \(\gamma_2(u)\,U\); the runtime-`1−ν` variant by at
most \(\gamma_3(u)\,U\). Every step of the reasoning is machine-checked over exact reals.

The exhaustive list of what these certificates do **not** claim:

- the `(1+δ)` rounding property is an **assumption**, not a theorem about Lean's native
  `Float`, Mathlib's `FP.Float`, the compiler, or hardware; no bit-level IEEE-754
  correspondence and no generated-code conformance is established;
- \(\nu\) is treated as an **exact real input**; the coefficient pipeline that produces \(\nu\)
  from \(a, dt, dx\) is not modeled as rounded, and neither is the conversion of the input
  state \(v\);
- weights are either **exact** (γ₂ path, `w₀ = 1−ν`, `w₁ = ν`) or the single `1−ν` weight is
  **rounded** at runtime (γ₃ path); no other weight-preparation order is covered;
- **no overflow, underflow, subnormal, NaN, or Inf** behavior is modeled; the model is pure
  relative rounding with no absolute (η) term;
- **round-to-nearest** is assumed via the symmetric \(|\delta|\le u\) bound; no directed
  rounding mode is covered;
- **a single step only** — there is no multi-step accumulation, no time-stepping, and no
  end-to-end solver error;
- **no accumulation across cells or steps**; the bound is per-cell for one update;
- only the two-multiplication-then-add **evaluation order** is covered; no flux-form
  evaluation, FMA, or reassociation is treated;
- only the \(a>0\) branch is tied to `SignedUpwind.update`; the \(a<0\) mirror is deferred;
- no C or IEEE-754 conformance, and no claim that any concrete `Float` type inhabits the
  `RoundingModel` contract. A concrete witness (`fl = id`) is provided in the acceptance tests
  only to establish that the theorems are **non-vacuous**, not that binary64 satisfies the
  model bit-for-bit.
