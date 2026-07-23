import CourantKernel.FloatBridge

open CourantKernel
open CourantKernel.SignedUpwind
open CourantKernel.FloatBridge

noncomputable section

-- Exact type pins for all R8 targets, copied verbatim from the signed R8 v1 bundle.
-- The R8 rounding-model structure and the computed-update definitions are pinned first,
-- then the fourteen public theorem types.

-- Definitions (structure + key defs).
example : (ℝ → ℝ) → ℝ → ℝ → Prop := @RelativeRoundAt
example : Type := RoundingModel
example : ℕ → ℝ → ℝ := gamma
example : ℝ := binary64UnitRoundoff
example : RoundingModel → ℝ → ℝ → ℝ → ℝ → ℝ := @flCombine
example : ∀ {G : PeriodicGrid}, RoundingModel → ℝ →
    PeriodicGrid.State G → PeriodicGrid.Cell G → ℝ := @flUpdate
example : ∀ {G : PeriodicGrid}, RoundingModel → ℝ →
    PeriodicGrid.State G → PeriodicGrid.Cell G → ℝ := @flUpdateRoundedW0

-- Definition bodies pin the computed-update content (the exact flop structure), not just types.
-- Without these, `flUpdate`'s body could be silently changed (e.g. to exact arithmetic) while every
-- type pin still passed, voiding the "this is what the machine computes" meaning of the R8 claim.
example (fl : ℝ → ℝ) (u x : ℝ) :
    RelativeRoundAt fl u x = ∃ δ : ℝ, |δ| ≤ u ∧ fl x = x * (1 + δ) := rfl
example (k : ℕ) (u : ℝ) : gamma k u = (k : ℝ) * u / (1 - (k : ℝ) * u) := rfl
example : binary64UnitRoundoff = 1 / (2 : ℝ) ^ 53 := rfl
example (R : RoundingModel) (w0 w1 x y : ℝ) :
    flCombine R w0 w1 x y = R.fl (R.fl (w0 * x) + R.fl (w1 * y)) := rfl
example {G : PeriodicGrid} (R : RoundingModel) (ν : ℝ)
    (v : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    flUpdate R ν v j = flCombine R (1 - ν) ν (v j) (v (j - 1)) := rfl
example {G : PeriodicGrid} (R : RoundingModel) (ν : ℝ)
    (v : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    flUpdateRoundedW0 R ν v j = flCombine R (R.fl (1 - ν)) ν (v j) (v (j - 1)) := rfl

-- Theorem type pins.
example : 0 < binary64UnitRoundoff := binary64UnitRoundoff_pos
example : 2 * binary64UnitRoundoff < 1 := binary64_two_mul_lt_one
example : 3 * binary64UnitRoundoff < 1 := binary64_three_mul_lt_one
example : ∀ {u δ₁ δ₂ : ℝ} (_h1 : |δ₁| ≤ u) (_h2 : |δ₂| ≤ u),
    |(1 + δ₁) * (1 + δ₂) - 1| ≤ 2 * u + u ^ 2 :=
  @two_factor_error_le
example : ∀ {u δ₁ δ₂ δ₃ : ℝ} (_h1 : |δ₁| ≤ u) (_h2 : |δ₂| ≤ u) (_h3 : |δ₃| ≤ u),
    |(1 + δ₁) * (1 + δ₂) * (1 + δ₃) - 1| ≤ 3 * u + 3 * u ^ 2 + u ^ 3 :=
  @three_factor_error_le
example : ∀ (u : ℝ) (_hu : 0 ≤ u) (_hsmall : 2 * u < 1),
    2 * u + u ^ 2 ≤ gamma 2 u :=
  @two_factor_le_gamma
example : ∀ (u : ℝ) (_hu : 0 ≤ u) (_hsmall : 3 * u < 1),
    3 * u + 3 * u ^ 2 + u ^ 3 ≤ gamma 3 u :=
  @three_factor_le_gamma
example : ∀ {ν U x y : ℝ} (_hν0 : 0 ≤ ν) (_hν1 : ν ≤ 1) (_hx : |x| ≤ U) (_hy : |y| ≤ U),
    (1 - ν) * |x| + ν * |y| ≤ U :=
  @convex_two_abs_le
example : ∀ (R : RoundingModel) (w0 w1 x y : ℝ),
    |flCombine R w0 w1 x y - (w0 * x + w1 * y)|
      ≤ (2 * R.unitRoundoff + R.unitRoundoff ^ 2) * (|w0 * x| + |w1 * y|) :=
  @flCombine_error_le
example : ∀ {G : PeriodicGrid} (R : RoundingModel) (ν : ℝ)
    (_hν0 : 0 ≤ ν) (_hν1 : ν ≤ 1) (_hsmall : 2 * R.unitRoundoff < 1)
    (v : PeriodicGrid.State G) (j : PeriodicGrid.Cell G),
    |flUpdate R ν v j - ((1 - ν) * v j + ν * v (j - 1))|
      ≤ gamma 2 R.unitRoundoff * ((1 - ν) * |v j| + ν * |v (j - 1)|) :=
  @flUpdate_error_weighted
example : ∀ {G : PeriodicGrid} (R : RoundingModel) (ν U : ℝ)
    (_hν0 : 0 ≤ ν) (_hν1 : ν ≤ 1) (_hsmall : 2 * R.unitRoundoff < 1)
    (v : PeriodicGrid.State G) (_hv : ∀ i, |v i| ≤ U) (j : PeriodicGrid.Cell G),
    |flUpdate R ν v j - ((1 - ν) * v j + ν * v (j - 1))| ≤ gamma 2 R.unitRoundoff * U :=
  @flUpdate_error_le
example : ∀ {G : PeriodicGrid} (R : RoundingModel) (a dt dx ν U : ℝ)
    (_ha : 0 < a) (_hCFL : CFL a dt dx) (_hν : ν = courant a dt dx)
    (_hsmall : 2 * R.unitRoundoff < 1)
    (v : PeriodicGrid.State G) (_hv : ∀ i, |v i| ≤ U) (j : PeriodicGrid.Cell G),
    |flUpdate R ν v j - update a dt dx v j| ≤ gamma 2 R.unitRoundoff * U :=
  @flUpdate_error_le_update
example : ∀ {G : PeriodicGrid} (R : RoundingModel) (ν U : ℝ)
    (_hν0 : 0 ≤ ν) (_hν1 : ν ≤ 1) (_hsmall : 3 * R.unitRoundoff < 1)
    (v : PeriodicGrid.State G) (_hv : ∀ i, |v i| ≤ U) (j : PeriodicGrid.Cell G),
    |flUpdateRoundedW0 R ν v j - ((1 - ν) * v j + ν * v (j - 1))| ≤ gamma 3 R.unitRoundoff * U :=
  @flUpdateRoundedW0_error_le
example : ∀ {G : PeriodicGrid} (R : RoundingModel) (a dt dx ν U : ℝ)
    (_ha : 0 < a) (_hCFL : CFL a dt dx) (_hν : ν = courant a dt dx)
    (_hsmall : 3 * R.unitRoundoff < 1)
    (v : PeriodicGrid.State G) (_hv : ∀ i, |v i| ≤ U) (j : PeriodicGrid.Cell G),
    |flUpdateRoundedW0 R ν v j - update a dt dx v j| ≤ gamma 3 R.unitRoundoff * U :=
  @flUpdateRoundedW0_error_le_update

end
