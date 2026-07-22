import CourantKernel.Upwind

/-!
# R8 — floating-point bridge: one-step forward rounding-error bound

The first result in this library that says anything about floating-point execution.
It is a **conditional** bound under the standard Higham `(1+δ)` relative rounding
model, stated as a hypothesis over `ℝ`. It is NOT a theorem about Lean's native
`Float`, Mathlib's `FP.Float`, the compiler, or hardware: the `(1+δ)` property is an
assumed real-arithmetic contract. See `docs/REAL-VS-FLOAT.md` for the exact boundary.

For one signed-upwind step (`a > 0`) evaluated as two rounded multiplications then one
rounded addition, the computed result differs from the exact-real update at a cell by at
most `γ₂(u)·‖v‖∞ = ‖v‖∞/(2⁵²−1)` for binary64 (`u = 2⁻⁵³`). A variant rounds the
`1 − ν` weight at runtime, giving `γ₃(u)·‖v‖∞`.
-/

namespace CourantKernel
namespace FloatBridge

open SignedUpwind

noncomputable section

variable {G : PeriodicGrid}

/-- Higham's standard relative rounding at one exact real argument:
`fl x = x·(1+δ)` with `|δ| ≤ u`. -/
def RelativeRoundAt (fl : ℝ → ℝ) (u x : ℝ) : Prop :=
  ∃ δ : ℝ, |δ| ≤ u ∧ fl x = x * (1 + δ)

/-- An abstract binary64 rounding oracle. The `round_spec` field is an ASSUMED
real-arithmetic contract, not a theorem about any concrete float type. -/
structure RoundingModel where
  fl : ℝ → ℝ
  unitRoundoff : ℝ
  unitRoundoff_pos : 0 < unitRoundoff
  round_spec : ∀ x : ℝ, RelativeRoundAt fl unitRoundoff x

/-- Higham's `γ_k = k·u / (1 − k·u)`. -/
def gamma (k : ℕ) (u : ℝ) : ℝ := (k : ℝ) * u / (1 - (k : ℝ) * u)

/-- The binary64 round-to-nearest unit roundoff `2⁻⁵³`. -/
def binary64UnitRoundoff : ℝ := 1 / (2 : ℝ) ^ 53

theorem binary64UnitRoundoff_pos : 0 < binary64UnitRoundoff := by
  unfold binary64UnitRoundoff; positivity

theorem binary64_two_mul_lt_one : 2 * binary64UnitRoundoff < 1 := by
  unfold binary64UnitRoundoff; norm_num

theorem binary64_three_mul_lt_one : 3 * binary64UnitRoundoff < 1 := by
  unfold binary64UnitRoundoff; norm_num

/-- Two rounded multiplications followed by one rounded addition. -/
def flCombine (R : RoundingModel) (w0 w1 x y : ℝ) : ℝ :=
  R.fl (R.fl (w0 * x) + R.fl (w1 * y))

/-- Computed one-step update with exactly prepared weights `w₀ = 1−ν`, `w₁ = ν` (3 flops). -/
def flUpdate (R : RoundingModel) (ν : ℝ)
    (v : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) : ℝ :=
  flCombine R (1 - ν) ν (v j) (v (j - 1))

/-- Variant where `1.0 − ν` is also rounded at runtime (center path: 3 roundings). -/
def flUpdateRoundedW0 (R : RoundingModel) (ν : ℝ)
    (v : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) : ℝ :=
  flCombine R (R.fl (1 - ν)) ν (v j) (v (j - 1))

/-! ## Algebraic error lemmas -/

theorem two_factor_error_le {u δ₁ δ₂ : ℝ} (h1 : |δ₁| ≤ u) (h2 : |δ₂| ≤ u) :
    |(1 + δ₁) * (1 + δ₂) - 1| ≤ 2 * u + u ^ 2 := by
  have e : (1 + δ₁) * (1 + δ₂) - 1 = δ₁ + δ₂ + δ₁ * δ₂ := by ring
  rw [e]
  have hu : 0 ≤ u := le_trans (abs_nonneg _) h1
  have t1 := abs_add_le (δ₁ + δ₂) (δ₁ * δ₂)
  have t2 := abs_add_le δ₁ δ₂
  have t3 : |δ₁ * δ₂| ≤ u * u := by
    rw [abs_mul]; exact mul_le_mul h1 h2 (abs_nonneg _) hu
  nlinarith [t1, t2, t3, h1, h2]

theorem three_factor_error_le {u δ₁ δ₂ δ₃ : ℝ}
    (h1 : |δ₁| ≤ u) (h2 : |δ₂| ≤ u) (h3 : |δ₃| ≤ u) :
    |(1 + δ₁) * (1 + δ₂) * (1 + δ₃) - 1| ≤ 3 * u + 3 * u ^ 2 + u ^ 3 := by
  have e : (1 + δ₁) * (1 + δ₂) * (1 + δ₃) - 1
      = (δ₁ + δ₂ + δ₃) + (δ₁ * δ₂ + δ₁ * δ₃ + δ₂ * δ₃) + δ₁ * δ₂ * δ₃ := by ring
  rw [e]
  have hu : 0 ≤ u := le_trans (abs_nonneg _) h1
  have a1 := abs_add_le ((δ₁ + δ₂ + δ₃) + (δ₁ * δ₂ + δ₁ * δ₃ + δ₂ * δ₃)) (δ₁ * δ₂ * δ₃)
  have a2 := abs_add_le (δ₁ + δ₂ + δ₃) (δ₁ * δ₂ + δ₁ * δ₃ + δ₂ * δ₃)
  have a3 := abs_add_le (δ₁ + δ₂) δ₃
  have a4 := abs_add_le δ₁ δ₂
  have a5 := abs_add_le (δ₁ * δ₂ + δ₁ * δ₃) (δ₂ * δ₃)
  have a6 := abs_add_le (δ₁ * δ₂) (δ₁ * δ₃)
  have m1 : |δ₁ * δ₂| ≤ u * u := by rw [abs_mul]; exact mul_le_mul h1 h2 (abs_nonneg _) hu
  have m2 : |δ₁ * δ₃| ≤ u * u := by rw [abs_mul]; exact mul_le_mul h1 h3 (abs_nonneg _) hu
  have m3 : |δ₂ * δ₃| ≤ u * u := by rw [abs_mul]; exact mul_le_mul h2 h3 (abs_nonneg _) hu
  have m4 : |δ₁ * δ₂ * δ₃| ≤ u * u * u := by
    rw [abs_mul, abs_mul]
    exact mul_le_mul (mul_le_mul h1 h2 (abs_nonneg _) hu) h3 (abs_nonneg _) (by positivity)
  nlinarith [a1, a2, a3, a4, a5, a6, m1, m2, m3, m4, h1, h2, h3]

theorem two_factor_le_gamma (u : ℝ) (hu : 0 ≤ u) (hsmall : 2 * u < 1) :
    2 * u + u ^ 2 ≤ gamma 2 u := by
  have hden : 0 < 1 - 2 * u := by linarith
  rw [gamma]; push_cast; rw [le_div_iff₀ hden]
  nlinarith [sq_nonneg u, mul_nonneg (sq_nonneg u) hu]

theorem three_factor_le_gamma (u : ℝ) (hu : 0 ≤ u) (hsmall : 3 * u < 1) :
    3 * u + 3 * u ^ 2 + u ^ 3 ≤ gamma 3 u := by
  have hden : 0 < 1 - 3 * u := by linarith
  rw [gamma]; push_cast; rw [le_div_iff₀ hden]
  nlinarith [sq_nonneg u, mul_nonneg (sq_nonneg u) hu, mul_nonneg (mul_nonneg (sq_nonneg u) hu) hu]

theorem convex_two_abs_le {ν U x y : ℝ}
    (hν0 : 0 ≤ ν) (hν1 : ν ≤ 1) (hx : |x| ≤ U) (hy : |y| ≤ U) :
    (1 - ν) * |x| + ν * |y| ≤ U := by
  have hw0 : 0 ≤ 1 - ν := by linarith
  calc (1 - ν) * |x| + ν * |y|
      ≤ (1 - ν) * U + ν * U :=
        add_le_add (mul_le_mul_of_nonneg_left hx hw0) (mul_le_mul_of_nonneg_left hy hν0)
    _ = U := by ring

/-! ## The core combine bound and the one-step theorems -/

/-- Core: the 3-flop combine deviates from the exact weighted sum by at most
`(2u+u²)·(|w₀x| + |w₁y|)`, for arbitrary weights. -/
theorem flCombine_error_le (R : RoundingModel) (w0 w1 x y : ℝ) :
    |flCombine R w0 w1 x y - (w0 * x + w1 * y)|
      ≤ (2 * R.unitRoundoff + R.unitRoundoff ^ 2) * (|w0 * x| + |w1 * y|) := by
  obtain ⟨δ0, hδ0, e0⟩ := R.round_spec (w0 * x)
  obtain ⟨δ1, hδ1, e1⟩ := R.round_spec (w1 * y)
  obtain ⟨δ2, hδ2, e2⟩ := R.round_spec (R.fl (w0 * x) + R.fl (w1 * y))
  have hexpand : flCombine R w0 w1 x y - (w0 * x + w1 * y)
      = w0 * x * ((1 + δ0) * (1 + δ2) - 1) + w1 * y * ((1 + δ1) * (1 + δ2) - 1) := by
    simp only [flCombine]; rw [e2, e0, e1]; ring
  rw [hexpand]
  have h0 := two_factor_error_le hδ0 hδ2
  have h1 := two_factor_error_le hδ1 hδ2
  have c1 : |w0 * x * ((1 + δ0) * (1 + δ2) - 1)|
      ≤ |w0 * x| * (2 * R.unitRoundoff + R.unitRoundoff ^ 2) := by
    rw [abs_mul]; exact mul_le_mul_of_nonneg_left h0 (abs_nonneg _)
  have c2 : |w1 * y * ((1 + δ1) * (1 + δ2) - 1)|
      ≤ |w1 * y| * (2 * R.unitRoundoff + R.unitRoundoff ^ 2) := by
    rw [abs_mul]; exact mul_le_mul_of_nonneg_left h1 (abs_nonneg _)
  calc |w0 * x * ((1 + δ0) * (1 + δ2) - 1) + w1 * y * ((1 + δ1) * (1 + δ2) - 1)|
      ≤ |w0 * x * ((1 + δ0) * (1 + δ2) - 1)| + |w1 * y * ((1 + δ1) * (1 + δ2) - 1)| :=
        abs_add_le _ _
    _ ≤ |w0 * x| * (2 * R.unitRoundoff + R.unitRoundoff ^ 2)
          + |w1 * y| * (2 * R.unitRoundoff + R.unitRoundoff ^ 2) := add_le_add c1 c2
    _ = (2 * R.unitRoundoff + R.unitRoundoff ^ 2) * (|w0 * x| + |w1 * y|) := by ring

/-- Prepared-weight one-step bound (3 flops), weighted form. -/
theorem flUpdate_error_weighted (R : RoundingModel) (ν : ℝ)
    (hν0 : 0 ≤ ν) (hν1 : ν ≤ 1) (hsmall : 2 * R.unitRoundoff < 1)
    (v : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    |flUpdate R ν v j - ((1 - ν) * v j + ν * v (j - 1))|
      ≤ gamma 2 R.unitRoundoff * ((1 - ν) * |v j| + ν * |v (j - 1)|) := by
  have hu : 0 ≤ R.unitRoundoff := le_of_lt R.unitRoundoff_pos
  have hw0 : 0 ≤ 1 - ν := by linarith
  have hcore := flCombine_error_le R (1 - ν) ν (v j) (v (j - 1))
  have habs : |(1 - ν) * v j| + |ν * v (j - 1)| = (1 - ν) * |v j| + ν * |v (j - 1)| := by
    rw [abs_mul, abs_mul, abs_of_nonneg hw0, abs_of_nonneg hν0]
  rw [habs] at hcore
  have hg := two_factor_le_gamma R.unitRoundoff hu hsmall
  have hnn : 0 ≤ (1 - ν) * |v j| + ν * |v (j - 1)| := by positivity
  calc |flUpdate R ν v j - ((1 - ν) * v j + ν * v (j - 1))|
      ≤ (2 * R.unitRoundoff + R.unitRoundoff ^ 2) * ((1 - ν) * |v j| + ν * |v (j - 1)|) := hcore
    _ ≤ gamma 2 R.unitRoundoff * ((1 - ν) * |v j| + ν * |v (j - 1)|) := by gcongr

/-- Prepared-weight one-step bound in terms of a sup bound `U` on the state. -/
theorem flUpdate_error_le (R : RoundingModel) (ν U : ℝ)
    (hν0 : 0 ≤ ν) (hν1 : ν ≤ 1) (hsmall : 2 * R.unitRoundoff < 1)
    (v : PeriodicGrid.State G) (hv : ∀ i, |v i| ≤ U) (j : PeriodicGrid.Cell G) :
    |flUpdate R ν v j - ((1 - ν) * v j + ν * v (j - 1))| ≤ gamma 2 R.unitRoundoff * U := by
  have hu : 0 ≤ R.unitRoundoff := le_of_lt R.unitRoundoff_pos
  have hgamma_nonneg : 0 ≤ gamma 2 R.unitRoundoff := by
    rw [gamma]; push_cast
    apply div_nonneg (mul_nonneg (by norm_num) hu); linarith
  refine le_trans (flUpdate_error_weighted R ν hν0 hν1 hsmall v j) ?_
  exact mul_le_mul_of_nonneg_left (convex_two_abs_le hν0 hν1 (hv j) (hv (j - 1))) hgamma_nonneg

/-- **Headline**: the computed prepared-weight step differs from the certified exact-real
`SignedUpwind.update` (for `a > 0`, `ν = courant a dt dx`) by at most `γ₂(u)·U`. -/
theorem flUpdate_error_le_update (R : RoundingModel) (a dt dx ν U : ℝ)
    (ha : 0 < a) (hCFL : CFL a dt dx) (hν : ν = courant a dt dx)
    (hsmall : 2 * R.unitRoundoff < 1)
    (v : PeriodicGrid.State G) (hv : ∀ i, |v i| ≤ U) (j : PeriodicGrid.Cell G) :
    |flUpdate R ν v j - update a dt dx v j| ≤ gamma 2 R.unitRoundoff * U := by
  rw [update_of_nonnegativeVelocity a dt dx ha.le hCFL.1 v j, ← hν]
  have hν0 : 0 ≤ ν := hν ▸ courant_nonnegative a dt dx hCFL.1
  have hν1 : ν ≤ 1 := hν ▸ hCFL.2
  exact flUpdate_error_le R ν U hν0 hν1 hsmall v hv j

/-- Runtime-`1−ν` variant: the center path carries three roundings, giving `γ₃(u)·U`. -/
theorem flUpdateRoundedW0_error_le (R : RoundingModel) (ν U : ℝ)
    (hν0 : 0 ≤ ν) (hν1 : ν ≤ 1) (hsmall : 3 * R.unitRoundoff < 1)
    (v : PeriodicGrid.State G) (hv : ∀ i, |v i| ≤ U) (j : PeriodicGrid.Cell G) :
    |flUpdateRoundedW0 R ν v j - ((1 - ν) * v j + ν * v (j - 1))| ≤ gamma 3 R.unitRoundoff * U := by
  have hu : 0 ≤ R.unitRoundoff := le_of_lt R.unitRoundoff_pos
  have hw0 : 0 ≤ 1 - ν := by linarith
  set x := v j
  set y := v (j - 1)
  -- expand the four roundings: fl(1-ν), fl(w0*x), fl(ν*y), fl(sum)
  obtain ⟨δw, hδw, ew⟩ := R.round_spec (1 - ν)
  obtain ⟨δ0, hδ0, e0⟩ := R.round_spec (R.fl (1 - ν) * x)
  obtain ⟨δ1, hδ1, e1⟩ := R.round_spec (ν * y)
  obtain ⟨δ2, hδ2, e2⟩ := R.round_spec (R.fl (R.fl (1 - ν) * x) + R.fl (ν * y))
  have hexpand : flUpdateRoundedW0 R ν v j - ((1 - ν) * x + ν * y)
      = (1 - ν) * x * ((1 + δw) * (1 + δ0) * (1 + δ2) - 1)
        + ν * y * ((1 + δ1) * (1 + δ2) - 1) := by
    simp only [flUpdateRoundedW0, flCombine]; rw [e2, e0, e1, ew]; ring
  rw [hexpand]
  have hg3 := three_factor_le_gamma R.unitRoundoff hu hsmall
  have hg3_nonneg : 0 ≤ gamma 3 R.unitRoundoff := by
    rw [gamma]; push_cast
    apply div_nonneg (mul_nonneg (by norm_num) hu); linarith
  -- center factor through three roundings ≤ γ₃; neighbor through two ≤ 2u+u² ≤ γ₃
  have hc_g3 : |(1 + δw) * (1 + δ0) * (1 + δ2) - 1| ≤ gamma 3 R.unitRoundoff :=
    le_trans (three_factor_error_le hδw hδ0 hδ2) hg3
  have hn_g3 : |(1 + δ1) * (1 + δ2) - 1| ≤ gamma 3 R.unitRoundoff := by
    refine le_trans (two_factor_error_le hδ1 hδ2) (le_trans ?_ hg3)
    nlinarith [hu, sq_nonneg R.unitRoundoff, pow_nonneg hu 3]
  have b1 : |(1 - ν) * x * ((1 + δw) * (1 + δ0) * (1 + δ2) - 1)|
      ≤ (1 - ν) * |x| * gamma 3 R.unitRoundoff := by
    rw [abs_mul, abs_mul, abs_of_nonneg hw0]
    exact mul_le_mul_of_nonneg_left hc_g3 (mul_nonneg hw0 (abs_nonneg _))
  have b2 : |ν * y * ((1 + δ1) * (1 + δ2) - 1)| ≤ ν * |y| * gamma 3 R.unitRoundoff := by
    rw [abs_mul, abs_mul, abs_of_nonneg hν0]
    exact mul_le_mul_of_nonneg_left hn_g3 (mul_nonneg hν0 (abs_nonneg _))
  calc |(1 - ν) * x * ((1 + δw) * (1 + δ0) * (1 + δ2) - 1) + ν * y * ((1 + δ1) * (1 + δ2) - 1)|
      ≤ |(1 - ν) * x * ((1 + δw) * (1 + δ0) * (1 + δ2) - 1)|
          + |ν * y * ((1 + δ1) * (1 + δ2) - 1)| := abs_add_le _ _
    _ ≤ (1 - ν) * |x| * gamma 3 R.unitRoundoff + ν * |y| * gamma 3 R.unitRoundoff :=
        add_le_add b1 b2
    _ = gamma 3 R.unitRoundoff * ((1 - ν) * |x| + ν * |y|) := by ring
    _ ≤ gamma 3 R.unitRoundoff * U :=
        mul_le_mul_of_nonneg_left (convex_two_abs_le hν0 hν1 (hv j) (hv (j - 1))) hg3_nonneg

/-- Runtime-`1−ν` variant tied to the certified exact-real `SignedUpwind.update`. -/
theorem flUpdateRoundedW0_error_le_update (R : RoundingModel) (a dt dx ν U : ℝ)
    (ha : 0 < a) (hCFL : CFL a dt dx) (hν : ν = courant a dt dx)
    (hsmall : 3 * R.unitRoundoff < 1)
    (v : PeriodicGrid.State G) (hv : ∀ i, |v i| ≤ U) (j : PeriodicGrid.Cell G) :
    |flUpdateRoundedW0 R ν v j - update a dt dx v j| ≤ gamma 3 R.unitRoundoff * U := by
  rw [update_of_nonnegativeVelocity a dt dx ha.le hCFL.1 v j, ← hν]
  have hν0 : 0 ≤ ν := hν ▸ courant_nonnegative a dt dx hCFL.1
  have hν1 : ν ≤ 1 := hν ▸ hCFL.2
  exact flUpdateRoundedW0_error_le R ν U hν0 hν1 hsmall v hv j

end

end FloatBridge
end CourantKernel
