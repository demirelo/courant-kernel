import CourantKernel.FloatBridgeMultiStep

open CourantKernel
open CourantKernel.SignedUpwind
open CourantKernel.GridOperator
open CourantKernel.FloatBridge

noncomputable section

/-- A concrete rounding oracle: the identity, with binary64 unit roundoff `u = 2⁻⁵³`.
It satisfies the assumed `(1+δ)` model (take `δ = 0`), witnessing that the R9 hypotheses
are jointly inhabitable — so the multi-step bound is a real constraint, not vacuous. -/
noncomputable def identityOracle : RoundingModel where
  fl := id
  unitRoundoff := 1 / (2 : ℝ) ^ 53
  unitRoundoff_pos := by positivity
  round_spec := by
    intro x
    exact ⟨0, by rw [abs_zero]; positivity, by simp⟩

/-- Non-vacuity: the R9 headline instantiates on a satisfiable hypothesis set
(`a = dt = dx = ν = 1`, CFL holds since `courant 1 1 1 = 1 ≤ 1`), for every grid,
initial state, and step count. -/
example {G : PeriodicGrid} (v₀ : PeriodicGrid.State G) (n : ℕ) :
    supNorm ((flUpdate identityOracle 1)^[n] v₀ - (update 1 1 1)^[n] v₀)
      ≤ ((1 + gamma 2 identityOracle.unitRoundoff) ^ n - 1) * supNorm v₀ :=
  flUpdate_iterate_error_le identityOracle 1 1 1 1 (by norm_num)
    ⟨⟨by norm_num, by norm_num⟩, by norm_num [courant]⟩
    (by norm_num [courant]) (by norm_num [identityOracle]) v₀ n

/-- The zero step count is exact: no rounding has happened yet. -/
example {G : PeriodicGrid} (R : RoundingModel) (ν : ℝ) (v₀ : PeriodicGrid.State G) :
    (flUpdate R ν)^[0] v₀ = v₀ := by simp

end
