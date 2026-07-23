import CourantKernel.FloatBridgeMultiStep

open CourantKernel
open CourantKernel.SignedUpwind
open CourantKernel.GridOperator
open CourantKernel.FloatBridge

noncomputable section

-- Exact theorem type pins for all R9 targets, from the signed R9 v1 bundle.
example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), CFL a dt dx →
    ∀ (w : PeriodicGrid.State G), supNorm (update a dt dx w) ≤ supNorm w :=
  @update_supNorm_le
example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), CFL a dt dx →
    ∀ (v₀ : PeriodicGrid.State G) (n : ℕ),
      supNorm ((update a dt dx)^[n] v₀) ≤ supNorm v₀ :=
  @iteratedUpdate_supNorm_le
example : ∀ {G : PeriodicGrid} (R : RoundingModel) (a dt dx ν : ℝ),
    0 < a → CFL a dt dx → ν = courant a dt dx → 2 * R.unitRoundoff < 1 →
    ∀ (v₀ : PeriodicGrid.State G) (n : ℕ),
      supNorm ((flUpdate R ν)^[n] v₀ - (update a dt dx)^[n] v₀)
        ≤ ((1 + gamma 2 R.unitRoundoff) ^ n - 1) * supNorm v₀ :=
  @flUpdate_iterate_error_le

end
