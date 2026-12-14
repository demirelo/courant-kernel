import CourantKernel.TotalError

open CourantKernel CourantKernel.GridOperator CourantKernel.SignedUpwind
open CourantKernel.Upwind1DConvergence CourantKernel.FloatBridge

noncomputable section

example : ∀ {G : PeriodicGrid} (U : GridOperator G) (_hU : SupNormNonexpansive U)
    (v : PeriodicGrid.State G) (w : ℕ → PeriodicGrid.State G) (τ : ℝ)
    (_hτ : ∀ k, supNorm (U (w k) - w (k + 1)) ≤ τ) (n : ℕ),
    supNorm (U^[n] v - w n) ≤ supNorm (v - w 0) + n * τ :=
  @iterate_error_le

example : ∀ (f : ℝ → ℝ) (M : ℝ) (_hf : ContDiff ℝ 2 f)
    (_hM : ∀ x, |iteratedDeriv 2 f x| ≤ M) (x d c : ℝ) (_hc : 0 ≤ c) (_hc' : c ≤ 1),
    |(f (x + c * d) - f x) - c * (f (x + d) - f x)| ≤ M / 2 * c * (1 - c) * d ^ 2 :=
  @interpolation_error_le

example : ∀ {G : PeriodicGrid} (f : ℝ → ℝ) (a dt dx M : ℝ)
    (_h : CFL a dt dx) (_hp : Function.Periodic f ((G.cells : ℝ) * dx))
    (_hf : ContDiff ℝ 2 f) (_hM : ∀ x, |iteratedDeriv 2 f x| ≤ M) (n : ℕ),
    supNorm (truncation (G := G) f a dt dx n) ≤
      M / 2 * courant a dt dx * (1 - courant a dt dx) * dx ^ 2 :=
  @truncation_interpolation_le

example : ∀ {G : PeriodicGrid} (v : PeriodicGrid.State G) (f : ℝ → ℝ) (a dt dx M : ℝ)
    (_h : CFL a dt dx) (_hp : Function.Periodic f ((G.cells : ℝ) * dx))
    (_hf : ContDiff ℝ 2 f) (_hM : ∀ x, |iteratedDeriv 2 f x| ≤ M) (n : ℕ),
    supNorm ((update a dt dx)^[n] v - exactState f a dt dx n) ≤
      supNorm (v - exactState f a dt dx 0) + M / 2 * (1 - courant a dt dx) * |a| * (n * dt) * dx :=
  @upwind_error_le_of_initial

example : ∀ {G : PeriodicGrid} (f : ℝ → ℝ) (a dt dx M : ℝ)
    (_h : CFL a dt dx) (_hp : Function.Periodic f ((G.cells : ℝ) * dx))
    (_hf : ContDiff ℝ 2 f) (_hM : ∀ x, |iteratedDeriv 2 f x| ≤ M) (n : ℕ),
    supNorm (numericalState (G := G) f a dt dx n - exactState f a dt dx n) ≤
      M / 2 * (1 - courant a dt dx) * |a| * (n * dt) * dx :=
  @upwind_error_le

example : ∀ (f : ℝ → ℝ) (a M T : ℝ) (grid : ℕ → PeriodicGrid)
    (dt dx : ℕ → ℝ) (steps : ℕ → ℕ)
    (_h : ∀ k, CFL a (dt k) (dx k))
    (_hp : ∀ k, Function.Periodic f (((grid k).cells : ℝ) * dx k))
    (_hf : ContDiff ℝ 2 f) (_hM : ∀ x, |iteratedDeriv 2 f x| ≤ M)
    (_ht : ∀ k, (steps k : ℝ) * dt k ≤ T)
    (_hdx : Filter.Tendsto dx Filter.atTop (nhds 0)),
    Filter.Tendsto (fun k =>
      supNorm (numericalState (G := grid k) f a (dt k) (dx k) (steps k) -
        exactState f a (dt k) (dx k) (steps k))) Filter.atTop (nhds 0) :=
  @upwind_refinement

example : ∀ {G : PeriodicGrid} (R : RoundingModel) (v : PeriodicGrid.State G)
    (f : ℝ → ℝ) (a dt dx M : ℝ) (_ha : 0 < a) (_h : CFL a dt dx)
    (_hsmall : 2 * R.unitRoundoff < 1)
    (_hp : Function.Periodic f ((G.cells : ℝ) * dx))
    (_hf : ContDiff ℝ 2 f) (_hM : ∀ x, |iteratedDeriv 2 f x| ≤ M) (n : ℕ),
    supNorm ((flUpdate R (courant a dt dx))^[n] v - exactState f a dt dx n) ≤
      ((1 + gamma 2 R.unitRoundoff) ^ n - 1) * supNorm v +
        (supNorm (v - exactState f a dt dx 0) +
          M / 2 * (1 - courant a dt dx) * |a| * (n * dt) * dx) :=
  @flUpdate_solution_error_le

end
