import CourantKernel.ConvergenceSigned

open CourantKernel
open CourantKernel.SignedUpwind
open CourantKernel.Upwind1DConvergence

noncomputable section

-- Exact theorem-type pins for all R7 targets, copied verbatim from the signed R7 v1 bundle.
-- The R7 definitions are the R6 definitions (frozen in R6-STATEMENTS-v1.txt); this module
-- pins only the new `a ≠ 0` theorem types.

example : ∀ {G : PeriodicGrid} (u₀ : ℝ → ℝ) (dx c : ℝ)
    (_hper : Function.Periodic u₀ ((G.cells : ℝ) * dx)) (j : PeriodicGrid.Cell G),
    u₀ (samplePoint dx (j + 1) - c) = u₀ (samplePoint dx j + dx - c) :=
  @sample_shift_succ
example : ∀ {G : PeriodicGrid} (u₀ : ℝ → ℝ) (a dt dx : ℝ) (_ha : a < 0)
    (_hstep : StepAdmissible dt dx) (_hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (n : ℕ) (j : PeriodicGrid.Cell G),
    update a dt dx (exactState u₀ a dt dx n) j
      = (1 - courant a dt dx) * exactState u₀ a dt dx n j
        + courant a dt dx * u₀ (samplePoint dx j + dx - a * n * dt) :=
  @update_exactState_apply_neg
example : ∀ (a dt dx : ℝ) (_ha : a < 0) (_hstep : StepAdmissible dt dx),
    courant a dt dx * dx = -(a * dt) := @courant_mul_dx_neg
example : ∀ {G : PeriodicGrid} (u₀ : ℝ → ℝ) (a dt dx : ℝ) (_ha : a < 0)
    (_hstep : StepAdmissible dt dx) (_hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (n : ℕ) (j : PeriodicGrid.Cell G),
    truncation u₀ a dt dx n j
      = (u₀ (samplePoint dx j - a * (n : ℝ) * dt + courant a dt dx * dx)
           - u₀ (samplePoint dx j - a * (n : ℝ) * dt))
        - courant a dt dx
            * (u₀ (samplePoint dx j - a * (n : ℝ) * dt + dx)
               - u₀ (samplePoint dx j - a * (n : ℝ) * dt)) :=
  @truncation_apply_neg
example : ∀ {G : PeriodicGrid} (u₀ : ℝ → ℝ) (a dt dx M : ℝ) (_ha : a < 0)
    (_hstep : StepAdmissible dt dx) (_hCFL : CFL a dt dx)
    (_hper : Function.Periodic u₀ ((G.cells : ℝ) * dx)) (_hsmooth : ContDiff ℝ 2 u₀)
    (_hM : ∀ x, |iteratedDeriv 2 u₀ x| ≤ M) (n : ℕ),
    GridOperator.supNorm (truncation (G := G) u₀ a dt dx n)
      ≤ M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2 :=
  @truncation_supNorm_le_neg
example : ∀ {G : PeriodicGrid} (u₀ : ℝ → ℝ) (a dt dx M : ℝ) (_ha : a < 0)
    (_hstep : StepAdmissible dt dx) (_hCFL : CFL a dt dx)
    (_hper : Function.Periodic u₀ ((G.cells : ℝ) * dx)) (_hsmooth : ContDiff ℝ 2 u₀)
    (_hM : ∀ x, |iteratedDeriv 2 u₀ x| ≤ M) (n : ℕ),
    GridOperator.supNorm
        (numericalState (G := G) u₀ a dt dx n - exactState (G := G) u₀ a dt dx n)
      ≤ (n : ℝ) * (M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2) :=
  @error_supNorm_le_neg
example : ∀ {G : PeriodicGrid} (u₀ : ℝ → ℝ) (a dt dx M : ℝ) (_ha : a < 0)
    (_hstep : StepAdmissible dt dx) (_hCFL : CFL a dt dx)
    (_hper : Function.Periodic u₀ ((G.cells : ℝ) * dx)) (_hsmooth : ContDiff ℝ 2 u₀)
    (_hM : ∀ x, |iteratedDeriv 2 u₀ x| ≤ M) (n : ℕ),
    GridOperator.supNorm
        (numericalState (G := G) u₀ a dt dx n - exactState (G := G) u₀ a dt dx n)
      ≤ (1 + courant a dt dx) * |a| * ((n : ℝ) * dt) * M * dx :=
  @upwind_global_error_bound_neg
example : ∀ {G : PeriodicGrid} (u₀ : ℝ → ℝ) (a dt dx M : ℝ) (_ha : a ≠ 0)
    (_hstep : StepAdmissible dt dx) (_hCFL : CFL a dt dx)
    (_hper : Function.Periodic u₀ ((G.cells : ℝ) * dx)) (_hsmooth : ContDiff ℝ 2 u₀)
    (_hM : ∀ x, |iteratedDeriv 2 u₀ x| ≤ M) (n : ℕ),
    GridOperator.supNorm
        (numericalState (G := G) u₀ a dt dx n - exactState (G := G) u₀ a dt dx n)
      ≤ (1 + courant a dt dx) * |a| * ((n : ℝ) * dt) * M * dx :=
  @upwind_global_error_bound_general
example : ∀ (a M T ν : ℝ),
    Filter.Tendsto (fun dx : ℝ => (1 + ν) * |a| * T * M * dx)
      (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) :=
  @upwind_convergence_general

end
