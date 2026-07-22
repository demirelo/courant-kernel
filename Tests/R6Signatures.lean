import CourantKernel.Convergence

open CourantKernel
open CourantKernel.SignedUpwind
open CourantKernel.Upwind1DConvergence

noncomputable section

-- Exact public definition types from the signed R6 v1 bundle.
example : ∀ {G : PeriodicGrid}, ℝ → PeriodicGrid.Cell G → ℝ := @samplePoint
example : ∀ {G : PeriodicGrid}, (ℝ → ℝ) → ℝ → ℝ → ℝ → ℕ → PeriodicGrid.State G := @exactState
example : ∀ {G : PeriodicGrid}, (ℝ → ℝ) → ℝ → ℝ → ℝ → ℕ → PeriodicGrid.State G := @numericalState
example : ∀ {G : PeriodicGrid}, (ℝ → ℝ) → ℝ → ℝ → ℝ → ℕ → PeriodicGrid.State G := @truncation

-- Definition bodies pin the sampling law, the shifted-argument convention, and the
-- exact-vs-numerical / truncation constructions.
example {G : PeriodicGrid} (dx : ℝ) (j : PeriodicGrid.Cell G) :
    samplePoint dx j = (j.val : ℝ) * dx := rfl
example {G : PeriodicGrid} (u₀ : ℝ → ℝ) (a dt dx : ℝ) (n : ℕ) :
    exactState (G := G) u₀ a dt dx n = fun j => u₀ (samplePoint dx j - a * n * dt) := rfl
example {G : PeriodicGrid} (u₀ : ℝ → ℝ) (a dt dx : ℝ) (n : ℕ) :
    numericalState (G := G) u₀ a dt dx n
      = (update a dt dx)^[n] (exactState u₀ a dt dx 0) := rfl
example {G : PeriodicGrid} (u₀ : ℝ → ℝ) (a dt dx : ℝ) (n : ℕ) :
    truncation (G := G) u₀ a dt dx n
      = fun j => exactState u₀ a dt dx (n + 1) j
          - update a dt dx (exactState u₀ a dt dx n) j := rfl

-- Exact theorem-type pins for all R6 targets.
example : ∀ {G : PeriodicGrid} (u₀ : ℝ → ℝ) (dx c : ℝ)
    (_hper : Function.Periodic u₀ ((G.cells : ℝ) * dx)) (j : PeriodicGrid.Cell G),
    u₀ (samplePoint dx (j - 1) - c) = u₀ (samplePoint dx j - dx - c) :=
  @sample_shift
example : ∀ {G : PeriodicGrid} (u₀ : ℝ → ℝ) (a dt dx : ℝ) (_ha : 0 < a)
    (_hstep : StepAdmissible dt dx) (_hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (n : ℕ) (j : PeriodicGrid.Cell G),
    update a dt dx (exactState u₀ a dt dx n) j
      = (1 - courant a dt dx) * exactState u₀ a dt dx n j
        + courant a dt dx * u₀ (samplePoint dx j - dx - a * n * dt) :=
  @update_exactState_apply
example : ∀ (a dt dx : ℝ) (_ha : 0 < a) (_hstep : StepAdmissible dt dx),
    courant a dt dx * dx = a * dt := @courant_mul_dx
example : ∀ {G : PeriodicGrid} (u₀ : ℝ → ℝ) (a dt dx : ℝ) (_ha : 0 < a)
    (_hstep : StepAdmissible dt dx) (_hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (n : ℕ) (j : PeriodicGrid.Cell G),
    truncation u₀ a dt dx n j
      = (u₀ (samplePoint dx j - a * (n : ℝ) * dt - courant a dt dx * dx)
           - u₀ (samplePoint dx j - a * (n : ℝ) * dt))
        - courant a dt dx
            * (u₀ (samplePoint dx j - a * (n : ℝ) * dt - dx)
               - u₀ (samplePoint dx j - a * (n : ℝ) * dt)) :=
  @truncation_apply
example : ∀ (u₀ : ℝ → ℝ) (M : ℝ) (_hu1 : Differentiable ℝ u₀)
    (_hu2 : Differentiable ℝ (deriv u₀)) (_hM : ∀ x, |deriv (deriv u₀) x| ≤ M) (y s : ℝ),
    |u₀ (y - s) - u₀ y + s * deriv u₀ y| ≤ M * s ^ 2 :=
  @remainder_bound
example : ∀ {G : PeriodicGrid} (u₀ : ℝ → ℝ) (a dt dx M : ℝ) (_ha : 0 < a)
    (_hstep : StepAdmissible dt dx) (_hCFL : CFL a dt dx)
    (_hper : Function.Periodic u₀ ((G.cells : ℝ) * dx)) (_hsmooth : ContDiff ℝ 2 u₀)
    (_hM : ∀ x, |iteratedDeriv 2 u₀ x| ≤ M) (n : ℕ),
    GridOperator.supNorm (truncation (G := G) u₀ a dt dx n)
      ≤ M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2 :=
  @truncation_supNorm_le
example : ∀ {G : PeriodicGrid} (u₀ : ℝ → ℝ) (a dt dx M : ℝ) (_ha : 0 < a)
    (_hstep : StepAdmissible dt dx) (_hCFL : CFL a dt dx)
    (_hper : Function.Periodic u₀ ((G.cells : ℝ) * dx)) (_hsmooth : ContDiff ℝ 2 u₀)
    (_hM : ∀ x, |iteratedDeriv 2 u₀ x| ≤ M) (n : ℕ),
    GridOperator.supNorm
        (numericalState (G := G) u₀ a dt dx n - exactState (G := G) u₀ a dt dx n)
      ≤ (n : ℝ) * (M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2) :=
  @error_supNorm_le
example : ∀ {G : PeriodicGrid} (u₀ : ℝ → ℝ) (a dt dx M : ℝ) (_ha : 0 < a)
    (_hstep : StepAdmissible dt dx) (_hCFL : CFL a dt dx)
    (_hper : Function.Periodic u₀ ((G.cells : ℝ) * dx)) (_hsmooth : ContDiff ℝ 2 u₀)
    (_hM : ∀ x, |iteratedDeriv 2 u₀ x| ≤ M) (n : ℕ),
    GridOperator.supNorm
        (numericalState (G := G) u₀ a dt dx n - exactState (G := G) u₀ a dt dx n)
      ≤ (1 + courant a dt dx) * a * ((n : ℝ) * dt) * M * dx :=
  @upwind_global_error_bound
example : ∀ (a M T ν : ℝ),
    Filter.Tendsto (fun dx : ℝ => (1 + ν) * a * T * M * dx)
      (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) :=
  @upwind_convergence
