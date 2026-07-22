import CourantKernel.Convergence

open CourantKernel
open CourantKernel.SignedUpwind
open CourantKernel.Upwind1DConvergence

noncomputable section

#check @truncation_supNorm_le
#check @error_supNorm_le
#check @upwind_global_error_bound
#check @upwind_convergence

private def gridTwo : PeriodicGrid := ⟨2, by norm_num⟩

/-- A constant initial profile: smooth, periodic for any period, second derivative `0`. -/
private def constProfile : ℝ → ℝ := fun _ => 5

private theorem constProfile_periodic (p : ℝ) : Function.Periodic constProfile p :=
  fun _ => rfl

private theorem constProfile_contDiff : ContDiff ℝ 2 constProfile :=
  contDiff_const

private theorem constProfile_secondDeriv_zero :
    ∀ x, |iteratedDeriv 2 constProfile x| ≤ 0 := by
  have hdd : iteratedDeriv 2 constProfile = fun _ => (0 : ℝ) := by
    rw [iteratedDeriv_succ, iteratedDeriv_one]
    unfold constProfile
    simp
  intro x
  simp only [hdd, abs_zero, le_refl]

-- `courant · Δx = a · Δt` at a concrete admissible step.
example : courant 2 3 6 * 6 = 2 * 3 :=
  courant_mul_dx 2 3 6 (by norm_num) (by norm_num [StepAdmissible])

-- The Taylor remainder bound is usable with an explicit `M` (here the affine profile
-- `u₀ = id`, whose second derivative is `0`).
example (y s : ℝ) : |(fun x : ℝ => x) (y - s) - (fun x : ℝ => x) y
      + s * deriv (fun x : ℝ => x) y| ≤ 0 * s ^ 2 :=
  remainder_bound (fun x => x) 0 differentiable_id (by simp)
    (by intro x; simp) y s

-- The second-order local truncation bound instantiated on the constant profile:
-- with `M = 0` the truncation sup-norm is bounded by `0`.
example :
    GridOperator.supNorm (truncation (G := gridTwo) constProfile 1 1 1 4)
      ≤ 0 * courant 1 1 1 * (1 + courant 1 1 1) * (1 : ℝ) ^ 2 :=
  truncation_supNorm_le constProfile 1 1 1 0 (by norm_num)
    (by norm_num [StepAdmissible]) (by norm_num [CFL, StepAdmissible, courant])
    (constProfile_periodic _) constProfile_contDiff
    constProfile_secondDeriv_zero 4

-- The headline global error bound at a concrete grid, velocity, and step count.
example :
    GridOperator.supNorm
        (numericalState (G := gridTwo) constProfile 1 1 1 3
          - exactState (G := gridTwo) constProfile 1 1 1 3)
      ≤ (1 + courant 1 1 1) * 1 * ((3 : ℝ) * 1) * 0 * 1 :=
  upwind_global_error_bound constProfile 1 1 1 0 (by norm_num)
    (by norm_num [StepAdmissible]) (by norm_num [CFL, StepAdmissible, courant])
    (constProfile_periodic _) constProfile_contDiff
    constProfile_secondDeriv_zero 3

-- The `Δx → 0⁺` convergence corollary at concrete data.
example :
    Filter.Tendsto (fun dx : ℝ => (1 + (1 : ℝ)) * 2 * 5 * 3 * dx)
      (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) :=
  upwind_convergence 2 3 5 1
