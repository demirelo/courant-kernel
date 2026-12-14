import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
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

/-! ## Non-vacuity witness: a genuine `M > 0` instance

The examples above use the constant/affine profiles (`M = 0`), which certify type
correctness but collapse the bound to `≤ 0`. The witness below instantiates the headline
theorem on `u₀ = sin` — a `C²` periodic function with `|u₀''| = |sin| ≤ 1`, so `M = 1 > 0`
and the error bound is a genuine positive quantity. This guards non-vacuity in CI. -/

private def gridFour : PeriodicGrid := ⟨4, by norm_num⟩
private def sineDx : ℝ := (2 * Real.pi) / 4

private theorem sineDx_pos : (0 : ℝ) < sineDx := by unfold sineDx; positivity

private theorem sine_courant_half : courant 1 (sineDx / 2) sineDx = 1 / 2 := by
  have hx : sineDx ≠ 0 := ne_of_gt sineDx_pos
  unfold courant
  rw [abs_one, one_mul]
  field_simp

private theorem sine_periodic :
    Function.Periodic Real.sin ((gridFour.cells : ℝ) * sineDx) := by
  have h : (gridFour.cells : ℝ) * sineDx = 2 * Real.pi := by
    unfold gridFour sineDx; push_cast; ring
  rw [h]; exact Real.sin_periodic

private theorem sine_secondDeriv_le_one :
    ∀ x, |iteratedDeriv 2 Real.sin x| ≤ 1 := by
  intro x
  have h2 : iteratedDeriv 2 Real.sin x = -Real.sin x := by
    rw [iteratedDeriv_succ, iteratedDeriv_one, Real.deriv_sin, Real.deriv_cos]
  rw [h2, abs_neg]; exact Real.abs_sin_le_one x

-- Genuine `M = 1 > 0` instance of the headline first-order error bound.
example :
    GridOperator.supNorm
        (numericalState (G := gridFour) Real.sin 1 (sineDx / 2) sineDx 3
          - exactState (G := gridFour) Real.sin 1 (sineDx / 2) sineDx 3)
      ≤ (1 + courant 1 (sineDx / 2) sineDx) * 1 * ((3 : ℝ) * (sineDx / 2)) * 1 * sineDx :=
  upwind_global_error_bound Real.sin 1 (sineDx / 2) sineDx 1 (by norm_num)
    ⟨by unfold sineDx; positivity, sineDx_pos⟩
    ⟨⟨by unfold sineDx; positivity, sineDx_pos⟩, by rw [sine_courant_half]; norm_num⟩
    sine_periodic (Real.contDiff_sin.of_le le_top) sine_secondDeriv_le_one 3

end
