import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import CourantKernel.ConvergenceSigned

open CourantKernel
open CourantKernel.SignedUpwind
open CourantKernel.Upwind1DConvergence

noncomputable section

#check @truncation_supNorm_le_neg
#check @error_supNorm_le_neg
#check @upwind_global_error_bound_neg
#check @upwind_global_error_bound_general
#check @upwind_convergence_general

-- `courant · Δx = -(a · Δt)` for a negative velocity at a concrete admissible step.
example : courant (-2) 3 6 * 6 = -((-2) * 3) :=
  courant_mul_dx_neg (-2) 3 6 (by norm_num) (by norm_num [StepAdmissible])

-- The `Δx → 0⁺` unified convergence corollary at concrete data (note the `|a|` constant).
example :
    Filter.Tendsto (fun dx : ℝ => (1 + (1 : ℝ)) * |(-2 : ℝ)| * 5 * 3 * dx)
      (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) :=
  upwind_convergence_general (-2) 3 5 1

/-! ## Non-vacuity witness: a genuine `M > 0`, `a < 0` instance

Mirrors the R6 `M = 1` sine witness, but with a **negative** velocity `a = -1`, exercising the
`a < 0` upwind branch. `u₀ = sin` is `C²` periodic with `|u₀''| = |sin| ≤ 1`, so `M = 1 > 0`
and the error bound is a genuine positive quantity. This guards non-vacuity of the signed
branch in CI. -/

private def gridFour : PeriodicGrid := ⟨4, by norm_num⟩
private def sineDx : ℝ := (2 * Real.pi) / 4

private theorem sineDx_pos : (0 : ℝ) < sineDx := by unfold sineDx; positivity

private theorem sine_courant_half_neg : courant (-1) (sineDx / 2) sineDx = 1 / 2 := by
  have hx : sineDx ≠ 0 := ne_of_gt sineDx_pos
  unfold courant
  rw [show |(-1 : ℝ)| = 1 from by norm_num, one_mul]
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

-- Genuine `M = 1 > 0`, `a = -1 < 0` instance of the negative-branch first-order error bound.
example :
    GridOperator.supNorm
        (numericalState (G := gridFour) Real.sin (-1) (sineDx / 2) sineDx 3
          - exactState (G := gridFour) Real.sin (-1) (sineDx / 2) sineDx 3)
      ≤ (1 + courant (-1) (sineDx / 2) sineDx) * |(-1 : ℝ)| * ((3 : ℝ) * (sineDx / 2)) * 1 * sineDx :=
  upwind_global_error_bound_neg Real.sin (-1) (sineDx / 2) sineDx 1 (by norm_num)
    ⟨by unfold sineDx; positivity, sineDx_pos⟩
    ⟨⟨by unfold sineDx; positivity, sineDx_pos⟩, by rw [sine_courant_half_neg]; norm_num⟩
    sine_periodic (Real.contDiff_sin.of_le le_top) sine_secondDeriv_le_one 3

-- The same genuine `M = 1`, `a = -1` instance through the unified `a ≠ 0` headline.
example :
    GridOperator.supNorm
        (numericalState (G := gridFour) Real.sin (-1) (sineDx / 2) sineDx 3
          - exactState (G := gridFour) Real.sin (-1) (sineDx / 2) sineDx 3)
      ≤ (1 + courant (-1) (sineDx / 2) sineDx) * |(-1 : ℝ)| * ((3 : ℝ) * (sineDx / 2)) * 1 * sineDx :=
  upwind_global_error_bound_general Real.sin (-1) (sineDx / 2) sineDx 1 (by norm_num)
    ⟨by unfold sineDx; positivity, sineDx_pos⟩
    ⟨⟨by unfold sineDx; positivity, sineDx_pos⟩, by rw [sine_courant_half_neg]; norm_num⟩
    sine_periodic (Real.contDiff_sin.of_le le_top) sine_secondDeriv_le_one 3

end
