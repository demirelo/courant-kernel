import CourantKernel.TotalError
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.SpecificLimits.Basic

open CourantKernel CourantKernel.GridOperator CourantKernel.SignedUpwind
open CourantKernel.Upwind1DConvergence CourantKernel.FloatBridge

noncomputable section

-- For f(x) = x² the curvature bound is 2. The factor 1/2 cannot decrease.
example (x d c : ℝ) (hc : 0 ≤ c) (hc' : c ≤ 1) :
    |((x + c * d)^2 - x^2) - c * ((x + d)^2 - x^2)| = 2 / 2 * c * (1 - c) * d^2 := by
  rw [abs_of_nonpos]
  · ring
  · have := mul_nonneg (mul_nonneg hc (sub_nonneg.mpr hc')) (sq_nonneg d)
    linarith

private def grid (k : ℕ) : PeriodicGrid := ⟨k + 1, Nat.succ_pos _⟩
private def dx (k : ℕ) : ℝ := 2 * Real.pi / (k + 1)
private def dt (k : ℕ) : ℝ := dx k / 2

private theorem dx_pos (k : ℕ) : 0 < dx k := by unfold dx; positivity

private theorem periodic (k : ℕ) : Function.Periodic Real.sin ((grid k).cells * dx k) := by
  have e : ((grid k).cells : ℝ) * dx k = 2 * Real.pi := by
    unfold grid dx
    push_cast
    field_simp
  rw [e]
  exact Real.sin_periodic

private theorem curvature (x : ℝ) : |iteratedDeriv 2 Real.sin x| ≤ 1 := by
  rw [iteratedDeriv_succ, iteratedDeriv_one, Real.deriv_sin, Real.deriv_cos]
  simpa using Real.abs_sin_le_one x

-- A nonconstant profile, negative speed, fixed time π and Courant number 1/2.
example : Filter.Tendsto (fun k =>
    supNorm (numericalState (G := grid k) Real.sin (-1) (dt k) (dx k) (k + 1) -
      exactState Real.sin (-1) (dt k) (dx k) (k + 1))) Filter.atTop (nhds 0) := by
  apply upwind_refinement Real.sin (-1) 1 Real.pi grid dt dx (fun k => k + 1) _
    periodic (Real.contDiff_sin.of_le le_top) curvature
  · intro k
    unfold dt dx
    push_cast
    exact le_of_eq (by field_simp)
  · unfold dx
    simpa only [← mul_div_assoc, mul_one, mul_zero] using
      (tendsto_one_div_add_atTop_nhds_zero_nat (𝕜 := ℝ)).const_mul (2 * Real.pi)
  · intro k
    have hx := dx_pos k
    refine ⟨⟨(half_pos hx).le, hx⟩, ?_⟩
    norm_num [courant, dt]
    field_simp
    linarith

-- Zero velocity, zero time step and both unit-CFL directions all give zero error.
example (a t : ℝ) (k n : ℕ) (h : CFL a t (dx k))
    (he : a = 0 ∨ t = 0 ∨ courant a t (dx k) = 1) :
    numericalState (G := grid k) Real.sin a t (dx k) n = exactState Real.sin a t (dx k) n := by
  have e := upwind_error_le Real.sin a t (dx k) 1 h (periodic k)
    (Real.contDiff_sin.of_le le_top) curvature n
  apply sub_eq_zero.mp
  apply norm_le_zero_iff.mp
  rcases he with ha | ht | hc <;> simpa [supNorm, *] using e

-- The rounding contract admits a genuinely perturbed oracle.
private def oracle : RoundingModel where
  fl x := x * (1 + 1 / (2 : ℝ)^53)
  unitRoundoff := 1 / (2 : ℝ)^53
  unitRoundoff_pos := by positivity
  round_spec x := ⟨1 / (2 : ℝ)^53, by rw [abs_of_pos (by positivity)], rfl⟩

example (k n : ℕ) (v : PeriodicGrid.State (grid k)) :
    supNorm ((flUpdate oracle (courant 1 (dt k) (dx k)))^[n] v -
      exactState Real.sin 1 (dt k) (dx k) n) ≤
      ((1 + gamma 2 oracle.unitRoundoff) ^ n - 1) * supNorm v +
        (supNorm (v - exactState Real.sin 1 (dt k) (dx k) 0) +
          1 / 2 * (1 - courant 1 (dt k) (dx k)) * |(1 : ℝ)| * (n * dt k) * dx k) := by
  have hx := dx_pos k
  refine flUpdate_solution_error_le oracle v Real.sin 1 (dt k) (dx k) 1 (by norm_num)
    ⟨⟨(half_pos hx).le, hx⟩, ?_⟩ (by norm_num [oracle]) (periodic k)
    (Real.contDiff_sin.of_le le_top) curvature n
  norm_num [courant, dt]
  field_simp
  linarith

-- At c = 2 the bound fails for f(x) = x², x = 0 and d = 1.
example : ¬ |((0 + 2 * 1 : ℝ)^2 - 0^2) - 2 * ((0 + 1)^2 - 0^2)| ≤
    2 / 2 * 2 * (1 - 2) * 1^2 := by norm_num

end
