import Mathlib.Analysis.Calculus.Deriv.Pow
import CourantKernel.ErrorPropagation
import CourantKernel.ConvergenceSigned
import Mathlib.Analysis.Convex.Deriv

/-!
# Signed upwind on a sequence of periodic grids

The exact foot of a characteristic lies between the two stencil points.
Bound the interpolation error there using the convexity of M x² / 2 ± f(x).
-/

namespace CourantKernel.Upwind1DConvergence

open GridOperator SignedUpwind

variable {G : PeriodicGrid}

private theorem quadratic_convex (f : ℝ → ℝ) (M s : ℝ)
    (hf : ContDiff ℝ 2 f) (hs : ∀ x, 0 ≤ M + s * iteratedDeriv 2 f x) :
    ConvexOn ℝ Set.univ (fun x => M / 2 * x ^ 2 + s * f x) := by
  have h₁ (x : ℝ) : HasDerivAt (fun t => M / 2 * t ^ 2 + s * f t)
      (M * x + s * deriv f x) x := by
    have h := (((hasDerivAt_id' x).pow 2).const_mul (M / 2)).add
      (((hf.differentiable (by norm_num)) x).hasDerivAt.const_mul s)
    convert h using 1 <;> first | rfl | (push_cast; ring)
  have h₂ (x : ℝ) : HasDerivAt (fun t => M * t + s * deriv f t)
      (M + s * iteratedDeriv 2 f x) x := by
    rw [iteratedDeriv_succ, iteratedDeriv_one]
    have h := ((hasDerivAt_id' x).const_mul M).add
      ((hf.differentiable_deriv_two x).hasDerivAt.const_mul s)
    rw [mul_one] at h
    exact h
  exact convexOn_of_hasDerivWithinAt2_nonneg convex_univ
    (fun x _ => (h₁ x).continuousAt.continuousWithinAt)
    (fun x _ => (h₁ x).hasDerivWithinAt) (fun x _ => (h₂ x).hasDerivWithinAt)
    (fun x _ => hs x)

/-- Linear interpolation on a signed displacement. Quadratics attain the bound. -/
theorem interpolation_error_le (f : ℝ → ℝ) (M : ℝ) (hf : ContDiff ℝ 2 f)
    (hM : ∀ x, |iteratedDeriv 2 f x| ≤ M) (x d c : ℝ) (hc : 0 ≤ c) (hc' : c ≤ 1) :
    |(f (x + c * d) - f x) - c * (f (x + d) - f x)| ≤ M / 2 * c * (1 - c) * d ^ 2 := by
  have side (s : ℝ) (hs : ∀ t, 0 ≤ M + s * iteratedDeriv 2 f t) :
      s * ((f (x + c * d) - f x) - c * (f (x + d) - f x)) ≤
        M / 2 * c * (1 - c) * d ^ 2 := by
    have h := (quadratic_convex f M s hf hs).2 (Set.mem_univ x) (Set.mem_univ (x + d))
      (sub_nonneg.mpr hc') hc (sub_add_cancel 1 c)
    simp only [smul_eq_mul, show (1 - c) * x + c * (x + d) = x + c * d by ring] at h
    linarith only [h]
  exact abs_le.mpr ⟨by linarith only [side (-1) (fun t => by linarith [(abs_le.mp (hM t)).2])],
    by linarith only [side 1 (fun t => by linarith [(abs_le.mp (hM t)).1])]⟩

/-- The local defect vanishes at both endpoints of the CFL interval. -/
theorem truncation_interpolation_le (f : ℝ → ℝ) (a dt dx M : ℝ)
    (h : CFL a dt dx) (hp : Function.Periodic f ((G.cells : ℝ) * dx))
    (hf : ContDiff ℝ 2 f) (hM : ∀ x, |iteratedDeriv 2 f x| ≤ M) (n : ℕ) :
    supNorm (truncation (G := G) f a dt dx n) ≤
      M / 2 * courant a dt dx * (1 - courant a dt dx) * dx ^ 2 := by
  have hc := courant_nonnegative a dt dx h.1
  have hc' := sub_nonneg.mpr h.2
  have hM' := (abs_nonneg _).trans (hM 0)
  unfold supNorm
  refine (pi_norm_le_iff_of_nonneg (by positivity)).2 (fun j => ?_)
  rw [Real.norm_eq_abs]
  have bound := interpolation_error_le f M hf hM (samplePoint dx j - a * n * dt)
  rcases lt_trichotomy a 0 with ha | rfl | ha
  · rw [truncation_apply_neg f a dt dx ha h.1 hp]
    exact bound dx _ hc h.2
  · simp [truncation, update_zeroVelocity dt dx h.1, exactState, courant]
  · rw [truncation_apply f a dt dx ha h.1 hp]
    simpa only [mul_neg, ← sub_eq_add_neg, neg_sq] using bound (-dx) _ hc h.2

/-- An initial sampling error adds at most its original norm at any later step. -/
theorem upwind_error_le_of_initial (v : PeriodicGrid.State G) (f : ℝ → ℝ) (a dt dx M : ℝ)
    (h : CFL a dt dx) (hp : Function.Periodic f ((G.cells : ℝ) * dx))
    (hf : ContDiff ℝ 2 f) (hM : ∀ x, |iteratedDeriv 2 f x| ≤ M) (n : ℕ) :
    supNorm ((update a dt dx)^[n] v - exactState f a dt dx n) ≤
      supNorm (v - exactState f a dt dx 0) + M / 2 * (1 - courant a dt dx) * |a| * (n * dt) * dx := by
  let w := exactState (G := G) f a dt dx
  have hτ (k : ℕ) : supNorm (update a dt dx (w k) - w (k + 1)) ≤
      M / 2 * courant a dt dx * (1 - courant a dt dx) * dx ^ 2 := by
    unfold supNorm
    rw [norm_sub_rev]
    exact truncation_interpolation_le f a dt dx M h hp hf hM k
  have e := iterate_error_le _ (update_supNormNonexpansive a dt dx h) v w _ hτ n
  refine e.trans_eq (congrArg (supNorm (v - w 0) + ·) ?_)
  have hdx := h.1.2.ne'
  unfold courant
  field_simp

/-- Global discretization error for every velocity, including zero. -/
theorem upwind_error_le (f : ℝ → ℝ) (a dt dx M : ℝ)
    (h : CFL a dt dx) (hp : Function.Periodic f ((G.cells : ℝ) * dx))
    (hf : ContDiff ℝ 2 f) (hM : ∀ x, |iteratedDeriv 2 f x| ≤ M) (n : ℕ) :
    supNorm (numericalState (G := G) f a dt dx n - exactState f a dt dx n) ≤
      M / 2 * (1 - courant a dt dx) * |a| * (n * dt) * dx := by
  have e := upwind_error_le_of_initial (exactState (G := G) f a dt dx 0) f a dt dx M h hp hf hM n
  simpa only [numericalState, supNorm, sub_self, norm_zero, zero_add] using e

/-- Actual sup errors tend to zero on any CFL-admissible sequence with bounded
elapsed times and vanishing mesh widths. The step counts and CFL numbers can vary. -/
theorem upwind_refinement (f : ℝ → ℝ) (a M T : ℝ) (grid : ℕ → PeriodicGrid)
    (dt dx : ℕ → ℝ) (steps : ℕ → ℕ)
    (h : ∀ k, CFL a (dt k) (dx k))
    (hp : ∀ k, Function.Periodic f (((grid k).cells : ℝ) * dx k))
    (hf : ContDiff ℝ 2 f) (hM : ∀ x, |iteratedDeriv 2 f x| ≤ M)
    (ht : ∀ k, (steps k : ℝ) * dt k ≤ T)
    (hdx : Filter.Tendsto dx Filter.atTop (nhds 0)) :
    Filter.Tendsto (fun k =>
      supNorm (numericalState (G := grid k) f a (dt k) (dx k) (steps k) -
        exactState f a (dt k) (dx k) (steps k))) Filter.atTop (nhds 0) := by
  have upper : Filter.Tendsto (fun k => M / 2 * |a| * T * dx k) Filter.atTop (nhds 0) := by
    simpa using hdx.const_mul (M / 2 * |a| * T)
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds upper
    (fun _ => norm_nonneg _) (fun k => ?_)
  refine (upwind_error_le f a _ _ M (h k) (hp k) hf hM (steps k)).trans ?_
  have hm := (abs_nonneg _).trans (hM 0)
  have hc := courant_nonnegative a _ _ (h k).1
  have hdt := (h k).1.1
  have hx := (h k).1.2
  have hT := (mul_nonneg (Nat.cast_nonneg _) hdt).trans (ht k)
  have hfactor : M / 2 * (1 - courant a (dt k) (dx k)) ≤ M / 2 :=
    mul_le_of_le_one_right (by positivity) (sub_le_self _ hc)
  gcongr
  exact ht k

end CourantKernel.Upwind1DConvergence
