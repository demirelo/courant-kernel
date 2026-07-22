import CourantKernel.Convergence

/-!
# R7 — convergence of signed upwind for any nonzero velocity

Extends the R6 `a > 0` convergence certificate to `a < 0` and unifies both into a
single `a ≠ 0` first-order global error bound stated with `|a|`. R6's module and its
frozen bundle are not modified: the `a < 0` case reuses `remainder_bound` (the Taylor
bound, direction-agnostic) and `SignedUpwind.update_supNormNonexpansive` (R2 stability,
all signs) verbatim, mirroring only the sampling-shift and truncation identities.
-/

namespace CourantKernel
namespace Upwind1DConvergence

open SignedUpwind

noncomputable section

variable {G : PeriodicGrid}

/-- The periodic sampling identity in the `+1` (right-shift) direction, used by the
`a < 0` upwind stencil. Mirror of `sample_shift`. -/
theorem sample_shift_succ
    (u₀ : ℝ → ℝ) (dx c : ℝ)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (j : PeriodicGrid.Cell G) :
    u₀ (samplePoint dx (j + 1) - c) = u₀ (samplePoint dx j + dx - c) := by
  have hzero :
      ((((j + 1).val : ℤ) - ((j.val : ℤ) + 1) : ℤ) : ZMod G.cells) = 0 := by
    push_cast
    simp only [ZMod.natCast_zmod_val]
    ring
  have hdvd : (G.cells : ℤ) ∣ (((j + 1).val : ℤ) - ((j.val : ℤ) + 1)) :=
    (ZMod.intCast_zmod_eq_zero_iff_dvd _ _).mp hzero
  obtain ⟨k, hk⟩ := hdvd
  have hval : ((j + 1).val : ℝ) = (j.val : ℝ) + 1 + (G.cells : ℝ) * (k : ℝ) := by
    have h2 : ((j + 1).val : ℤ) = ((j.val : ℤ) + 1) + (G.cells : ℤ) * k := by linarith
    exact_mod_cast h2
  have hpt : samplePoint dx (j + 1) - c
      = (samplePoint dx j + dx - c) - (-k : ℝ) * ((G.cells : ℝ) * dx) := by
    simp only [samplePoint, hval]; ring
  rw [hpt]
  simpa using hper.sub_int_mul_eq (-k)

/-- One upwind step on the sampled exact solution for `a < 0`, in shifted-sample form:
the `j`-th updated value uses `u₀` at the physically shifted point `xⱼ + Δx`. -/
theorem update_exactState_apply_neg
    (u₀ : ℝ → ℝ) (a dt dx : ℝ) (ha : a < 0) (hstep : StepAdmissible dt dx)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (n : ℕ) (j : PeriodicGrid.Cell G) :
    update a dt dx (exactState u₀ a dt dx n) j
      = (1 - courant a dt dx) * exactState u₀ a dt dx n j
        + courant a dt dx * u₀ (samplePoint dx j + dx - a * n * dt) := by
  rw [update_of_negativeVelocity a dt dx ha hstep]
  simp only [exactState]
  rw [sample_shift_succ u₀ dx (a * (n : ℝ) * dt) hper j]

/-- `courant · Δx = -(a · Δt)` in the `a < 0`, `Δx > 0` regime. -/
theorem courant_mul_dx_neg (a dt dx : ℝ) (ha : a < 0) (hstep : StepAdmissible dt dx) :
    courant a dt dx * dx = -(a * dt) := by
  have hdx : (0 : ℝ) < dx := hstep.2
  simp only [courant, abs_of_neg ha]
  field_simp

/-- The `a < 0` truncation in shifted-difference form at `y = xⱼ − a·n·Δt`. -/
theorem truncation_apply_neg
    (u₀ : ℝ → ℝ) (a dt dx : ℝ) (ha : a < 0) (hstep : StepAdmissible dt dx)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (n : ℕ) (j : PeriodicGrid.Cell G) :
    truncation u₀ a dt dx n j
      = (u₀ (samplePoint dx j - a * (n : ℝ) * dt + courant a dt dx * dx)
           - u₀ (samplePoint dx j - a * (n : ℝ) * dt))
        - courant a dt dx
            * (u₀ (samplePoint dx j - a * (n : ℝ) * dt + dx)
               - u₀ (samplePoint dx j - a * (n : ℝ) * dt)) := by
  have hcourant := courant_mul_dx_neg a dt dx ha hstep
  simp only [truncation]
  rw [update_exactState_apply_neg u₀ a dt dx ha hstep hper n j]
  simp only [exactState, Nat.cast_add, Nat.cast_one]
  rw [show samplePoint dx j - a * ((n : ℝ) + 1) * dt
        = samplePoint dx j - a * (n : ℝ) * dt + courant a dt dx * dx from by
    rw [hcourant]; ring]
  rw [show samplePoint dx j + dx - a * (n : ℝ) * dt
        = samplePoint dx j - a * (n : ℝ) * dt + dx from by ring]
  ring

/-- The `a < 0` second-order local truncation bound: `‖τⁿ‖∞ ≤ M·ν(1+ν)·Δx²`. -/
theorem truncation_supNorm_le_neg
    (u₀ : ℝ → ℝ) (a dt dx M : ℝ) (ha : a < 0) (hstep : StepAdmissible dt dx)
    (hCFL : CFL a dt dx)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (hsmooth : ContDiff ℝ 2 u₀)
    (hM : ∀ x, |iteratedDeriv 2 u₀ x| ≤ M)
    (n : ℕ) :
    GridOperator.supNorm (truncation (G := G) u₀ a dt dx n)
      ≤ M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2 := by
  have hu1 : Differentiable ℝ u₀ := hsmooth.differentiable (by norm_num)
  have hu2 : Differentiable ℝ (deriv u₀) := hsmooth.differentiable_deriv_two
  have htri : ∀ A B : ℝ, |A - B| ≤ |A| + |B| := fun A B => by
    rw [sub_eq_add_neg]; exact (abs_add_le A (-B)).trans_eq (by rw [abs_neg])
  have hdd : deriv (deriv u₀) = iteratedDeriv 2 u₀ := by
    rw [iteratedDeriv_succ, iteratedDeriv_one]
  have hM' : ∀ x, |deriv (deriv u₀) x| ≤ M := by intro x; rw [hdd]; exact hM x
  have hM0 : 0 ≤ M := le_trans (abs_nonneg _) (hM 0)
  have hc : (0 : ℝ) ≤ courant a dt dx := courant_nonnegative a dt dx hstep
  have hc1 : courant a dt dx ≤ 1 := hCFL.2
  have hbound : ∀ j : PeriodicGrid.Cell G,
      |truncation u₀ a dt dx n j| ≤ M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2 := by
    intro j
    set y := samplePoint dx j - a * (n : ℝ) * dt with hy
    set c := courant a dt dx with hc_def
    rw [truncation_apply_neg u₀ a dt dx ha hstep hper n j]
    -- The `+`-direction remainder bound, obtained from `remainder_bound` at `−t`.
    have rem_plus : ∀ t : ℝ, |u₀ (y + t) - u₀ y - t * deriv u₀ y| ≤ M * t ^ 2 := by
      intro t
      have h := remainder_bound u₀ M hu1 hu2 hM' y (-t)
      rw [show y - -t = y + t from by ring] at h
      simpa [neg_mul, neg_sq, sub_eq_add_neg] using h
    -- τ = φ(c·dx) − c·φ(dx), where φ(t) = u₀(y+t) − u₀ y − t·u₀'(y).
    have hrw :
        (u₀ (y + c * dx) - u₀ y) - c * (u₀ (y + dx) - u₀ y)
          = (u₀ (y + c * dx) - u₀ y - (c * dx) * deriv u₀ y)
            - c * (u₀ (y + dx) - u₀ y - dx * deriv u₀ y) := by ring
    rw [hrw]
    calc |(u₀ (y + c * dx) - u₀ y - (c * dx) * deriv u₀ y)
            - c * (u₀ (y + dx) - u₀ y - dx * deriv u₀ y)|
        ≤ |u₀ (y + c * dx) - u₀ y - (c * dx) * deriv u₀ y|
            + |c * (u₀ (y + dx) - u₀ y - dx * deriv u₀ y)| := htri _ _
      _ = |u₀ (y + c * dx) - u₀ y - (c * dx) * deriv u₀ y|
            + c * |u₀ (y + dx) - u₀ y - dx * deriv u₀ y| := by
              rw [abs_mul, abs_of_nonneg hc]
      _ ≤ M * (c * dx) ^ 2 + c * (M * dx ^ 2) := by
              exact add_le_add (rem_plus (c * dx)) (mul_le_mul_of_nonneg_left (rem_plus dx) hc)
      _ ≤ M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2 := by
              rw [← hc_def]; nlinarith [sq_nonneg dx, hc, hc1, hM0, sq_nonneg (c * dx)]
  have hB : (0 : ℝ) ≤ M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2 := by
    have : (0 : ℝ) ≤ 1 + courant a dt dx := by linarith
    positivity
  simp only [GridOperator.supNorm]
  rw [pi_norm_le_iff_of_nonneg hB]
  intro j
  rw [Real.norm_eq_abs]
  exact hbound j

/-- `a < 0` error accumulation, mirroring R6's `error_supNorm_le`. -/
theorem error_supNorm_le_neg
    (u₀ : ℝ → ℝ) (a dt dx M : ℝ) (ha : a < 0) (hstep : StepAdmissible dt dx)
    (hCFL : CFL a dt dx)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (hsmooth : ContDiff ℝ 2 u₀)
    (hM : ∀ x, |iteratedDeriv 2 u₀ x| ≤ M)
    (n : ℕ) :
    GridOperator.supNorm
        (numericalState (G := G) u₀ a dt dx n - exactState (G := G) u₀ a dt dx n)
      ≤ (n : ℝ) * (M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2) := by
  induction n with
  | zero =>
    simp only [numericalState, Function.iterate_zero, id_eq, sub_self, Nat.cast_zero, zero_mul]
    simp [GridOperator.supNorm]
  | succ n ih =>
    have hnum : numericalState (G := G) u₀ a dt dx (n + 1)
        = update a dt dx (numericalState (G := G) u₀ a dt dx n) := by
      show (update a dt dx)^[n + 1] (exactState (G := G) u₀ a dt dx 0)
        = update a dt dx ((update a dt dx)^[n] (exactState (G := G) u₀ a dt dx 0))
      rw [Function.iterate_succ']; rfl
    have e1 : numericalState (G := G) u₀ a dt dx (n + 1) - exactState (G := G) u₀ a dt dx (n + 1)
        = (update a dt dx (numericalState (G := G) u₀ a dt dx n)
            - update a dt dx (exactState (G := G) u₀ a dt dx n))
          - truncation u₀ a dt dx n := by
      funext j
      simp only [Pi.sub_apply, hnum, truncation]
      ring
    have hstab := update_supNormNonexpansive a dt dx hCFL
      (numericalState (G := G) u₀ a dt dx n) (exactState (G := G) u₀ a dt dx n)
    have htrunc := truncation_supNorm_le_neg u₀ a dt dx M ha hstep hCFL hper hsmooth hM n
    have key : GridOperator.supNorm
        (numericalState (G := G) u₀ a dt dx (n + 1) - exactState (G := G) u₀ a dt dx (n + 1))
        ≤ GridOperator.supNorm (numericalState (G := G) u₀ a dt dx n - exactState (G := G) u₀ a dt dx n)
          + M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2 := by
      rw [e1]
      calc GridOperator.supNorm
            ((update a dt dx (numericalState (G := G) u₀ a dt dx n)
              - update a dt dx (exactState (G := G) u₀ a dt dx n)) - truncation u₀ a dt dx n)
          ≤ GridOperator.supNorm (update a dt dx (numericalState (G := G) u₀ a dt dx n)
              - update a dt dx (exactState (G := G) u₀ a dt dx n))
            + GridOperator.supNorm (truncation u₀ a dt dx n) := by
            simp only [GridOperator.supNorm]; exact norm_sub_le _ _
        _ ≤ GridOperator.supNorm
              (numericalState (G := G) u₀ a dt dx n - exactState (G := G) u₀ a dt dx n)
            + M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2 := by
            gcongr
    calc GridOperator.supNorm
          (numericalState (G := G) u₀ a dt dx (n + 1) - exactState (G := G) u₀ a dt dx (n + 1))
        ≤ GridOperator.supNorm (numericalState (G := G) u₀ a dt dx n - exactState (G := G) u₀ a dt dx n)
          + M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2 := key
      _ ≤ (n : ℝ) * (M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2)
          + M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2 := by gcongr
      _ = ((n : ℝ) + 1) * (M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2) := by ring
      _ = ((n + 1 : ℕ) : ℝ) * (M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2) := by
          push_cast; ring

/-- First-order global error bound for `a < 0`, stated with `|a| = -a`. -/
theorem upwind_global_error_bound_neg
    (u₀ : ℝ → ℝ) (a dt dx M : ℝ) (ha : a < 0) (hstep : StepAdmissible dt dx)
    (hCFL : CFL a dt dx)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (hsmooth : ContDiff ℝ 2 u₀)
    (hM : ∀ x, |iteratedDeriv 2 u₀ x| ≤ M)
    (n : ℕ) :
    GridOperator.supNorm
        (numericalState (G := G) u₀ a dt dx n - exactState (G := G) u₀ a dt dx n)
      ≤ (1 + courant a dt dx) * |a| * ((n : ℝ) * dt) * M * dx := by
  have h := error_supNorm_le_neg u₀ a dt dx M ha hstep hCFL hper hsmooth hM n
  have heq : (n : ℝ) * (M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2)
      = (1 + courant a dt dx) * |a| * ((n : ℝ) * dt) * M * dx := by
    rw [show courant a dt dx = |a| * dt / dx from rfl, abs_of_neg ha]
    have hdx : dx ≠ 0 := ne_of_gt hstep.2
    field_simp
  rw [heq] at h
  exact h


/-- Unified first-order global error bound for any nonzero velocity `a ≠ 0`,
stated with `|a|`. Subsumes R6's `a > 0` result. -/
theorem upwind_global_error_bound_general
    (u₀ : ℝ → ℝ) (a dt dx M : ℝ) (ha : a ≠ 0) (hstep : StepAdmissible dt dx)
    (hCFL : CFL a dt dx)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (hsmooth : ContDiff ℝ 2 u₀)
    (hM : ∀ x, |iteratedDeriv 2 u₀ x| ≤ M)
    (n : ℕ) :
    GridOperator.supNorm
        (numericalState (G := G) u₀ a dt dx n - exactState (G := G) u₀ a dt dx n)
      ≤ (1 + courant a dt dx) * |a| * ((n : ℝ) * dt) * M * dx := by
  rcases lt_or_gt_of_ne ha with hlt | hgt
  · exact upwind_global_error_bound_neg u₀ a dt dx M hlt hstep hCFL hper hsmooth hM n
  · have h := upwind_global_error_bound u₀ a dt dx M hgt hstep hCFL hper hsmooth hM n
    rwa [abs_of_pos hgt]

/-- Fixed-`ν` convergence of the unified `a ≠ 0` ceiling: the error bound is a fixed
multiple of `Δx`, hence `→ 0` as `Δx → 0⁺`. -/
theorem upwind_convergence_general (a M T ν : ℝ) :
    Filter.Tendsto (fun dx : ℝ => (1 + ν) * |a| * T * M * dx)
      (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
  have hcont : Continuous (fun dx : ℝ => (1 + ν) * |a| * T * M * dx) := by fun_prop
  have h := hcont.tendsto 0
  simp only [mul_zero] at h
  exact h.mono_left nhdsWithin_le_nhds

end

end Upwind1DConvergence
end CourantKernel
