import CourantKernel.Upwind
import Mathlib.Analysis.Calculus.ContDiff.Deriv
import Mathlib.Analysis.Calculus.IteratedDeriv.Defs
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Algebra.Ring.Periodic

/-!
# R6 — first-order convergence of signed upwind (exact reals)

Lax-equivalence in miniature for the `a > 0` signed-upwind scheme on a periodic
grid: the already-certified stability contract `SignedUpwind.update_supNormNonexpansive`
supplies the stability half, and this module supplies consistency (a second-order
local truncation bound via Taylor's theorem) and the error-accumulation assembly,
yielding an explicit first-order global error bound and a `Δx → 0` corollary.

Everything is over exact reals; no floating-point or generated-driver claim.
-/

namespace CourantKernel
namespace Upwind1DConvergence

open SignedUpwind

noncomputable section

variable {G : PeriodicGrid}

/-- Grid sample point `xⱼ = j·Δx`, with `j` via its canonical `ZMod` representative. -/
def samplePoint (dx : ℝ) (j : PeriodicGrid.Cell G) : ℝ := (j.val : ℝ) * dx

/-- Exact advection solution `u₀(x − a t)` sampled on the grid at time level `n`. -/
def exactState (u₀ : ℝ → ℝ) (a dt dx : ℝ) (n : ℕ) : PeriodicGrid.State G :=
  fun j => u₀ (samplePoint dx j - a * n * dt)

/-- `n` upwind steps applied to the exactly-sampled initial data. -/
def numericalState (u₀ : ℝ → ℝ) (a dt dx : ℝ) (n : ℕ) : PeriodicGrid.State G :=
  (update a dt dx)^[n] (exactState u₀ a dt dx 0)

/-- Local truncation error: the exact solution's failure to satisfy one scheme step. -/
def truncation (u₀ : ℝ → ℝ) (a dt dx : ℝ) (n : ℕ) : PeriodicGrid.State G :=
  fun j => exactState u₀ a dt dx (n + 1) j
    - update a dt dx (exactState u₀ a dt dx n) j

/-- The periodic sampling identity: shifting the cell index by one (with wraparound)
is exactly a `Δx` shift of the continuous argument, because `u₀` has period `N·Δx`. -/
theorem sample_shift
    (u₀ : ℝ → ℝ) (dx c : ℝ)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (j : PeriodicGrid.Cell G) :
    u₀ (samplePoint dx (j - 1) - c) = u₀ (samplePoint dx j - dx - c) := by
  -- `(j - 1).val ≡ j.val - 1  (mod N)`, so the two sample offsets differ by an
  -- integer multiple of the period `N·Δx`.
  have hzero :
      ((((j.val : ℤ) - 1) - ((j - 1).val : ℤ) : ℤ) : ZMod G.cells) = 0 := by
    push_cast
    simp only [ZMod.natCast_zmod_val]
    ring
  have hdvd : (G.cells : ℤ) ∣ (((j.val : ℤ) - 1) - ((j - 1).val : ℤ)) :=
    (ZMod.intCast_zmod_eq_zero_iff_dvd _ _).mp hzero
  obtain ⟨k, hk⟩ := hdvd
  have hval : ((j - 1).val : ℝ) = (j.val : ℝ) - 1 - (G.cells : ℝ) * (k : ℝ) := by
    have h2 : ((j - 1).val : ℤ) = ((j.val : ℤ) - 1) - (G.cells : ℤ) * k := by linarith
    exact_mod_cast h2
  have hpt : samplePoint dx (j - 1) - c
      = (samplePoint dx j - dx - c) - (k : ℝ) * ((G.cells : ℝ) * dx) := by
    simp only [samplePoint, hval]; ring
  rw [hpt]
  exact hper.sub_int_mul_eq k

/-- One upwind step on the sampled exact solution, in shifted-sample form:
the `j`-th updated value uses `u₀` at the physically shifted point `xⱼ − Δx`. -/
theorem update_exactState_apply
    (u₀ : ℝ → ℝ) (a dt dx : ℝ) (ha : 0 < a) (hstep : StepAdmissible dt dx)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (n : ℕ) (j : PeriodicGrid.Cell G) :
    update a dt dx (exactState u₀ a dt dx n) j
      = (1 - courant a dt dx) * exactState u₀ a dt dx n j
        + courant a dt dx * u₀ (samplePoint dx j - dx - a * n * dt) := by
  rw [update_of_nonnegativeVelocity a dt dx ha.le hstep]
  simp only [exactState]
  rw [sample_shift u₀ dx (a * (n : ℝ) * dt) hper j]

/-- `courant · Δx = a · Δt` in the `a > 0`, `Δx > 0` regime. -/
theorem courant_mul_dx (a dt dx : ℝ) (ha : 0 < a) (hstep : StepAdmissible dt dx) :
    courant a dt dx * dx = a * dt := by
  have hdx : (0 : ℝ) < dx := hstep.2
  simp only [courant, abs_of_pos ha]
  field_simp

/-- The truncation in shifted-difference form at `y = xⱼ − a·n·Δt`. -/
theorem truncation_apply
    (u₀ : ℝ → ℝ) (a dt dx : ℝ) (ha : 0 < a) (hstep : StepAdmissible dt dx)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (n : ℕ) (j : PeriodicGrid.Cell G) :
    truncation u₀ a dt dx n j
      = (u₀ (samplePoint dx j - a * (n : ℝ) * dt - courant a dt dx * dx)
           - u₀ (samplePoint dx j - a * (n : ℝ) * dt))
        - courant a dt dx
            * (u₀ (samplePoint dx j - a * (n : ℝ) * dt - dx)
               - u₀ (samplePoint dx j - a * (n : ℝ) * dt)) := by
  have hcourant := courant_mul_dx a dt dx ha hstep
  simp only [truncation]
  rw [update_exactState_apply u₀ a dt dx ha hstep hper n j]
  simp only [exactState, Nat.cast_add, Nat.cast_one]
  rw [show samplePoint dx j - a * ((n : ℝ) + 1) * dt
        = samplePoint dx j - a * (n : ℝ) * dt - courant a dt dx * dx from by
    rw [hcourant]; ring]
  rw [show samplePoint dx j - dx - a * (n : ℝ) * dt
        = samplePoint dx j - a * (n : ℝ) * dt - dx from by ring]
  ring

/-- First-order Taylor remainder bound: if `deriv u₀` has derivative bounded by `M`,
`|u₀(y − s) − u₀ y + s·u₀'(y)| ≤ M·s²`. (Constant `M`; within a factor 2 of the sharp `M/2`.) -/
theorem remainder_bound
    (u₀ : ℝ → ℝ) (M : ℝ)
    (hu1 : Differentiable ℝ u₀)
    (hu2 : Differentiable ℝ (deriv u₀))
    (hM : ∀ x, |deriv (deriv u₀) x| ≤ M)
    (y s : ℝ) :
    |u₀ (y - s) - u₀ y + s * deriv u₀ y| ≤ M * s ^ 2 := by
  have hM0 : 0 ≤ M := le_trans (abs_nonneg _) (hM 0)
  -- `deriv u₀` is `M`-Lipschitz.
  have hLip : ∀ p q : ℝ, |deriv u₀ p - deriv u₀ q| ≤ M * |p - q| := by
    intro p q
    have h := (convex_uIcc q p).norm_image_sub_le_of_norm_hasDerivWithin_le
      (f := deriv u₀) (f' := deriv (deriv u₀)) (C := M)
      (fun x _ => (hu2 x).hasDerivAt.hasDerivWithinAt)
      (fun x _ => by rw [Real.norm_eq_abs]; exact hM x)
      Set.left_mem_uIcc Set.right_mem_uIcc
    rw [Real.norm_eq_abs, Real.norm_eq_abs] at h
    exact h
  have hFderiv : ∀ t, HasDerivAt (fun t => u₀ (y - t) - u₀ y + t * deriv u₀ y)
      (deriv u₀ y - deriv u₀ (y - t)) t := by
    intro t
    have h1 : HasDerivAt (fun t : ℝ => y - t) (-1 : ℝ) t := by
      simpa using (hasDerivAt_id t).const_sub y
    have h2 : HasDerivAt (fun t : ℝ => u₀ (y - t)) (-(deriv u₀ (y - t))) t := by
      have hc := (hu1 (y - t)).hasDerivAt.comp t h1
      simpa [Function.comp_def] using hc
    have h3 : HasDerivAt (fun t : ℝ => t * deriv u₀ y) (deriv u₀ y) t := by
      simpa using (hasDerivAt_id t).mul_const (deriv u₀ y)
    have hsum := (h2.sub_const (u₀ y)).add h3
    rw [show deriv u₀ y - deriv u₀ (y - t) = -(deriv u₀ (y - t)) + deriv u₀ y from by ring]
    exact hsum
  have habs_le : ∀ t ∈ Set.uIcc (0 : ℝ) s, |t| ≤ |s| := by
    intro t ht
    rcases Set.mem_uIcc.mp ht with ⟨h1, h2⟩ | ⟨h1, h2⟩
    · rw [abs_of_nonneg h1, abs_of_nonneg (h1.trans h2)]; exact h2
    · rw [abs_of_nonpos h2, abs_of_nonpos (h2.trans' h1)]; linarith
  have hbound : ∀ t ∈ Set.uIcc (0 : ℝ) s,
      ‖deriv u₀ y - deriv u₀ (y - t)‖ ≤ M * |s| := by
    intro t ht
    rw [Real.norm_eq_abs]
    calc |deriv u₀ y - deriv u₀ (y - t)|
        ≤ M * |y - (y - t)| := hLip y (y - t)
      _ = M * |t| := by rw [show y - (y - t) = t by ring]
      _ ≤ M * |s| := mul_le_mul_of_nonneg_left (habs_le t ht) hM0
  have hFbound := (convex_uIcc (0 : ℝ) s).norm_image_sub_le_of_norm_hasDerivWithin_le
    (f := fun t => u₀ (y - t) - u₀ y + t * deriv u₀ y)
    (f' := fun t => deriv u₀ y - deriv u₀ (y - t)) (C := M * |s|)
    (fun t _ => (hFderiv t).hasDerivWithinAt) hbound Set.left_mem_uIcc Set.right_mem_uIcc
  simp only [sub_self, zero_mul, add_zero, sub_zero, Real.norm_eq_abs] at hFbound
  calc |u₀ (y - s) - u₀ y + s * deriv u₀ y| ≤ M * |s| * |s| := hFbound
    _ = M * s ^ 2 := by rw [mul_assoc, abs_mul_abs_self]; ring

/-- The second-order local truncation bound: `‖τⁿ‖∞ ≤ M·ν(1+ν)·Δx²`. -/
theorem truncation_supNorm_le
    (u₀ : ℝ → ℝ) (a dt dx M : ℝ) (ha : 0 < a) (hstep : StepAdmissible dt dx)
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
  have hdx0 : (0 : ℝ) ≤ dx ^ 2 := sq_nonneg _
  have hbound : ∀ j : PeriodicGrid.Cell G,
      |truncation u₀ a dt dx n j| ≤ M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2 := by
    intro j
    set y := samplePoint dx j - a * (n : ℝ) * dt with hy
    set c := courant a dt dx with hc_def
    rw [truncation_apply u₀ a dt dx ha hstep hper n j]
    -- τ = φ(c·dx) − c·φ(dx), where φ(s) = u₀(y−s) − u₀ y + s·u₀'(y)
    have hrw :
        (u₀ (y - c * dx) - u₀ y) - c * (u₀ (y - dx) - u₀ y)
          = (u₀ (y - c * dx) - u₀ y + (c * dx) * deriv u₀ y)
            - c * (u₀ (y - dx) - u₀ y + dx * deriv u₀ y) := by ring
    rw [hrw]
    have hb1 := remainder_bound u₀ M hu1 hu2 hM' y (c * dx)
    have hb2 := remainder_bound u₀ M hu1 hu2 hM' y dx
    calc |(u₀ (y - c * dx) - u₀ y + (c * dx) * deriv u₀ y)
            - c * (u₀ (y - dx) - u₀ y + dx * deriv u₀ y)|
        ≤ |u₀ (y - c * dx) - u₀ y + (c * dx) * deriv u₀ y|
            + |c * (u₀ (y - dx) - u₀ y + dx * deriv u₀ y)| := htri _ _
      _ = |u₀ (y - c * dx) - u₀ y + (c * dx) * deriv u₀ y|
            + c * |u₀ (y - dx) - u₀ y + dx * deriv u₀ y| := by
              rw [abs_mul, abs_of_nonneg hc]
      _ ≤ M * (c * dx) ^ 2 + c * (M * dx ^ 2) := by
              exact add_le_add hb1 (mul_le_mul_of_nonneg_left hb2 hc)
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

/-- Stability + consistency: the global error accumulates the truncation bound linearly.
Uses the already-certified R2 stability contract `update_supNormNonexpansive`. -/
theorem error_supNorm_le
    (u₀ : ℝ → ℝ) (a dt dx M : ℝ) (ha : 0 < a) (hstep : StepAdmissible dt dx)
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
    have htrunc := truncation_supNorm_le u₀ a dt dx M ha hstep hCFL hper hsmooth hM n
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

/-- First-order global error bound with an explicit constant, at time `tₙ = n·Δt`. -/
theorem upwind_global_error_bound
    (u₀ : ℝ → ℝ) (a dt dx M : ℝ) (ha : 0 < a) (hstep : StepAdmissible dt dx)
    (hCFL : CFL a dt dx)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (hsmooth : ContDiff ℝ 2 u₀)
    (hM : ∀ x, |iteratedDeriv 2 u₀ x| ≤ M)
    (n : ℕ) :
    GridOperator.supNorm
        (numericalState (G := G) u₀ a dt dx n - exactState (G := G) u₀ a dt dx n)
      ≤ (1 + courant a dt dx) * a * ((n : ℝ) * dt) * M * dx := by
  have h := error_supNorm_le u₀ a dt dx M ha hstep hCFL hper hsmooth hM n
  have heq : (n : ℝ) * (M * courant a dt dx * (1 + courant a dt dx) * dx ^ 2)
      = (1 + courant a dt dx) * a * ((n : ℝ) * dt) * M * dx := by
    rw [show courant a dt dx = a * dt / dx from by rw [courant, abs_of_pos ha]]
    field_simp
  rw [heq] at h
  exact h

/-- Fixed-`ν` convergence: at a fixed final time `T`, the error ceiling is a fixed
multiple of `Δx` (the bound of `upwind_global_error_bound` with `n·Δt = T`), hence `→ 0`
as `Δx → 0⁺`. -/
theorem upwind_convergence (a M T ν : ℝ) :
    Filter.Tendsto (fun dx : ℝ => (1 + ν) * a * T * M * dx)
      (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
  have hcont : Continuous (fun dx : ℝ => (1 + ν) * a * T * M * dx) := by fun_prop
  have h := hcont.tendsto 0
  simp only [mul_zero] at h
  exact h.mono_left nhdsWithin_le_nhds

end

end Upwind1DConvergence
end CourantKernel
