import CourantKernel.FloatBridge

/-!
# R9 — multi-step floating-point error bound (conditional)

Extends the R8 one-step forward rounding-error bound (`flUpdate_error_le_update`)
to `n` iterated steps. Under the same **assumed** Higham `(1+δ)` binary64 rounding
model, the fully-computed trajectory `(flUpdate R ν)^[n] v₀` stays within an
explicit closed-form distance of the exact-real trajectory `(update a Δt Δx)^[n] v₀`:

`‖(flUpdate R ν)^[n] v₀ − (update a Δt Δx)^[n] v₀‖∞ ≤ ((1 + γ₂(u))ⁿ − 1)·‖v₀‖∞`.

For small `γ₂` this is `≈ n·γ₂·‖v₀‖∞`: roundoff grows linearly in the step count to first
order (while `n·γ₂ ≪ 1`; the exact envelope `(1+γ₂)ⁿ − 1` is geometric for unrestricted `n`).
This is the floating-point analogue of the R6/R7 convergence result.

Same claim boundary as R8: the rounding model is an assumed real-arithmetic contract,
NOT a theorem about Lean `Float` / IEEE-754; the bound is computed-vs-exact-scheme, not
vs the true PDE solution; scope is `a > 0`. See `docs/REAL-VS-FLOAT.md`.
-/

namespace CourantKernel
namespace FloatBridge

open SignedUpwind GridOperator

noncomputable section

variable {G : PeriodicGrid}

/-- One exact-real update does not increase the sup norm: `update` keeps a state inside
`[-‖w‖, ‖w‖]` (it is a convex combination of the cell values), so `‖update w‖ ≤ ‖w‖`. -/
theorem update_supNorm_le (a dt dx : ℝ) (hCFL : CFL a dt dx)
    (w : PeriodicGrid.State G) :
    supNorm (update a dt dx w) ≤ supNorm w := by
  have habs : ∀ i, |w i| ≤ ‖w‖ := fun i => by
    have h := norm_le_pi_norm w i; rwa [Real.norm_eq_abs] at h
  unfold supNorm
  refine (pi_norm_le_iff_of_nonneg (norm_nonneg w)).2 (fun j => ?_)
  rw [Real.norm_eq_abs]
  have hb := update_global_range a dt dx hCFL w (-‖w‖) ‖w‖
    (fun i => (abs_le.mp (habs i)).1) (fun i => (abs_le.mp (habs i)).2) j
  exact abs_le.mpr hb

/-- The exact-real trajectory never exceeds the initial sup norm. -/
theorem iteratedUpdate_supNorm_le (a dt dx : ℝ) (hCFL : CFL a dt dx)
    (v₀ : PeriodicGrid.State G) :
    ∀ n, supNorm ((update a dt dx)^[n] v₀) ≤ supNorm v₀ := by
  intro n
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Function.iterate_succ_apply']
    exact le_trans (update_supNorm_le a dt dx hCFL _) ih

/-- **R9 headline.** Under the assumed `(1+δ)` rounding model, `n` computed upwind steps
differ from `n` exact-real steps by at most `((1+γ₂(u))ⁿ − 1)·‖v₀‖∞`. -/
theorem flUpdate_iterate_error_le (R : RoundingModel) (a dt dx ν : ℝ)
    (ha : 0 < a) (hCFL : CFL a dt dx) (hν : ν = courant a dt dx)
    (hsmall : 2 * R.unitRoundoff < 1)
    (v₀ : PeriodicGrid.State G) (n : ℕ) :
    supNorm ((flUpdate R ν)^[n] v₀ - (update a dt dx)^[n] v₀)
      ≤ ((1 + gamma 2 R.unitRoundoff) ^ n - 1) * supNorm v₀ := by
  have hg0 : 0 ≤ gamma 2 R.unitRoundoff := by
    have hgeq : gamma 2 R.unitRoundoff
        = 2 * R.unitRoundoff / (1 - 2 * R.unitRoundoff) := by
      unfold gamma; push_cast; ring
    rw [hgeq]
    exact div_nonneg (by linarith [R.unitRoundoff_pos]) (by linarith [hsmall])
  induction n with
  | zero => simp [supNorm]
  | succ n ih =>
    have hstep :
        supNorm ((flUpdate R ν)^[n + 1] v₀ - (update a dt dx)^[n + 1] v₀)
          ≤ gamma 2 R.unitRoundoff
              * supNorm ((flUpdate R ν)^[n] v₀)
            + supNorm ((flUpdate R ν)^[n] v₀ - (update a dt dx)^[n] v₀) := by
      rw [Function.iterate_succ_apply', Function.iterate_succ_apply']
      -- split the (n+1)-step error into a local rounding term plus a contracted term
      have hsplit :
          flUpdate R ν ((flUpdate R ν)^[n] v₀) - update a dt dx ((update a dt dx)^[n] v₀)
            = (flUpdate R ν ((flUpdate R ν)^[n] v₀)
                - update a dt dx ((flUpdate R ν)^[n] v₀))
              + (update a dt dx ((flUpdate R ν)^[n] v₀)
                - update a dt dx ((update a dt dx)^[n] v₀)) := by
        rw [sub_add_sub_cancel]
      rw [hsplit]
      refine le_trans (norm_add_le _ _) ?_
      -- local one-step rounding error (R8), pointwise with U = ‖computed state‖
      have hlocal :
          supNorm (flUpdate R ν ((flUpdate R ν)^[n] v₀)
              - update a dt dx ((flUpdate R ν)^[n] v₀))
            ≤ gamma 2 R.unitRoundoff * supNorm ((flUpdate R ν)^[n] v₀) := by
        unfold supNorm
        refine (pi_norm_le_iff_of_nonneg
          (mul_nonneg hg0 (norm_nonneg _))).2 (fun j => ?_)
        rw [Real.norm_eq_abs, Pi.sub_apply]
        exact flUpdate_error_le_update R a dt dx ν (supNorm ((flUpdate R ν)^[n] v₀))
          ha hCFL hν hsmall ((flUpdate R ν)^[n] v₀)
          (fun i => by
            have h := norm_le_pi_norm ((flUpdate R ν)^[n] v₀) i
            rwa [Real.norm_eq_abs] at h) j
      -- contraction (R2 nonexpansiveness)
      have hcontract :
          supNorm (update a dt dx ((flUpdate R ν)^[n] v₀)
              - update a dt dx ((update a dt dx)^[n] v₀))
            ≤ supNorm ((flUpdate R ν)^[n] v₀ - (update a dt dx)^[n] v₀) :=
        update_supNormNonexpansive a dt dx hCFL _ _
      exact add_le_add hlocal hcontract
    -- bound the computed state's norm by the error plus the (nonexpansive) exact norm
    have hwn :
        supNorm ((flUpdate R ν)^[n] v₀)
          ≤ supNorm ((flUpdate R ν)^[n] v₀ - (update a dt dx)^[n] v₀)
            + supNorm v₀ := by
      have htri :
          supNorm ((flUpdate R ν)^[n] v₀)
            ≤ supNorm ((flUpdate R ν)^[n] v₀ - (update a dt dx)^[n] v₀)
              + supNorm ((update a dt dx)^[n] v₀) := by
        have h := norm_add_le
          ((flUpdate R ν)^[n] v₀ - (update a dt dx)^[n] v₀)
          ((update a dt dx)^[n] v₀)
        simpa only [supNorm, sub_add_cancel] using h
      exact le_trans htri
        (by linarith [iteratedUpdate_supNorm_le a dt dx hCFL v₀ n])
    -- assemble: (1+γ₂)·Eₙ + γ₂·B ≤ ((1+γ₂)^{n+1} − 1)·B
    set g := gamma 2 R.unitRoundoff with hgdef
    set p := (1 + g) ^ n with hpdef
    set En := supNorm ((flUpdate R ν)^[n] v₀ - (update a dt dx)^[n] v₀) with hEndef
    set B := supNorm v₀ with hBdef
    have hB0 : 0 ≤ B := norm_nonneg _
    have hpow : (1 + g) ^ (n + 1) = (1 + g) * p := by rw [hpdef, pow_succ']
    have hmul : (1 + g) * En ≤ (1 + g) * ((p - 1) * B) :=
      mul_le_mul_of_nonneg_left ih (by linarith)
    -- supNorm e_{n+1} ≤ g·‖wₙ‖ + Eₙ ≤ g·(Eₙ+B) + Eₙ = (1+g)Eₙ + gB
    have hchain :
        supNorm ((flUpdate R ν)^[n + 1] v₀ - (update a dt dx)^[n + 1] v₀)
          ≤ (1 + g) * En + g * B := by
      have h1 : g * supNorm ((flUpdate R ν)^[n] v₀) ≤ g * (En + B) :=
        mul_le_mul_of_nonneg_left hwn hg0
      nlinarith [hstep, h1]
    rw [hpow]
    nlinarith [hchain, hmul, hB0, hg0]

end

end FloatBridge
end CourantKernel
