import CourantKernel.Grid

namespace CourantKernel.GridOperator

variable {G : PeriodicGrid}

/-- A nonexpansive step accumulates at most one local defect per step.
The reference trajectory can start at a different state. -/
theorem iterate_error_le (U : GridOperator G) (hU : SupNormNonexpansive U)
    (v : PeriodicGrid.State G) (w : ℕ → PeriodicGrid.State G) (τ : ℝ)
    (hτ : ∀ k, supNorm (U (w k) - w (k + 1)) ≤ τ) (n : ℕ) :
    supNorm (U^[n] v - w n) ≤ supNorm (v - w 0) + n * τ := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Function.iterate_succ_apply', Nat.cast_succ, add_mul, one_mul, ← add_assoc]
    calc
      _ ≤ supNorm (U (U^[n] v) - U (w n)) + supNorm (U (w n) - w (n + 1)) :=
        norm_sub_le_norm_sub_add_norm_sub _ _ _
      _ ≤ _ := add_le_add ((hU _ _).trans ih) (hτ n)

end CourantKernel.GridOperator
