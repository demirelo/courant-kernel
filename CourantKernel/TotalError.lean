import CourantKernel.Refinement
import CourantKernel.FloatBridgeMultiStep

namespace CourantKernel.FloatBridge

open GridOperator SignedUpwind Upwind1DConvergence

variable {G : PeriodicGrid}

/-- Compare the modeled computed run directly with the sampled advection solution.
The three terms cover arithmetic, initialization and discretization. This uses the
R9 rounding contract, exact stencil weights and positive velocity. -/
theorem flUpdate_solution_error_le (R : RoundingModel) (v : PeriodicGrid.State G)
    (f : ℝ → ℝ) (a dt dx M : ℝ) (ha : 0 < a) (h : CFL a dt dx)
    (hsmall : 2 * R.unitRoundoff < 1)
    (hp : Function.Periodic f ((G.cells : ℝ) * dx))
    (hf : ContDiff ℝ 2 f) (hM : ∀ x, |iteratedDeriv 2 f x| ≤ M) (n : ℕ) :
    supNorm ((flUpdate R (courant a dt dx))^[n] v - exactState f a dt dx n) ≤
      ((1 + gamma 2 R.unitRoundoff) ^ n - 1) * supNorm v +
        (supNorm (v - exactState f a dt dx 0) +
          M / 2 * (1 - courant a dt dx) * |a| * (n * dt) * dx) := by
  refine (norm_sub_le_norm_sub_add_norm_sub _ ((update a dt dx)^[n] v) _).trans ?_
  exact add_le_add (flUpdate_iterate_error_le R a dt dx _ ha h rfl hsmall v n)
    (upwind_error_le_of_initial v f a dt dx M h hp hf hM n)

end CourantKernel.FloatBridge
