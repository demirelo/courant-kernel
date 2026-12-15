import CourantKernel.BurgersDG

/-! The trial rule reserves a factor 20/19 for stage speed growth.
These are real-arithmetic implications. The implementation remeasures
the speed and rejects excess growth rather than assuming this bound. -/
namespace Tests.DGStep
open CourantKernel.BurgersDG

example (s speed measured : ℝ) (hs : 0 ≤ s)
    (trial : s * speed ≤ 19/200) (growth : measured ≤ (20/19) * speed) :
    s * measured ≤ 1/10 := by
  linarith only [mul_le_mul_of_nonneg_left growth hs, trial]

example (s speed measured : ℝ) (hs : 0 < s)
    (trial : s * speed = 1/10) (growth : speed < measured) :
    1/10 < s * measured := by
  rw [← trial]
  exact mul_lt_mul_of_pos_left growth hs

example (a b c l r s M : ℝ) (hl : bounded l) (hr : bounded r)
    (hx : bounded (node a b c (-1))) (hm : bounded (node a b c 0))
    (hy : bounded (node a b c 1)) (hs : 0 ≤ s) (hM : 0 ≤ M)
    (accepted : s*M ≤ 1/10) :
    let next := M*a + s*(flux (M*l) (M*node a b c (-1)) - flux (M*node a b c 1) (M*r))
    0 ≤ next ∧ next ≤ M := by
  exact scaled_mean a b c l r s M hl hr hx hm hy hs hM (by linarith only [accepted])

end Tests.DGStep
