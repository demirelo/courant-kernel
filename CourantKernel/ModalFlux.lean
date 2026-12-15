import CourantKernel.BurgersDG
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Mul

/-! Exact integration of the inviscid Burgers weak volume terms. -/
namespace CourantKernel.ModalFlux
open BurgersDG
noncomputable section

def primitive (a b c d e f x : ℝ) :=
  a*x + b*x^2/2 + c*x^3/3 + d*x^4/4 + e*x^5/5 + f*x^6/6

theorem moment (a b c d e f : ℝ) :
    (∫ x in (-1 : ℝ)..1, a + b*x + c*x^2 + d*x^3 + e*x^4 + f*x^5) =
      2*a + 2*c/3 + 2*e/5 := by
  have h (x : ℝ) (_hx : x ∈ Set.uIcc (-1 : ℝ) 1) :
      HasDerivAt (primitive a b c d e f) (a + b*x + c*x^2 + d*x^3 + e*x^4 + f*x^5) x := by
    have t := hasDerivAt_id' x
    have s := (((((t.const_mul a).add (((t.pow 2).const_mul b).div_const 2)).add
      (((t.pow 3).const_mul c).div_const 3)).add (((t.pow 4).const_mul d).div_const 4)).add
      (((t.pow 5).const_mul e).div_const 5)).add (((t.pow 6).const_mul f).div_const 6)
    norm_num at s
    convert s using 1
    all_goals first | rfl | ring
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt h (by
    apply Continuous.intervalIntegrable
    fun_prop)]
  unfold primitive
  ring

theorem linear_test (a b c : ℝ) :
    (∫ x in (-1 : ℝ)..1, (node a b c x)^2/2) = a^2 + b^2/3 + c^2/5 := by
  let u := a-c/2
  let v := 3*c/2
  have h := moment (u^2/2) (u*b) (b^2/2+u*v) (b*v) (v^2/2) 0
  convert h using 1
  · apply intervalIntegral.integral_congr
    intro x _
    unfold node u v
    ring
  · unfold u v
    ring

theorem quadratic_test (a b c : ℝ) :
    (∫ x in (-1 : ℝ)..1, 3*x*(node a b c x)^2/2) = 2*a*b + 4*b*c/5 := by
  let u := a-c/2
  let v := 3*c/2
  have h := moment 0 (3*u^2/2) (3*u*b) (3*b^2/2+3*u*v) (3*b*v) (3*v^2/2)
  convert h using 1
  · apply intervalIntegral.integral_congr
    intro x _
    unfold node u v
    ring
  · unfold u v
    ring

end
end CourantKernel.ModalFlux
