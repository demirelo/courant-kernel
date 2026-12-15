import CourantKernel.ModalFlux

namespace CourantKernel.ModalFlux
open BurgersDG

example : ∀ (a b c d e f : ℝ),
    (∫ x in (-1 : ℝ)..1, a + b*x + c*x^2 + d*x^3 + e*x^4 + f*x^5) =
      2*a + 2*c/3 + 2*e/5 :=
  @moment

example : ∀ (a b c : ℝ),
    (∫ x in (-1 : ℝ)..1, (node a b c x)^2/2) = a^2 + b^2/3 + c^2/5 :=
  @linear_test

example : ∀ (a b c : ℝ),
    (∫ x in (-1 : ℝ)..1, 3*x*(node a b c x)^2/2) = 2*a*b + 4*b*c/5 :=
  @quadratic_test

end CourantKernel.ModalFlux
