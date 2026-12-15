import CourantKernel.TensorFlux

namespace CourantKernel.TensorFlux

example : ∀ (p : Quad) (x : ℝ),
    HasDerivAt (poly p) (poly (grad p) x) x :=
  @gradient

example : ∀ (a b c d e f g : ℝ),
    (∫ x in (-1 : ℝ)..1, a + b*x + c*x^2 + d*x^3 + e*x^4 + f*x^5 + g*x^6) =
      2*a + 2*c/3 + 2*e/5 + 2*g/7 :=
  @moment_six

example : ∀ (p q r : Quad),
    (∫ x in (-1 : ℝ)..1, poly p x * poly q x * poly r x) = (triple p q r : ℝ) :=
  @triple_integral

example : ∀ (n : ℕ) (a : Fin n → ℝ) (X Y : Fin n → Quad) (u v : Quad),
    (∫ x in (-1 : ℝ)..1, ∫ y in (-1 : ℝ)..1,
      poly u x * poly v y * (field n a X Y x y)^2/2) = contract n a X Y u v :=
  @weak_volume

example : ∀ (n : ℕ) (a : Fin n → ℝ) (X Y : Fin n → Quad) (u v : Quad),
    (∫ x in (-1 : ℝ)..1, ∫ y in (-1 : ℝ)..1,
      poly u x * poly v y * (field n a X Y x y)^2/2) =
    ∑ t : Fin n × Fin n, if t.1 ≤ t.2 then
      (a t.1 * a t.2) * (merged t.1 t.2
        (pair u v (X t.1) (Y t.1) (X t.2) (Y t.2))
        (pair u v (X t.2) (Y t.2) (X t.1) (Y t.1)) : ℝ) else 0 :=
  @merged_volume

end CourantKernel.TensorFlux
