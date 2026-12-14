import CourantKernel.Walk
import CourantKernel.Fluid

namespace CourantKernel.Walk
open Chebyshev Residual Stencil

example : ∀ {I : Type*} (n : ℕ) (b : ℚ) (c : ℕ → ℚ) (v : ℕ → I → ℚ) (i : I),
    mix n b (transition n c) v i = transport n b c v i :=
  @step_mix

example : ∀ {I : Type*} [Add I] (s : I → List (ℚ × I)) (n K : ℕ) (b ρ e r : ℚ)
    (d : ℕ → ℚ) (u out : I → ℚ) (v : ℕ → I → ℚ)
    (_hn : ∀ i, ∀ t ∈ s i, 0 ≤ t.1) (_hρ : ∀ i, weightSum (s i) ≤ ρ)
    (_h0 : ∀ i, |u i - (b + v 0 i)| ≤ e)
    (_hd : ∀ k < K, ∀ i, |errorTerm (operator s) n b v k i| ≤ d k)
    (_hr : ∀ i, |mix n b (weights n K) v i - out i| ≤ r) (i : I),
    |(applyRows s)^[K] u i - out i| ≤ budget ρ e d K + r :=
  @walk_bound

end CourantKernel.Walk

namespace CourantKernel.Fluid

example : ∀ (x y : ℝ),
    max 0 (min x y) + min 0 (max x y) = branched x y :=
  @clamp_eq

example : ∀ (x y r s : ℝ) (_hr : 0 < r) (_hs : 0 < s),
    ((x+y)/2)^2 / ((r+s)/2) ≤ (x^2/r + y^2/s)/2 :=
  @kinetic

example : ∀ (γ r s x y z a b c M N L E F : ℝ)
    (_hg : 1 < γ) (_hr : 0 < r) (_hs : 0 < s) (_hm : L ≤ (M+N)/2)
    (_hp : 0 < pressure γ r x y z M E) (_hq : 0 < pressure γ s a b c N F),
    0 < pressure γ ((r+s)/2) ((x+a)/2) ((y+b)/2) ((z+c)/2) L ((E+F)/2) :=
  @pressure_average

example : ∀ (x y z a b c : ℝ),
    ((x+a)/2)^2 + ((y+b)/2)^2 + ((z+c)/2)^2 ≤
      (x^2+y^2+z^2 + (a^2+b^2+c^2))/2 :=
  @magnetic_average

example : ∀ (a b t : ℝ),
    (a+(b+t))^2 - 4*a*b = (a-(b+t))^2 + 4*a*t :=
  @discriminant

example : ∀ (a b t : ℝ) (_ha : 0 ≤ a) (_ht : 0 ≤ t),
    fastSquared a b t ^ 2 - (a+(b+t))*fastSquared a b t + a*b = 0 :=
  @fast_root

example : ∀ (a b t : ℝ) (_ha : 0 ≤ a) (_hb : 0 ≤ b) (_ht : 0 ≤ t),
    max a (b+t) ≤ fastSquared a b t ∧ fastSquared a b t ≤ a+(b+t) :=
  @fast_bounds

end CourantKernel.Fluid
