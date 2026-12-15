import CourantKernel.BurgersDG

namespace CourantKernel.BurgersDG

example : ∀ (x y : ℝ) (_hx : bounded x) (_hy : bounded y),
    -y ≤ flux x y ∧ flux x y ≤ x ∧ x - 1/2 ≤ flux x y ∧ flux x y ≤ 3/2 - y :=
  @bounds

example : ∀ (a b c : ℝ),
    (node a b c (-1) + 4*node a b c 0 + node a b c 1)/6 = a :=
  @simpson

example : ∀ (a b c l r s : ℝ) (_hl : bounded l) (_hr : bounded r)
    (_hx : bounded (node a b c (-1))) (_hm : bounded (node a b c 0))
    (_hy : bounded (node a b c 1)) (_hs : 0 ≤ s) (_hc : s ≤ 1/6),
    bounded (a + s * (flux l (node a b c (-1)) - flux (node a b c 1) r)) :=
  @euler_mean

example : ∀ (u v t : ℝ) (_hu : bounded u) (_hv : bounded v) (_ht : bounded t),
    bounded ((1-t)*u + t*v) :=
  @blend

example : ∀ (a lo hi d : ℝ) (_ha : bounded a) (_hl : lo ≤ d) (_hh : d ≤ hi),
    bounded (a + scale a lo hi * d) :=
  @rescale

example : ∀ (x y M : ℝ) (_hM : 0 ≤ M),
    flux (M*x) (M*y) = M^2 * flux x y :=
  @quadratic

example : ∀ (a b c l r s M : ℝ) (_hl : bounded l) (_hr : bounded r)
    (_hx : bounded (node a b c (-1))) (_hm : bounded (node a b c 0))
    (_hy : bounded (node a b c 1)) (_hs : 0 ≤ s) (_hM : 0 ≤ M) (_hc : s*M ≤ 1/6),
    let next := M*a + s*(flux (M*l) (M*node a b c (-1)) - flux (M*node a b c 1) (M*r))
    0 ≤ next ∧ next ≤ M :=
  @scaled_mean

end CourantKernel.BurgersDG
