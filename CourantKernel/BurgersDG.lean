import CourantKernel.Fluid

/-! Cell means for a nonnegative limited pulse in the inviscid Burgers equation.
Each stage must supply traces and a midpoint in the closed unit interval. -/
namespace CourantKernel.BurgersDG
noncomputable section

def bounded (x : ℝ) := 0 ≤ x ∧ x ≤ 1

def flux (x y : ℝ) :=
  (x^2 + y^2)/4 + max |x| |y| * (x - y)/2

theorem bounds (x y : ℝ) (hx : bounded x) (hy : bounded y) :
    -y ≤ flux x y ∧ flux x y ≤ x ∧ x - 1/2 ≤ flux x y ∧ flux x y ≤ 3/2 - y := by
  obtain ⟨hx0, hx1⟩ := hx
  obtain ⟨hy0, hy1⟩ := hy
  unfold flux
  rw [abs_of_nonneg hx0, abs_of_nonneg hy0]
  rcases le_total x y with h|h
  · rw [max_eq_right h]
    refine ⟨?_, ?_, ?_, ?_⟩
    · nlinarith [sq_nonneg x]
    · nlinarith [mul_le_mul_of_nonneg_left h hy0]
    · nlinarith [sq_nonneg (1-x), mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr hy1)]
    · nlinarith [sq_nonneg (x-y)]
  · rw [max_eq_left h]
    refine ⟨?_, ?_, ?_, ?_⟩
    · nlinarith [mul_nonneg hx0 (sub_nonneg.mpr h)]
    · nlinarith [mul_le_mul_of_nonneg_right h hy0]
    · nlinarith [sq_nonneg (1-x), sq_nonneg (x-y)]
    · nlinarith [mul_nonneg (sub_nonneg.mpr hx1) (sub_nonneg.mpr hy1)]

def node (a b c x : ℝ) := a + b*x + c*(3*x^2-1)/2

theorem simpson (a b c : ℝ) :
    (node a b c (-1) + 4*node a b c 0 + node a b c 1)/6 = a := by
  unfold node
  ring

theorem euler_mean (a b c l r s : ℝ) (hl : bounded l) (hr : bounded r)
    (hx : bounded (node a b c (-1))) (hm : bounded (node a b c 0))
    (hy : bounded (node a b c 1)) (hs : 0 ≤ s) (hc : s ≤ 1/6) :
    bounded (a + s * (flux l (node a b c (-1)) - flux (node a b c 1) r)) := by
  obtain ⟨pl, _, _, ql⟩ := bounds _ _ hl hx
  obtain ⟨_, pr, qr, _⟩ := bounds _ _ hy hr
  have lo := mul_le_mul_of_nonneg_left (sub_le_sub pl pr) hs
  have hi := mul_le_mul_of_nonneg_left (sub_le_sub ql qr) hs
  constructor
  · linarith only [lo, simpson a b c, hm.1, mul_le_mul_of_nonneg_right hc (add_nonneg hx.1 hy.1)]
  · have h : 0 ≤ 2 - node a b c (-1) - node a b c 1 := by linarith only [hx.2,hy.2]
    linarith only [hi, simpson a b c, hm.2, mul_le_mul_of_nonneg_right hc h]

theorem blend (u v t : ℝ) (hu : bounded u) (hv : bounded v) (ht : bounded t) :
    bounded ((1-t)*u + t*v) := by
  have h := sub_nonneg.mpr ht.2
  constructor
  · exact add_nonneg (mul_nonneg h hu.1) (mul_nonneg ht.1 hv.1)
  · linarith only [mul_le_mul_of_nonneg_left hu.2 h, mul_le_mul_of_nonneg_left hv.2 ht.1]

/-- Scaling deviations from a bounded mean. The extrema need only bound
the selected nodes. A polynomial can overshoot between them. -/
def scale (a lo hi : ℝ) :=
  min (if lo < 0 then min 1 (a / (-lo)) else 1)
      (if 0 < hi then min 1 ((1-a) / hi) else 1)

theorem rescale (a lo hi d : ℝ) (ha : bounded a) (hl : lo ≤ d) (hh : d ≤ hi) :
    bounded (a + scale a lo hi * d) := by
  obtain ⟨ha0, ha1⟩ := ha
  have ht : 0 ≤ scale a lo hi := by
    unfold scale
    split_ifs <;> simp only [le_min_iff] <;>
      repeat' first | constructor | exact zero_le_one |
        apply div_nonneg <;> linarith
  constructor
  · by_cases h : lo < 0
    · have h' : scale a lo hi ≤ a / (-lo) := by
        unfold scale
        rw [if_pos h]
        exact (min_le_left _ _).trans (min_le_right _ _)
      linarith only [(le_div_iff₀ (neg_pos.mpr h)).mp h', mul_le_mul_of_nonneg_left hl ht]
    · exact add_nonneg ha0 (mul_nonneg ht ((le_of_not_gt h).trans hl))
  · by_cases h : 0 < hi
    · have h' : scale a lo hi ≤ (1-a) / hi := by
        unfold scale
        rw [if_pos h]
        exact (min_le_right _ _).trans (min_le_right _ _)
      linarith only [(le_div_iff₀ h).mp h', mul_le_mul_of_nonneg_left hh ht]
    · exact (add_le_of_nonpos_right (mul_nonpos_of_nonneg_of_nonpos ht
        (hh.trans (le_of_not_gt h)))).trans ha1

theorem quadratic (x y M : ℝ) (hM : 0 ≤ M) :
    flux (M*x) (M*y) = M^2 * flux x y := by
  unfold flux
  rw [abs_mul, abs_mul, abs_of_nonneg hM, ← mul_max_of_nonneg _ _ hM]
  ring

/-- Write all five stencil values in units of a common speed M.
The inequality s*M ≤ 1/6 applies to the current Euler stage. -/
theorem scaled_mean (a b c l r s M : ℝ) (hl : bounded l) (hr : bounded r)
    (hx : bounded (node a b c (-1))) (hm : bounded (node a b c 0))
    (hy : bounded (node a b c 1)) (hs : 0 ≤ s) (hM : 0 ≤ M) (hc : s*M ≤ 1/6) :
    let next := M*a + s*(flux (M*l) (M*node a b c (-1)) - flux (M*node a b c 1) (M*r))
    0 ≤ next ∧ next ≤ M := by
  have h := euler_mean a b c l r (s*M) hl hr hx hm hy (mul_nonneg hs hM) hc
  dsimp only
  rw [quadratic _ _ _ hM, quadratic _ _ _ hM]
  constructor
  · linarith only [mul_nonneg hM h.1]
  · linarith only [mul_le_mul_of_nonneg_left h.2 hM]

end
end CourantKernel.BurgersDG
