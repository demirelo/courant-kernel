import CourantKernel.WaveSystems
import Mathlib.Analysis.Real.Sqrt

/-! Real identities for the branchless limiter and the ideal gas and MHD updates. -/
namespace CourantKernel.Fluid
noncomputable section

def branched (x y : ℝ) : ℝ :=
  if 0 < x ∧ 0 < y then min x y else if x < 0 ∧ y < 0 then max x y else 0

theorem clamp_eq (x y : ℝ) :
    max 0 (min x y) + min 0 (max x y) = branched x y := by
  unfold branched
  rcases le_total x y with h|h
  · rw [min_eq_left h, max_eq_right h]
    rcases lt_or_ge 0 x with a|a
    · simp [a, lt_of_lt_of_le a h, max_eq_right a.le, min_eq_left (a.le.trans h)]
    rcases lt_or_ge y 0 with b|b
    · simp [not_lt.mpr a, lt_of_le_of_lt h b, b, max_eq_left a, min_eq_right b.le]
    · simp [not_lt.mpr a, not_lt.mpr b, max_eq_left a, min_eq_left b]
  · rw [min_eq_right h, max_eq_left h]
    rcases lt_or_ge 0 y with a|a
    · simp [a, lt_of_lt_of_le a h, max_eq_right a.le, min_eq_left (a.le.trans h)]
    rcases lt_or_ge x 0 with b|b
    · simp [not_lt.mpr a, lt_of_le_of_lt h b, b, max_eq_left a, min_eq_right b.le]
    · simp [not_lt.mpr a, not_lt.mpr b, max_eq_left a, min_eq_left b]

/-- Momentum contribution to the convexity of kinetic energy. -/
theorem kinetic (x y r s : ℝ) (hr : 0 < r) (hs : 0 < s) :
    ((x+y)/2)^2 / ((r+s)/2) ≤ (x^2/r + y^2/s)/2 := by
  have h : 0 < r+s := by linarith
  field_simp
  nlinarith [sq_nonneg (s*x-r*y)]

def pressure (γ r x y z mag E : ℝ) : ℝ :=
  (γ-1) * (E - ((x^2+y^2+z^2)/r + mag)/2)

/-- Positive input pressures imply positive pressure after the RK average.
Here mag is the squared magnetic norm. Use zero for gas dynamics. -/
theorem pressure_average (γ r s x y z a b c M N L E F : ℝ)
    (hg : 1 < γ) (hr : 0 < r) (hs : 0 < s) (hm : L ≤ (M+N)/2)
    (hp : 0 < pressure γ r x y z M E) (hq : 0 < pressure γ s a b c N F) :
    0 < pressure γ ((r+s)/2) ((x+a)/2) ((y+b)/2) ((z+c)/2) L ((E+F)/2) := by
  unfold pressure at *
  have g := sub_pos.mpr hg
  have u := pos_of_mul_pos_right hp g.le
  have v := pos_of_mul_pos_right hq g.le
  apply mul_pos g
  have X := kinetic x a r s hr hs
  have Y := kinetic y b r s hr hs
  have Z := kinetic z c r s hr hs
  simp only [add_div] at u v X Y Z ⊢
  linarith only [hm, X, Y, Z, u, v]

theorem magnetic_average (x y z a b c : ℝ) :
    ((x+a)/2)^2 + ((y+b)/2)^2 + ((z+c)/2)^2 ≤
      (x^2+y^2+z^2 + (a^2+b^2+c^2))/2 := by
  nlinarith [sq_nonneg (x-a), sq_nonneg (y-b), sq_nonneg (z-c)]

/-- a is the squared sound speed, b and t the squared normal and transverse
Alfvén speeds. The second expression avoids subtracting close positive terms. -/
theorem discriminant (a b t : ℝ) :
    (a+(b+t))^2 - 4*a*b = (a-(b+t))^2 + 4*a*t := by ring

def fastSquared (a b t : ℝ) := (a+(b+t)+Real.sqrt ((a-(b+t))^2+4*a*t))/2

theorem fast_root (a b t : ℝ) (ha : 0 ≤ a) (ht : 0 ≤ t) :
    fastSquared a b t ^ 2 - (a+(b+t))*fastSquared a b t + a*b = 0 := by
  have h : 0 ≤ (a-(b+t))^2+4*a*t :=
    add_nonneg (sq_nonneg _) (mul_nonneg (by linarith) ht)
  unfold fastSquared
  nlinarith [Real.sq_sqrt h]

theorem fast_bounds (a b t : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (ht : 0 ≤ t) :
    max a (b+t) ≤ fastSquared a b t ∧ fastSquared a b t ≤ a+(b+t) := by
  have h : 0 ≤ 4*a*t := mul_nonneg (by linarith) ht
  have lo := Real.sqrt_le_sqrt (le_add_of_nonneg_right h :
    (a-(b+t))^2 ≤ (a-(b+t))^2+4*a*t)
  rw [Real.sqrt_sq_eq_abs] at lo
  have hi := Real.sqrt_le_sqrt (show (a-(b+t))^2+4*a*t ≤ (a+(b+t))^2 by
    rw [← discriminant]
    exact sub_le_self _ (mul_nonneg (by linarith) hb))
  rw [Real.sqrt_sq (by linarith : 0 ≤ a+(b+t))] at hi
  unfold fastSquared
  constructor
  · apply max_le <;> linarith [le_abs_self (a-(b+t)), neg_le_abs (a-(b+t))]
  · linarith

end
end CourantKernel.Fluid
