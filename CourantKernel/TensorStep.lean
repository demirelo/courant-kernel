import CourantKernel.Spectral

/-! Discrete mode evolution in exact arithmetic for constant coefficients.
    The grid is a finite additive commutative group. -/
namespace CourantKernel.TensorStep
open Spectral
noncomputable section

def response (z : ℂ) := 1 + z + z^2/2 + z^3/6

/-- The cubic stability function contracts the closed left half unit disk. -/
theorem contractive (z : ℂ) (hx : z.re ≤ 0) (hr : ‖z‖ ≤ 1) :
    ‖response z‖ ≤ 1 := by
  let s := z.re^2 + z.im^2
  have hs : s = ‖z‖^2 := by
    rw [Complex.sq_norm, Complex.normSq_apply]
    unfold s
    ring
  have h : 0 ≤ 1 - s := by rw [hs]; nlinarith [norm_nonneg z]
  have hu : 0 ≤ 3 - s := by linarith
  have hx' : 0 ≤ -z.re := neg_nonneg.mpr hx
  have identity : 1 - ‖response z‖^2 =
      (-z.re) * ((4/3) * (1+z.re)^2 + 2/3) +
      2/3 * z.re^2 * (1-s) + s^2 * (3-s) / 36 + (-z.re)*s^2/6 := by
    rw [Complex.sq_norm, Complex.normSq_apply]
    simp only [s, response, pow_succ, pow_zero, one_mul, div_eq_mul_inv]
    norm_num [Complex.mul_re, Complex.mul_im, Complex.inv_re, Complex.inv_im,
      Complex.normSq_apply]
    ring
  have hh : 0 ≤ 1 - ‖response z‖^2 := by
    rw [identity]
    positivity
  nlinarith [norm_nonneg (response z)]

private theorem pair_nonnegative (b s t : ℝ) :
    0 ≤ |b| * (s^2+t^2) + 2*b*s*t := by
  rcases le_total 0 b with h | h
  · rw [abs_of_nonneg h]
    nlinarith [mul_nonneg h (sq_nonneg (s+t))]
  · rw [abs_of_nonpos h]
    nlinarith [mul_nonneg (neg_nonneg.mpr h) (sq_nonneg (s-t))]

private theorem diagonal_bound (a b s t : ℝ) (h : 0 ≤ b) (hb : b ≤ 2*a)
    (hs : s^2 ≤ t) : 0 ≤ 2*a*t - b*s^2 := by
  have ha : 0 ≤ 2*a := h.trans hb
  exact sub_nonneg.mpr (mul_le_mul hb hs (sq_nonneg _) ha)

/-- s is sin θ and t is 4 sin²(θ/2) for each axis. The off-diagonal
    entries are sums of both orders. Diagonal dominance suffices. -/
theorem dissipative (xx yy zz xy xz yz sx sy sz tx ty tz : ℝ)
    (hx : |xy| + |xz| ≤ 2*xx) (hy : |xy| + |yz| ≤ 2*yy) (hz : |xz| + |yz| ≤ 2*zz)
    (hsx : sx^2 ≤ tx) (hsy : sy^2 ≤ ty) (hsz : sz^2 ≤ tz) :
    0 ≤ xx*tx + yy*ty + zz*tz + xy*sx*sy + xz*sx*sz + yz*sy*sz := by
  have ax := diagonal_bound _ _ _ _ (by positivity) hx hsx
  have ay := diagonal_bound _ _ _ _ (by positivity) hy hsy
  have az := diagonal_bound _ _ _ _ (by positivity) hz hsz
  linarith only [ax, ay, az, pair_nonnegative xy sx sy, pair_nonnegative xz sx sz,
    pair_nonnegative yz sy sz]

theorem trig_bound (θ : ℝ) : Real.sin θ ^ 2 ≤ 4 * Real.sin (θ/2) ^ 2 := by
  have h : Real.sin θ = 2 * Real.sin (θ/2) * Real.cos (θ/2) := by
    conv => lhs; rw [show θ = 2*(θ/2) by ring, Real.sin_two_mul]
  rw [h]
  nlinarith [mul_le_mul_of_nonneg_left (Real.cos_sq_le_one (θ/2)) (sq_nonneg (Real.sin (θ/2)))]

variable {I : Type*} [AddCommGroup I] [Fintype I]

/-- The directional centered first, second and mixed numerators.
    Coefficients absorb the step size and the grid scales. -/
def first (x : I) (u : I → ℂ) (j : I) := u (j+x) - u (j + -x)
def second (x : I) (u : I → ℂ) (j : I) := u (j+x) + u (j + -x) - 2*u j
def cross (x y : I) (u : I → ℂ) (j : I) :=
  u (j+x+y) - u (j+x + -y) - u (j + -x + y) + u (j + -x + -y)

omit [Fintype I] in
theorem mixed (x y : I) (u : I → ℂ) (j : I) :
    first x (first y u) j = cross x y u j := by
  unfold first cross
  ring

omit [Fintype I] in
theorem skew_cancel (x y : I) (a b : ℂ) (u : I → ℂ) (j : I) :
    a * first x (first y u) j + b * first y (first x u) j =
      (a+b) * cross x y u j := by
  have he : cross y x u j = cross x y u j := by
    unfold cross
    rw [add_right_comm j y x, add_right_comm j y (-x), add_right_comm j (-y) x,
      add_right_comm j (-y) (-x)]
    ring
  rw [mixed, mixed, he, add_mul]

/-- Weight signs follow u_t = diffusion minus advection. The three
    mixed weights include both orders of the off-diagonal coefficient. -/
structure Row (G : Type*) where
  x : G
  y : G
  z : G
  ax : ℂ
  ay : ℂ
  az : ℂ
  xx : ℂ
  yy : ℂ
  zz : ℂ
  xy : ℂ
  xz : ℂ
  yz : ℂ

def row (r : Row I) (u : I → ℂ) (j : I) :=
  r.xx * second r.x u j + r.yy * second r.y u j + r.zz * second r.z u j +
  r.xy * cross r.x r.y u j + r.xz * cross r.x r.z u j + r.yz * cross r.y r.z u j -
  (r.ax * first r.x u j + r.ay * first r.y u j + r.az * first r.z u j)

/-- The outward positive-axis face flux after multiplying by dt/h.
    d = dt Dxx/h², b = dt Dxy/(4 h²), c = dt Dxz/(4 h²),
    a = dt ax/(2 h). Tangential differences use both adjacent centers. -/
def face (x y z : I) (d b c a : ℂ) (u : I → ℂ) (j : I) :=
  d * (u (j+x) - u j) + b * (first y u j + first y u (j+x)) +
    c * (first z u j + first z u (j+x)) - a * (u j + u (j+x))

def difference (x y z : I) (d b c a : ℂ) (u : I → ℂ) (j : I) :=
  face x y z d b c a u j - face x y z d b c a u (j + -x)

omit [Fintype I] in
theorem directional (x y z : I) (d b c a : ℂ) (u : I → ℂ) (j : I) :
    difference x y z d b c a u j = d * second x u j +
      b * first x (first y u) j + c * first x (first z u) j - a * first x u j := by
  unfold difference face second first
  simp only [add_assoc j (-x) x, neg_add_cancel, add_zero]
  ring

omit [Fintype I] in
theorem face_row (x y z : I) (a b c xx yy zz xy yx xz zx yz zy : ℂ)
    (u : I → ℂ) (j : I) :
    difference x y z xx xy xz a u j + difference y x z yy yx yz b u j +
      difference z x y zz zx zy c u j =
    row ⟨x, y, z, a, b, c, xx, yy, zz, xy+yx, xz+zx, yz+zy⟩ u j := by
  simp only [directional, row]
  rw [← skew_cancel x y, ← skew_cancel x z, ← skew_cancel y z]
  ring

def symbol (r : Row I) (χ : AddChar I ℂ) := row r χ 0

/-- The Fourier character supplies an even second difference and an
    odd first difference. For phase θ, these are −4 sin²(θ/2) and 2i sin θ. -/
def phase (χ : AddChar I ℂ) (x : I) (θ : ℝ) : Prop :=
  χ x = Real.cos θ + Real.sin θ * Complex.I ∧
  χ (-x) = Real.cos θ - Real.sin θ * Complex.I

omit [Fintype I] in
private theorem first_phase (χ : AddChar I ℂ) (x : I) (θ : ℝ) (h : phase χ x θ) :
    first x χ 0 = 2 * Real.sin θ * Complex.I := by
  simp only [first, zero_add, h.1, h.2]
  ring

omit [Fintype I] in
private theorem second_phase (χ : AddChar I ℂ) (x : I) (θ : ℝ) (h : phase χ x θ) :
    second x χ 0 = -4 * (Real.sin (θ/2) : ℂ)^2 := by
  have eq : Real.cos θ = 1 - 2 * Real.sin (θ/2)^2 := by
    conv => lhs; rw [show θ = 2*(θ/2) by ring, Real.cos_two_mul']
    linarith [Real.sin_sq_add_cos_sq (θ/2)]
  simp only [second, zero_add, h.1, h.2, AddChar.map_zero_eq_one, eq]
  push_cast
  ring

omit [Fintype I] in
private theorem cross_phase (χ : AddChar I ℂ) (x y : I) (θ φ : ℝ)
    (h : phase χ x θ) (k : phase χ y φ) :
    cross x y χ 0 = -4 * Real.sin θ * Real.sin φ := by
  have eq : cross x y χ 0 = first x χ 0 * first y χ 0 := by
    simp only [cross, first, zero_add, AddChar.map_add_eq_mul]
    ring
  rw [eq, first_phase χ x θ h, first_phase χ y φ k]
  calc
    _ = 4 * Real.sin θ * Real.sin φ * Complex.I^2 := by ring
    _ = _ := by rw [Complex.I_sq]; ring

omit [Fintype I] in
theorem symbol_phase (r : Row I) (χ : AddChar I ℂ) (x y z : ℝ)
    (hx : phase χ r.x x) (hy : phase χ r.y y) (hz : phase χ r.z z) :
    symbol r χ =
      -4 * (r.xx * (Real.sin (x/2) : ℂ)^2 + r.yy * (Real.sin (y/2) : ℂ)^2 +
        r.zz * (Real.sin (z/2) : ℂ)^2 +
        r.xy * Real.sin x * Real.sin y + r.xz * Real.sin x * Real.sin z +
        r.yz * Real.sin y * Real.sin z) -
      2 * (r.ax * Real.sin x + r.ay * Real.sin y + r.az * Real.sin z) * Complex.I := by
  unfold symbol row
  rw [first_phase _ _ _ hx, first_phase _ _ _ hy, first_phase _ _ _ hz,
      second_phase _ _ _ hx, second_phase _ _ _ hy, second_phase _ _ _ hz,
      cross_phase _ _ _ _ _ hx hy, cross_phase _ _ _ _ _ hx hz, cross_phase _ _ _ _ _ hy hz]
  ring

private theorem sin_unit (θ : ℝ) : ‖(Real.sin θ : ℂ)‖ ≤ 1 := by
  rw [Complex.norm_real, Real.norm_eq_abs]
  exact Real.abs_sin_le_one θ

private theorem bound_term (a b : ℂ) (hb : ‖b‖ ≤ 1) : ‖a*b‖ ≤ ‖a‖ := by
  rw [norm_mul]
  exact mul_le_of_le_one_right (norm_nonneg a) hb

omit [Fintype I] in
theorem symbol_bound (r : Row I) (χ : AddChar I ℂ) (x y z : ℝ)
    (hx : phase χ r.x x) (hy : phase χ r.y y) (hz : phase χ r.z z) :
    ‖symbol r χ‖ ≤
      4 * (‖r.xx‖ + ‖r.yy‖ + ‖r.zz‖ + ‖r.xy‖ + ‖r.xz‖ + ‖r.yz‖) +
      2 * (‖r.ax‖ + ‖r.ay‖ + ‖r.az‖) := by
  have twice (a : ℂ) (t u : ℝ) :
      ‖a * (Real.sin t : ℂ) * Real.sin u‖ ≤ ‖a‖ :=
    (bound_term _ _ (sin_unit u)).trans (bound_term _ _ (sin_unit t))
  have sq (a : ℂ) (t : ℝ) : ‖a * (Real.sin t : ℂ)^2‖ ≤ ‖a‖ := by
    rw [sq, ← mul_assoc]
    exact twice _ _ _
  rw [symbol_phase r χ x y z hx hy hz]
  refine (norm_sub_le _ _).trans (add_le_add ?_ ?_)
  · rw [norm_mul, norm_neg, Complex.norm_ofNat]
    apply mul_le_mul_of_nonneg_left _ (by norm_num : (0:ℝ) ≤ 4)
    refine (norm_add_le _ _).trans (add_le_add ?_ (twice _ _ _))
    refine (norm_add_le _ _).trans (add_le_add ?_ (twice _ _ _))
    refine (norm_add_le _ _).trans (add_le_add ?_ (twice _ _ _))
    refine (norm_add_le _ _).trans (add_le_add ?_ (sq _ _))
    exact (norm_add_le _ _).trans (add_le_add (sq _ _) (sq _ _))
  · rw [norm_mul, Complex.norm_I, mul_one, norm_mul, Complex.norm_ofNat]
    apply mul_le_mul_of_nonneg_left _ (by norm_num : (0:ℝ) ≤ 2)
    refine (norm_add_le _ _).trans (add_le_add ?_ (bound_term _ _ (sin_unit z)))
    exact (norm_add_le _ _).trans (add_le_add (bound_term _ _ (sin_unit x))
      (bound_term _ _ (sin_unit y)))

/-- The real coefficients already include dt/h for advection and dt/h²
    for diffusion. The mixed parameters are sums Dᵢⱼ + Dⱼᵢ at that scale. -/
def scaled (x y z : I) (a b c xx yy zz xy xz yz : ℝ) : Row I :=
  ⟨x,y,z,a/2,b/2,c/2,xx,yy,zz,xy/4,xz/4,yz/4⟩

omit [Fintype I] in
theorem stable_mode (x y z : I) (a b c xx yy zz xy xz yz : ℝ) (χ : AddChar I ℂ)
    (p q t : ℝ) (hp : phase χ x p) (hq : phase χ y q) (ht : phase χ z t)
    (hx : |xy| + |xz| ≤ 2*xx) (hy : |xy| + |yz| ≤ 2*yy) (hz : |xz| + |yz| ≤ 2*zz)
    (hb : 4*(|xx|+|yy|+|zz|) + |xy|+|xz|+|yz| + |a|+|b|+|c| ≤ 1) :
    ‖response (symbol (scaled x y z a b c xx yy zz xy xz yz) χ)‖ ≤ 1 := by
  let r := scaled x y z a b c xx yy zz xy xz yz
  apply contractive
  · have h := dissipative xx yy zz xy xz yz _ _ _ _ _ _ hx hy hz
      (trig_bound p) (trig_bound q) (trig_bound t)
    rw [symbol_phase r χ p q t hp hq ht]
    norm_num [-Complex.ofReal_sin, r, scaled, Complex.mul_re, Complex.mul_im, pow_two, div_eq_mul_inv,
      Complex.inv_re, Complex.inv_im, Complex.normSq_apply]
    simp only [mul_one_div]
    linarith only [h]
  · refine (symbol_bound r χ p q t hp hq ht).trans ?_
    simp only [r, scaled, norm_div, Complex.norm_ofNat, Complex.norm_real, Real.norm_eq_abs]
    linarith only [hb]

def euler (r : Row I) (u : I → ℂ) (j : I) := u j + row r u j

def stage (r : Row I) (u : I → ℂ) (j : I) :=
  (3/4) * u j + (1/4) * euler r (euler r u) j

def step (r : Row I) (u : I → ℂ) (j : I) :=
  (1/3) * u j + (2/3) * euler r (stage r u) j

theorem diagonal (r : Row I) (c : AddChar I ℂ → ℂ) :
    row r (inverse c) = inverse (fun χ => symbol r χ * c χ) := by
  funext j
  simp only [row, first, second, cross, inverse, Finset.mul_sum, ← Finset.sum_add_distrib,
    ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro χ _
  simp only [symbol, row, first, second, cross, zero_add, AddChar.map_add_eq_mul,
    AddChar.map_zero_eq_one]
  ring

private theorem diagonal_euler (r : Row I) (c : AddChar I ℂ → ℂ) :
    euler r (inverse c) = inverse (fun χ => (1 + symbol r χ) * c χ) := by
  funext j
  rw [euler, diagonal]
  simp only [inverse, ← Finset.sum_add_distrib, add_mul, one_mul]

private theorem diagonal_stage (r : Row I) (c : AddChar I ℂ → ℂ) :
    stage r (inverse c) = inverse (fun χ => ((3/4) + (1/4)*(1+symbol r χ)^2) * c χ) := by
  funext j
  rw [stage, diagonal_euler, diagonal_euler]
  simp only [inverse, Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro χ _
  ring

theorem diagonal_step (r : Row I) (c : AddChar I ℂ → ℂ) :
    step r (inverse c) = inverse (fun χ => response (symbol r χ) * c χ) := by
  funext j
  rw [step, diagonal_stage, diagonal_euler]
  simp only [inverse, Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro χ _
  unfold response
  ring

def synthesize (r : Row I) (k : ℕ) (u : I → ℂ) :=
  inverse (fun χ => binaryPower (response (symbol r χ)) k * forward u χ)

theorem synthesize_eq (r : Row I) (k : ℕ) (u : I → ℂ) :
    synthesize r k u = (step r)^[k] u := by
  induction k with
  | zero =>
    simpa only [synthesize, binaryPower_eq, pow_zero, one_mul, Function.iterate_zero_apply]
      using reconstruct u
  | succ k ih =>
    rw [Function.iterate_succ_apply', ← ih]
    unfold synthesize
    rw [diagonal_step]
    simp only [binaryPower_eq, pow_succ', mul_assoc]

private theorem sum_first (x : I) (u : I → ℂ) : ∑ j, first x u j = 0 := by
  have shift (y : I) : ∑ j, u (j+y) = ∑ j, u j := Equiv.sum_comp (Equiv.addRight y) u
  simp only [first, Finset.sum_sub_distrib, shift, sub_self]

private theorem sum_second (x : I) (u : I → ℂ) : ∑ j, second x u j = 0 := by
  have shift (y : I) : ∑ j, u (j+y) = ∑ j, u j := Equiv.sum_comp (Equiv.addRight y) u
  simp only [second, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, shift]
  ring

private theorem sum_euler (r : Row I) (u : I → ℂ) : ∑ j, euler r u j = ∑ j, u j := by
  simp only [euler, row, ← mixed, Finset.sum_add_distrib, Finset.sum_sub_distrib,
    ← Finset.mul_sum, sum_first, sum_second, mul_zero, add_zero, sub_zero]

theorem mass (r : Row I) (k : ℕ) (u : I → ℂ) :
    ∑ j, synthesize r k u j = ∑ j, u j := by
  rw [synthesize_eq]
  induction k with
  | zero => rfl
  | succ k ih =>
    rw [Function.iterate_succ_apply']
    simp only [step, Finset.sum_add_distrib, ← Finset.mul_sum, sum_euler]
    simp only [stage, Finset.sum_add_distrib, ← Finset.mul_sum, sum_euler, ih]
    ring

end
end CourantKernel.TensorStep
