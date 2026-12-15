import CourantKernel.BurgersLine
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-! The analytic periodic viscous Burgers reference and its exact cell averages. -/
namespace CourantKernel.ColeHopf

noncomputable section

def frequency : ℝ := 2 * Real.pi

def decay (ν : ℝ) : ℝ := -ν * frequency ^ 2

def amplitude (ν t : ℝ) : ℝ := Real.exp (decay ν * t) / 2

def phase (b t x : ℝ) : ℝ := frequency * (x - b * t)

def phi (ν b t x : ℝ) : ℝ := 1 + amplitude ν t * Real.cos (phase b t x)

def phiX (ν b t x : ℝ) : ℝ := -frequency * amplitude ν t * Real.sin (phase b t x)

def phiXX (ν b t x : ℝ) : ℝ := -frequency ^ 2 * amplitude ν t * Real.cos (phase b t x)

def phiXXX (ν b t x : ℝ) : ℝ := frequency ^ 3 * amplitude ν t * Real.sin (phase b t x)

private theorem amplitude_bounds (ν t : ℝ) (hν : 0 < ν) (ht : 0 ≤ t) :
    0 ≤ amplitude ν t ∧ amplitude ν t ≤ 1 / 2 := by
  have hd : decay ν ≤ 0 := mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hν.le) (sq_nonneg _)
  have hdecay : decay ν * t ≤ 0 := mul_nonpos_of_nonpos_of_nonneg hd ht
  exact ⟨div_nonneg (Real.exp_pos _).le (by norm_num),
    div_le_div_of_nonneg_right (Real.exp_le_one_iff.mpr hdecay) (by norm_num)⟩

theorem phi_half_le (ν b t x : ℝ) (hν : 0 < ν) (ht : 0 ≤ t) : 1 / 2 ≤ phi ν b t x := by
  obtain ⟨hAn, hAb⟩ := amplitude_bounds ν t hν ht
  have hcos := mul_le_mul_of_nonneg_left (Real.neg_one_le_cos (phase b t x)) hAn
  unfold phi
  linarith

private theorem phi_pos (ν b t x : ℝ) (hν : 0 < ν) (ht : 0 ≤ t) : 0 < phi ν b t x :=
  lt_of_lt_of_le (by norm_num) (phi_half_le ν b t x hν ht)

private theorem phase_space (b t x : ℝ) : HasDerivAt (phase b t) frequency x := by
  have h := ((hasDerivAt_id' x).sub_const (b * t)).const_mul frequency
  rw [mul_one] at h
  exact h

private theorem phase_time (b t x : ℝ) :
    HasDerivAt (fun s => phase b s x) (-frequency * b) t := by
  have h := ((hasDerivAt_const t x).sub ((hasDerivAt_id t).const_mul b)).const_mul frequency
  convert! h using 1
  ring

private theorem amplitude_time (ν t : ℝ) :
    HasDerivAt (amplitude ν) (decay ν * amplitude ν t) t := by
  have h := ((Real.hasDerivAt_exp (decay ν * t)).comp t ((hasDerivAt_id t).const_mul (decay ν))).div_const 2
  convert! h using 1
  unfold amplitude
  ring

theorem hasDerivAt_phi_space (ν b t x : ℝ) : HasDerivAt (phi ν b t) (phiX ν b t x) x := by
  have h := (((Real.hasDerivAt_cos (phase b t x)).comp x (phase_space b t x)).const_mul (amplitude ν t)).const_add 1
  convert! h using 1
  simp only [phiX]
  ring

theorem hasDerivAt_phiX_space (ν b t x : ℝ) : HasDerivAt (phiX ν b t) (phiXX ν b t x) x := by
  have h := ((Real.hasDerivAt_sin (phase b t x)).comp x (phase_space b t x)).const_mul
    (-frequency * amplitude ν t)
  convert! h using 1
  simp only [phiXX]
  ring

theorem hasDerivAt_phiXX_space (ν b t x : ℝ) : HasDerivAt (phiXX ν b t) (phiXXX ν b t x) x := by
  have h := ((Real.hasDerivAt_cos (phase b t x)).comp x (phase_space b t x)).const_mul
    (-frequency ^ 2 * amplitude ν t)
  convert! h using 1
  simp only [phiXXX]
  ring

theorem hasDerivAt_phi_time (ν b t x : ℝ) :
    HasDerivAt (fun s => phi ν b s x) (ν * phiXX ν b t x - b * phiX ν b t x) t := by
  have h := ((amplitude_time ν t).mul
    ((Real.hasDerivAt_cos (phase b t x)).comp t (phase_time b t x))).const_add 1
  convert! h using 1
  simp only [phiXX, phiX, decay, Function.comp_apply]
  ring

theorem hasDerivAt_phiX_time (ν b t x : ℝ) :
    HasDerivAt (fun s => phiX ν b s x) (ν * phiXXX ν b t x - b * phiXX ν b t x) t := by
  have h := ((amplitude_time ν t).const_mul (-frequency)).mul
    ((Real.hasDerivAt_sin (phase b t x)).comp t (phase_time b t x))
  convert! h using 1
  simp only [phiXXX, phiXX, decay, Function.comp_apply]
  ring

theorem phi_spatialDerivative_bound (ν b t x : ℝ) (hν : 0 < ν) (ht : 0 ≤ t) :
    |deriv (phi ν b t) x| ≤ Real.pi := by
  rw [(hasDerivAt_phi_space ν b t x).deriv]
  have hk : 0 ≤ frequency := by unfold frequency; positivity
  obtain ⟨han, hab⟩ := amplitude_bounds ν t hν ht
  simp only [phiX, abs_mul, abs_neg, abs_of_nonneg hk, abs_of_nonneg han]
  calc
    _ ≤ frequency * amplitude ν t * 1 :=
      mul_le_mul_of_nonneg_left (Real.abs_sin_le_one _) (mul_nonneg hk han)
    _ ≤ frequency * (1 / 2) * 1 :=
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hab hk) (by norm_num)
    _ = Real.pi := by unfold frequency; ring

private theorem phase_add_one (b t x : ℝ) :
    phase b t (x + 1) = phase b t x + 2 * Real.pi := by
  unfold phase frequency
  ring

theorem phi_periodic (ν b t : ℝ) : Function.Periodic (phi ν b t) 1 := by
  intro x
  simp only [phi, phase_add_one, Real.cos_add_two_pi]

private theorem phiX_periodic (ν b t : ℝ) : Function.Periodic (phiX ν b t) 1 := by
  intro x
  simp only [phiX, phase_add_one, Real.sin_add_two_pi]

def ratio (ν b t x : ℝ) : ℝ := phiX ν b t x / phi ν b t x

/-- The real velocity uses the actual spatial derivative identified by `hasDerivAt_phi_space`. -/
def u (ν b t x : ℝ) : ℝ := b - 2 * ν * ratio ν b t x

theorem u_eq_phi_deriv (ν b t x : ℝ) :
    u ν b t x = b - 2 * ν * (deriv (phi ν b t) x / phi ν b t x) := by
  rw [(hasDerivAt_phi_space ν b t x).deriv]
  rfl

theorem u_periodic (ν b t : ℝ) : Function.Periodic (u ν b t) 1 := by
  intro x
  simp only [u, ratio, phi_periodic ν b t x, phiX_periodic ν b t x]

def ratioX (ν b t x : ℝ) : ℝ :=
  let p := phi ν b t x
  let p₁ := phiX ν b t x
  let p₂ := phiXX ν b t x
  (p₂ * p - p₁ ^ 2) / p ^ 2

def ratioXX (ν b t x : ℝ) : ℝ :=
  let p := phi ν b t x
  let p₁ := phiX ν b t x
  let p₂ := phiXX ν b t x
  let p₃ := phiXXX ν b t x
  (p₃ * p ^ 2 - 3 * p₂ * p₁ * p + 2 * p₁ ^ 3) / p ^ 3

def ratioT (ν b t x : ℝ) : ℝ :=
  let p := phi ν b t x
  let p₁ := phiX ν b t x
  let p₂ := phiXX ν b t x
  let p₃ := phiXXX ν b t x
  ((ν * p₃ - b * p₂) * p - p₁ * (ν * p₂ - b * p₁)) / p ^ 2

private theorem ratio_hasDerivAt (ν b t x : ℝ) (hν : 0 < ν) (ht : 0 ≤ t) :
    HasDerivAt (ratio ν b t) (ratioX ν b t x) x := by
  have hp := (phi_pos ν b t x hν ht).ne'
  have h := (hasDerivAt_phiX_space ν b t x).div (hasDerivAt_phi_space ν b t x) hp
  convert! h using 1
  simp only [ratioX]
  ring

private theorem ratioX_hasDerivAt (ν b t x : ℝ) (hν : 0 < ν) (ht : 0 ≤ t) :
    HasDerivAt (ratioX ν b t) (ratioXX ν b t x) x := by
  have hp := (phi_pos ν b t x hν ht).ne'
  have h₁ := hasDerivAt_phi_space ν b t x
  have h₂ := hasDerivAt_phiX_space ν b t x
  have h₃ := hasDerivAt_phiXX_space ν b t x
  have h := ((h₃.mul h₁).sub (h₂.pow 2)).div (h₁.pow 2) (pow_ne_zero 2 hp)
  convert! h using 1
  dsimp [ratioXX]
  norm_num
  field_simp [hp]
  ring

private theorem ratio_time_hasDerivAt (ν b t x : ℝ) (hν : 0 < ν) (ht : 0 ≤ t) :
    HasDerivAt (fun s => ratio ν b s x) (ratioT ν b t x) t := by
  exact (hasDerivAt_phiX_time ν b t x).div (hasDerivAt_phi_time ν b t x) (phi_pos ν b t x hν ht).ne'

theorem hasDerivAt_u_space (ν b t x : ℝ) (hν : 0 < ν) (ht : 0 ≤ t) :
    HasDerivAt (u ν b t) (-2 * ν * ratioX ν b t x) x := by
  have h := (hasDerivAt_const x b).sub ((ratio_hasDerivAt ν b t x hν ht).const_mul (2 * ν))
  convert! h using 1
  ring

theorem hasDerivAt_deriv_u_space (ν b t x : ℝ) (hν : 0 < ν) (ht : 0 ≤ t) :
    HasDerivAt (deriv (u ν b t)) (-2 * ν * ratioXX ν b t x) x := by
  rw [show deriv (u ν b t) = fun z => -2 * ν * ratioX ν b t z by
    funext z
    exact (hasDerivAt_u_space ν b t z hν ht).deriv]
  exact (ratioX_hasDerivAt ν b t x hν ht).const_mul (-2 * ν)

theorem hasDerivAt_u_time (ν b t x : ℝ) (hν : 0 < ν) (ht : 0 ≤ t) :
    HasDerivAt (fun s => u ν b s x) (-2 * ν * ratioT ν b t x) t := by
  have h := (hasDerivAt_const t b).sub ((ratio_time_hasDerivAt ν b t x hν ht).const_mul (2 * ν))
  convert! h using 1
  ring

theorem viscous_burgers (ν b t x : ℝ) (hν : 0 < ν) (ht : 0 ≤ t) :
    deriv (fun s => u ν b s x) t + u ν b t x * deriv (u ν b t) x =
      ν * deriv (deriv (u ν b t)) x := by
  rw [(hasDerivAt_u_time ν b t x hν ht).deriv, (hasDerivAt_u_space ν b t x hν ht).deriv,
    (hasDerivAt_deriv_u_space ν b t x hν ht).deriv]
  have hp := (phi_pos ν b t x hν ht).ne'
  unfold u ratio ratioX ratioXX ratioT
  field_simp [hp]
  ring

def primitive (ν b t x : ℝ) : ℝ := b * x - 2 * ν * Real.log (phi ν b t x)

private theorem hasDerivAt_primitive (ν b t x : ℝ) (hν : 0 < ν) (ht : 0 ≤ t) :
    HasDerivAt (primitive ν b t) (u ν b t x) x := by
  have hn := (phi_pos ν b t x hν ht).ne'
  have hlog := (Real.hasDerivAt_log hn).comp x (hasDerivAt_phi_space ν b t x)
  have h := ((hasDerivAt_id' x).const_mul b).sub (hlog.const_mul (2 * ν))
  convert! h using 1
  simp only [u, ratio, div_eq_mul_inv]
  ring

private theorem continuous_u (ν b t : ℝ) (hν : 0 < ν) (ht : 0 ≤ t) : Continuous (u ν b t) :=
  continuous_iff_continuousAt.mpr fun x => (hasDerivAt_u_space ν b t x hν ht).continuousAt

/-- The exact spatial average over a cell with endpoints `left` and `right`. -/
def cellAverage (ν b t left right : ℝ) : ℝ :=
  (∫ x in left..right, u ν b t x) / (right - left)

theorem cellAverage_eq_log_difference (ν b t left right : ℝ) (hν : 0 < ν) (ht : 0 ≤ t)
    (hcell : left < right) :
    cellAverage ν b t left right =
      b - 2 * ν * (Real.log (phi ν b t right) - Real.log (phi ν b t left)) / (right - left) := by
  unfold cellAverage
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt
    (fun x _ => hasDerivAt_primitive ν b t x hν ht) ((continuous_u ν b t hν ht).intervalIntegrable left right)]
  unfold primitive
  field_simp [ne_of_gt (sub_pos.mpr hcell)]
  ring

theorem field_speed_deviation (b t x : ℝ) (ht : 0 ≤ t) :
    |u (1 / 64) b t x - b| ≤ Real.pi / 16 := by
  have hν : (0 : ℝ) < 1 / 64 := by norm_num
  have hp := phi_pos (1 / 64) b t x hν ht
  have hpHalf := phi_half_le (1 / 64) b t x hν ht
  have hpx := phi_spatialDerivative_bound (1 / 64) b t x hν ht
  rw [(hasDerivAt_phi_space (1 / 64) b t x).deriv] at hpx
  have hratio : |phiX (1 / 64) b t x| / phi (1 / 64) b t x ≤ 2 * Real.pi := by
    rw [div_le_iff₀ hp]
    exact hpx.trans (by
      have h := mul_le_mul_of_nonneg_left hpHalf (show 0 ≤ 2 * Real.pi by positivity)
      linarith)
  rw [show u (1 / 64) b t x - b = -(2 * (1 / 64)) * ratio (1 / 64) b t x by unfold u; ring]
  simp only [ratio, abs_mul, abs_neg, abs_div, abs_of_pos hp]
  norm_num
  linarith

theorem pi_div_sixteen_lt_quarter : Real.pi / 16 < 1 / 4 := by
  linarith [Real.pi_lt_four]

theorem cell_average_speed_deviation (b t left right : ℝ) (ht : 0 ≤ t) (hcell : left < right) :
    |cellAverage (1 / 64) b t left right - b| ≤ Real.pi / 16 := by
  have hν : (0 : ℝ) < 1 / 64 := by norm_num
  have hwidth := sub_pos.mpr hcell
  have hu := continuous_u (1 / 64) b t hν ht
  let v := fun x => u (1 / 64) b t x - b
  have hv : Continuous v := hu.sub continuous_const
  have hcenter : cellAverage (1 / 64) b t left right - b = (∫ x in left..right, v x) / (right - left) := by
    unfold v cellAverage
    rw [intervalIntegral.integral_sub (hu.intervalIntegrable left right) (continuous_const.intervalIntegrable left right),
      intervalIntegral.integral_const, smul_eq_mul]
    field_simp [ne_of_gt hwidth]
  rw [hcenter, abs_div, abs_of_pos hwidth, div_le_iff₀ hwidth]
  calc
    _ ≤ ∫ x in left..right, |v x| := intervalIntegral.abs_integral_le_integral_abs hcell.le
    _ ≤ ∫ _ in left..right, Real.pi / 16 :=
      intervalIntegral.integral_mono_on hcell.le (hv.abs.intervalIntegrable left right)
        (continuous_const.intervalIntegrable left right) (fun x _ => field_speed_deviation b t x ht)
    _ = _ := by rw [intervalIntegral.integral_const, smul_eq_mul, mul_comm]

/-- The state used by the numerical initial-value bound on the periodic unit line. -/
def initialCellAverages (G : PeriodicGrid) (b : ℝ) : G.State := fun j =>
  cellAverage (1 / 64) b 0 ((j.val : ℝ) / G.cells) (((j.val : ℝ) + 1) / G.cells)

theorem initial_speed_bound (G : PeriodicGrid) (b : ℝ) :
    BurgersLine.bounded (|b| + 1 / 4) (initialCellAverages G b) := by
  intro j
  unfold initialCellAverages
  let left := (j.val : ℝ) / G.cells
  let right := ((j.val : ℝ) + 1) / G.cells
  have hN : (0 : ℝ) < G.cells := by exact_mod_cast G.positive
  have hcell : left < right :=
    div_lt_div_of_pos_right (lt_add_of_pos_right _ (by norm_num)) hN
  have hdev := (cell_average_speed_deviation b 0 left right (by norm_num) hcell).trans pi_div_sixteen_lt_quarter.le
  calc
    |cellAverage (1 / 64) b 0 left right| = |b + (cellAverage (1 / 64) b 0 left right - b)| := by
      congr 1
      ring
    _ ≤ |b| + |cellAverage (1 / 64) b 0 left right - b| := abs_add_le _ _
    _ ≤ |b| + 1 / 4 := add_le_add (le_refl _) hdev

end
end CourantKernel.ColeHopf
