import CourantKernel.BurgersPlane

/-! Exact real finite-volume stages for viscous Burgers flow on a periodic line. -/
namespace CourantKernel.ViscousLine

open PeriodicGrid
open BurgersLine (bounded)
open BurgersEvolution (inRange mass)
open scoped BigOperators

noncomputable section

variable {G : PeriodicGrid}

/-- General signed LF split with a positive bound on the secant speed. -/
theorem lf_split_general (left right α M : ℝ) (hα : 0 < α)
    (hz : |(left + right) / 2| ≤ α) (hM : α ≤ M) :
    let z := (left + right) / 2
    let jump := right - left
    let fluxJump := BurgersLine.physicalFlux right - BurgersLine.physicalFlux left
    (-α) * ((jump - fluxJump / α) / 2) = (z - α) / 2 * jump ∧
    α * ((jump + fluxJump / α) / 2) = (z + α) / 2 * jump ∧
    0 ≤ (α - z) / 2 ∧ (α - z) / 2 ≤ M ∧ 0 ≤ (α + z) / 2 ∧ (α + z) / 2 ≤ M := by
  dsimp
  have hlow := (abs_le.mp hz).1
  have hhigh := (abs_le.mp hz).2
  refine ⟨?_, ?_, by linarith, by linarith, by linarith, by linarith⟩
  · unfold BurgersLine.physicalFlux
    field_simp
    ring
  · unfold BurgersLine.physicalFlux
    field_simp
    ring

/-- The speed bound used by the periodic inviscid stage applies to its reconstructed traces. -/
theorem pinned_speed_bounds {G : PeriodicGrid} {M : ℝ} {u : State G}
    (hu : bounded M u) (j : Cell G) :
    |BurgersLine.secant .periodic u j| ≤ BurgersLine.speed .periodic u j ∧
    BurgersLine.speed .periodic u j ≤ M :=
  ⟨BurgersLine.abs_secant_le_speed .periodic u j, BurgersLine.reconstructed_speed_le_bound .periodic hu j⟩

/-- The zero extension selects exactly a pair of zero traces. -/
theorem zero_pair_denominator (left right : ℝ) :
    BurgersLine.localSpeed left right = 0 ↔ left = 0 ∧ right = 0 :=
  BurgersPlane.localSpeed_eq_zero_iff left right

theorem zero_pair_fluctuations :
    BurgersLine.nativeMinus 0 0 = 0 ∧ BurgersLine.nativePlus 0 0 = 0 := by
  norm_num [BurgersLine.nativeMinus, BurgersLine.nativePlus, BurgersLine.localSpeed, BurgersLine.physicalFlux]

theorem guarded_public_waves_eq_native (left right : ℝ) :
    BurgersLine.guardedPublicMinus left right = BurgersLine.nativeMinus left right ∧
    BurgersLine.guardedPublicPlus left right = BurgersLine.nativePlus left right :=
  BurgersLine.guarded_public_waves_eq_native left right

theorem pinned_reconstructed_split {G : PeriodicGrid} (u : State G) (j : Cell G) :
    let jump := BurgersLine.leftTrace .periodic u (j + 1) - BurgersLine.rightTrace .periodic u j
    let z := BurgersLine.secant .periodic u j
    let α := BurgersLine.speed .periodic u j
    BurgersLine.fluctuationMinus .periodic u j = (z - α) / 2 * jump ∧
    BurgersLine.fluctuationPlus .periodic u j = (z + α) / 2 * jump := by
  simp only [BurgersLine.fluctuationMinus, BurgersLine.fluctuationPlus, BurgersLine.activeFace,
    true_or, if_true, BurgersLine.nativeMinus, BurgersLine.nativePlus, BurgersLine.physicalFlux,
    BurgersLine.secant, BurgersLine.speed]
  constructor <;> ring

/-- Positive signed diffusion flux at a face. At the seam, the unwrapped coordinate jump is `dx`. -/
def diffusiveFlux (ν dx : ℝ) (u : State G) (j : Cell G) : ℝ :=
  ν * ((u (j + 1) - u j) / dx)

theorem centered_flux_eq_gradient (ν dx x left right : ℝ) :
    ν * ((right - left) / ((x + dx) - x)) = (ν / dx) * (right - left) := by
  rw [show x + dx - x = dx by ring]
  ring

/-- Both the reconstructed convective term and the centered face fluxes use the same input. -/
def euler (ν dt dx : ℝ) (u : State G) : State G := fun j =>
  u j - (dt / dx) * (BurgersPlane.lineChange .periodic u j -
    (diffusiveFlux ν dx u j - diffusiveFlux ν dx u (j - 1)))

def numericalFlux (ν dx : ℝ) (u : State G) (j : Cell G) : ℝ :=
  BurgersLine.numericalFlux .periodic u j - diffusiveFlux ν dx u j

theorem euler_eq_flux_difference {G : PeriodicGrid} (ν dt dx : ℝ) (u : State G) (j : Cell G) :
    euler ν dt dx u j = u j - (dt / dx) * (numericalFlux ν dx u j - numericalFlux ν dx u (j - 1)) := by
  have h := BurgersLine.euler_eq_flux_difference .periodic (dt / dx) u j
  simp only [BurgersLine.euler, BurgersLine.transfer, ite_self, mul_zero, add_zero] at h
  unfold euler numericalFlux BurgersPlane.lineChange
  linarith

def diffusionWeight (ν dt dx : ℝ) : ℝ := 2 * ν * dt / dx ^ 2

def Admissible (ν dt dx M : ℝ) : Prop :=
  0 < dx ∧ 0 ≤ dt ∧ 0 < ν ∧ 3 * M * dt / dx + diffusionWeight ν dt dx ≤ 1

def blend (weight : ℝ) (u v : State G) : State G :=
  fun j => (1 - weight) * u j + weight * v j

def neighborAverage (u : State G) : State G :=
  blend (1 / 2) (cyclicShift (-1) u) (cyclicShift 1 u)

def ssprk2 (ν dt dx : ℝ) (u : State G) : State G :=
  blend (1 / 2) u (euler ν dt dx (euler ν dt dx u))

def iterate (ν dt dx : ℝ) (steps : ℕ) (u : State G) : State G :=
  match steps with
  | 0 => u
  | k + 1 => ssprk2 ν dt dx (iterate ν dt dx k u)

theorem euler_eq_add_average {G : PeriodicGrid} (ν dt dx : ℝ) (u : State G) (j : Cell G)
    (hdx : 0 < dx) :
    euler ν dt dx u j = BurgersLine.euler .periodic (dt / dx) u j +
      diffusionWeight ν dt dx * (neighborAverage u j - u j) := by
  simp only [euler, BurgersPlane.lineChange, BurgersLine.euler, diffusiveFlux,
    neighborAverage, blend, cyclicShift, sub_eq_add_neg]
  unfold diffusionWeight
  field_simp [ne_of_gt hdx]
  ring_nf

theorem euler_eq_blend {G : PeriodicGrid} (ν dt dx : ℝ) (u : State G)
    (hdx : 0 < dx) (hw : diffusionWeight ν dt dx < 1) :
    euler ν dt dx u = blend (diffusionWeight ν dt dx)
      (BurgersLine.euler .periodic ((dt / dx) / (1 - diffusionWeight ν dt dx)) u) (neighborAverage u) := by
  have hn : 1 - diffusionWeight ν dt dx ≠ 0 := sub_ne_zero.mpr (ne_of_gt hw)
  funext j
  rw [euler_eq_add_average ν dt dx u j hdx]
  simp only [blend, BurgersLine.euler]
  field_simp [hn]
  ring

theorem euler_zero_diffusion_weight {G : PeriodicGrid} (ν dt dx : ℝ) (u : State G)
    (hdx : 0 < dx) (hw : diffusionWeight ν dt dx = 0) :
    euler ν dt dx u = BurgersLine.euler .periodic (dt / dx) u := by
  funext j
  simp [euler_eq_add_average ν dt dx u j hdx, hw]

theorem diffusionWeight_bounds {G : PeriodicGrid} {ν dt dx M : ℝ} {u : State G}
    (h : Admissible ν dt dx M) (hu : bounded M u) :
    0 ≤ diffusionWeight ν dt dx ∧ diffusionWeight ν dt dx ≤ 1 := by
  have hM := (abs_nonneg (u 0)).trans (hu 0)
  have ha : 0 ≤ 3 * M * dt / dx := by
    have := h.1.le
    have := h.2.1
    positivity
  exact ⟨by
    unfold diffusionWeight
    have := h.2.1
    have := h.2.2.1.le
    positivity, by linarith [h.2.2.2]⟩

theorem inviscid_blend_cfl {ν dt dx M : ℝ} (h : Admissible ν dt dx M)
    (hw : diffusionWeight ν dt dx < 1) :
    0 ≤ (dt / dx) / (1 - diffusionWeight ν dt dx) ∧
    ((dt / dx) / (1 - diffusionWeight ν dt dx)) * M ≤ 1 / 3 := by
  have hp : 0 < 1 - diffusionWeight ν dt dx := sub_pos.mpr hw
  have hdx : 0 < dx := h.1
  refine ⟨div_nonneg (div_nonneg h.2.1 hdx.le) hp.le, ?_⟩
  rw [div_mul_eq_mul_div, div_le_iff₀ hp]
  have heq : 3 * M * dt / dx = 3 * ((dt / dx) * M) := by ring
  linarith [h.2.2.2]

theorem euler_pure_averaging {G : PeriodicGrid} {ν dt dx M : ℝ} {u : State G}
    (h : Admissible ν dt dx M) (hu : bounded M u) (hw : diffusionWeight ν dt dx = 1) :
    M = 0 ∧ euler ν dt dx u = neighborAverage u := by
  have hdt : 0 < dt := lt_of_le_of_ne h.2.1 (by
    intro hz
    simp [← hz, diffusionWeight] at hw)
  have hs : 0 < dt / dx := div_pos hdt h.1
  have hM := (abs_nonneg (u 0)).trans (hu 0)
  have heq : 3 * M * dt / dx = 3 * ((dt / dx) * M) := by ring
  have hprod : (dt / dx) * M ≤ 0 := by linarith [h.2.2.2]
  have hzero : M = 0 := le_antisymm
    (le_of_not_gt fun ht => (not_lt_of_ge hprod) (mul_pos hs ht)) hM
  have hu_zero (j : Cell G) : u j = 0 :=
    abs_eq_zero.mp (le_antisymm (hzero ▸ hu j) (abs_nonneg _))
  refine ⟨hzero, ?_⟩
  funext j
  rw [euler_eq_add_average ν dt dx u j h.1]
  simp [hw, BurgersLine.euler, BurgersLine.fluctuationMinus, BurgersLine.fluctuationPlus,
    BurgersLine.volume, BurgersLine.rightTrace, BurgersLine.leftTrace, BurgersLine.slope,
    BurgersLine.difference, BurgersLine.nativeMinmod, BurgersLine.nativeMinus, BurgersLine.nativePlus,
    BurgersLine.physicalFlux, hu_zero]

private theorem blend_inRange {weight lower upper : ℝ} {u v : State G}
    (hw : 0 ≤ weight) (hw' : weight ≤ 1)
    (hu : inRange lower upper u) (hv : inRange lower upper v) :
    inRange lower upper (blend weight u v) := by
  intro j
  have h₁ := sub_nonneg.mpr hw'
  constructor
  · calc
      lower = (1 - weight) * lower + weight * lower := by ring
      _ ≤ _ := add_le_add (mul_le_mul_of_nonneg_left (hu j).1 h₁)
        (mul_le_mul_of_nonneg_left (hv j).1 hw)
  · calc
      blend weight u v j ≤ (1 - weight) * upper + weight * upper :=
        add_le_add (mul_le_mul_of_nonneg_left (hu j).2 h₁) (mul_le_mul_of_nonneg_left (hv j).2 hw)
      _ = upper := by ring

private theorem neighborAverage_inRange {lower upper : ℝ} {u : State G}
    (hu : inRange lower upper u) : inRange lower upper (neighborAverage u) :=
  blend_inRange (by norm_num) (by norm_num) (fun j => hu (j + (-1))) (fun j => hu (j + 1))

private theorem blend_variation_le {weight : ℝ} (u v : State G)
    (hw : 0 ≤ weight) (hw' : weight ≤ 1) :
    totalVariation (blend weight u v) ≤ (1 - weight) * totalVariation u + weight * totalVariation v := by
  simp only [totalVariation, Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro j _
  have hdiff : forwardDifference (blend weight u v) j =
      (1 - weight) * forwardDifference u j + weight * forwardDifference v j := by
    unfold forwardDifference blend
    ring
  rw [hdiff]
  simpa only [abs_mul, abs_of_nonneg (sub_nonneg.mpr hw'), abs_of_nonneg hw] using
    abs_add_le ((1 - weight) * forwardDifference u j) (weight * forwardDifference v j)

private theorem neighborAverage_tvd (u : State G) : totalVariation (neighborAverage u) ≤ totalVariation u := by
  have h := blend_variation_le (cyclicShift (-1) u) (cyclicShift 1 u) (by norm_num : (0 : ℝ) ≤ 1 / 2)
    (by norm_num : (1 : ℝ) / 2 ≤ 1)
  rw [totalVariation_cyclicShift, totalVariation_cyclicShift] at h
  change totalVariation (blend (1 / 2) (cyclicShift (-1) u) (cyclicShift 1 u)) ≤ _
  linarith

theorem euler_inRange {G : PeriodicGrid} {ν dt dx M lower upper : ℝ} {u : State G}
    (h : Admissible ν dt dx M) (hu : bounded M u) (hrange : inRange lower upper u) :
    inRange lower upper (euler ν dt dx u) := by
  obtain ⟨hwn, hwo⟩ := diffusionWeight_bounds h hu
  have hAvg := neighborAverage_inRange hrange
  rcases lt_or_eq_of_le hwo with hw | hw
  · rw [euler_eq_blend ν dt dx u h.1 hw]
    obtain ⟨hscale, hcfl⟩ := inviscid_blend_cfl h hw
    exact blend_inRange hwn hwo (BurgersEvolution.euler_inRange .periodic hscale hcfl hu hrange) hAvg
  · rwa [(euler_pure_averaging h hu hw).2]

private theorem euler_bounded {ν dt dx M : ℝ} {u : State G}
    (h : Admissible ν dt dx M) (hu : bounded M u) : bounded M (euler ν dt dx u) :=
  fun j => abs_le.mpr (euler_inRange h hu (fun k => abs_le.mp (hu k)) j)

theorem euler_tvd {G : PeriodicGrid} {ν dt dx M : ℝ} {u : State G}
    (h : Admissible ν dt dx M) (hu : bounded M u) :
    totalVariation (euler ν dt dx u) ≤ totalVariation u := by
  obtain ⟨hwn, hwo⟩ := diffusionWeight_bounds h hu
  have hAvg := neighborAverage_tvd u
  rcases lt_or_eq_of_le hwo with hw | hw
  · rw [euler_eq_blend ν dt dx u h.1 hw]
    obtain ⟨hscale, hcfl⟩ := inviscid_blend_cfl h hw
    have hInv := BurgersEvolution.euler_tvd .periodic hscale hcfl hu
    simp only [BurgersEvolution.totalVariation_periodic_eq] at hInv
    have hMix := blend_variation_le
      (BurgersLine.euler .periodic ((dt / dx) / (1 - diffusionWeight ν dt dx)) u)
      (neighborAverage u) hwn hwo
    refine hMix.trans ?_
    calc
      _ ≤ (1 - diffusionWeight ν dt dx) * totalVariation u + diffusionWeight ν dt dx * totalVariation u :=
        add_le_add (mul_le_mul_of_nonneg_left hInv (sub_nonneg.mpr hwo)) (mul_le_mul_of_nonneg_left hAvg hwn)
      _ = _ := by ring
  · rwa [(euler_pure_averaging h hu hw).2]

theorem euler_periodic_mass {G : PeriodicGrid} (ν dt dx : ℝ) (u : State G) :
    mass dx (euler ν dt dx u) = mass dx u := by
  have hShift : (∑ j, numericalFlux ν dx u (j - 1)) = ∑ j, numericalFlux ν dx u j := by
    simpa only [sub_eq_add_neg] using sum_cyclicShift (numericalFlux ν dx u) (-1 : Cell G)
  simp only [mass, euler_eq_flux_difference, Finset.sum_sub_distrib, ← Finset.mul_sum, hShift, sub_self,
    mul_zero, sub_zero]

theorem ssprk2_inRange {G : PeriodicGrid} {ν dt dx M lower upper : ℝ} {u : State G}
    (h : Admissible ν dt dx M) (hu : bounded M u) (hrange : inRange lower upper u) :
    inRange lower upper (ssprk2 ν dt dx u) :=
  blend_inRange (by norm_num) (by norm_num) hrange
    (euler_inRange h (euler_bounded h hu) (euler_inRange h hu hrange))

private theorem ssprk2_bounded {ν dt dx M : ℝ} {u : State G}
    (h : Admissible ν dt dx M) (hu : bounded M u) : bounded M (ssprk2 ν dt dx u) :=
  fun j => abs_le.mpr (ssprk2_inRange h hu (fun k => abs_le.mp (hu k)) j)

theorem ssprk2_tvd {G : PeriodicGrid} {ν dt dx M : ℝ} {u : State G}
    (h : Admissible ν dt dx M) (hu : bounded M u) :
    totalVariation (ssprk2 ν dt dx u) ≤ totalVariation u := by
  have h₁ := euler_tvd h hu
  have h₂ := euler_tvd h (euler_bounded h hu)
  have hMix := blend_variation_le u (euler ν dt dx (euler ν dt dx u))
    (by norm_num : (0 : ℝ) ≤ 1 / 2) (by norm_num : (1 : ℝ) / 2 ≤ 1)
  change totalVariation (blend (1 / 2) u (euler ν dt dx (euler ν dt dx u))) ≤ _
  linarith

theorem ssprk2_periodic_mass {G : PeriodicGrid} (ν dt dx : ℝ) (u : State G) :
    mass dx (ssprk2 ν dt dx u) = mass dx u := by
  have hBlend (weight : ℝ) (v w : State G) :
      mass dx (blend weight v w) = (1 - weight) * mass dx v + weight * mass dx w := by
    simp only [mass, blend, Finset.sum_add_distrib, ← Finset.mul_sum]
    ring
  rw [ssprk2, hBlend, euler_periodic_mass, euler_periodic_mass]
  ring

private theorem iterate_bounded {ν dt dx M : ℝ} {u : State G}
    (h : Admissible ν dt dx M) (hu : bounded M u) (steps : ℕ) :
    bounded M (iterate ν dt dx steps u) := by
  induction steps with
  | zero => exact hu
  | succ k ih => exact ssprk2_bounded h ih

theorem iterate_inRange {G : PeriodicGrid} {ν dt dx M lower upper : ℝ} {u : State G}
    (h : Admissible ν dt dx M) (hu : bounded M u) (hrange : inRange lower upper u) (steps : ℕ) :
    inRange lower upper (iterate ν dt dx steps u) := by
  induction steps with
  | zero => exact hrange
  | succ k ih => exact ssprk2_inRange h (iterate_bounded h hu k) ih

theorem iterate_tvd {G : PeriodicGrid} {ν dt dx M : ℝ} {u : State G}
    (h : Admissible ν dt dx M) (hu : bounded M u) (steps : ℕ) :
    totalVariation (iterate ν dt dx steps u) ≤ totalVariation u := by
  induction steps with
  | zero => exact le_rfl
  | succ k ih => exact (ssprk2_tvd h (iterate_bounded h hu k)).trans ih

theorem iterate_periodic_mass {G : PeriodicGrid} (ν dt dx : ℝ) (u : State G) (steps : ℕ) :
    mass dx (iterate ν dt dx steps u) = mass dx u := by
  induction steps with
  | zero => rfl
  | succ k ih => rw [iterate, ssprk2_periodic_mass, ih]

end
end CourantKernel.ViscousLine
