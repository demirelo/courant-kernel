import CourantKernel.ViscousLine
import CourantKernel.ColeHopf

/-! Unsplit real finite-volume stages and analytic reference fields on periodic squares and cubes. -/
namespace CourantKernel.ViscousGrids

open scoped BigOperators

noncomputable section

inductive Dimension where
  | square
  | cube

def Dimension.count : Dimension → ℕ
  | .square => 2
  | .cube => 3

abbrev Axis (d : Dimension) := Fin d.count

abbrev Point (d : Dimension) (G : PeriodicGrid) := Axis d → G.Cell

abbrev State (d : Dimension) (G : PeriodicGrid) := Point d G → ℝ

variable {d : Dimension} {G : PeriodicGrid}

private theorem count_pos (d : Dimension) : 0 < (d.count : ℝ) := by
  cases d <;> norm_num [Dimension.count]

def line (u : State d G) (p : Point d G) (axis : Axis d) : G.State :=
  fun i => u (Function.update p axis i)

def shift (p : Point d G) (axis : Axis d) (offset : G.Cell) : Point d G :=
  Function.update p axis (p axis + offset)

def directionalChange (ν dx : ℝ) (u : State d G) (p : Point d G) (axis : Axis d) : ℝ :=
  let v := line u p axis
  let j := p axis
  BurgersPlane.lineChange .periodic v j -
    (ViscousLine.diffusiveFlux ν dx v j - ViscousLine.diffusiveFlux ν dx v (j - 1))

def faceFlux (ν dx : ℝ) (u : State d G) (p : Point d G) (axis : Axis d) : ℝ :=
  ViscousLine.numericalFlux ν dx (line u p axis) (p axis)

def euler (ν dt dx : ℝ) (u : State d G) : State d G :=
  fun p => u p - (dt / dx) * ∑ axis, directionalChange ν dx u p axis

def ssprk2 (ν dt dx : ℝ) (u : State d G) : State d G :=
  fun p => (1 / 2) * u p + (1 / 2) * euler ν dt dx (euler ν dt dx u) p

def iterate (ν dt dx : ℝ) (steps : ℕ) (u : State d G) : State d G :=
  match steps with
  | 0 => u
  | k + 1 => ssprk2 ν dt dx (iterate ν dt dx k u)

def Admissible (d : Dimension) (ν dt dx M : ℝ) : Prop :=
  0 < dx ∧ 0 ≤ dt ∧ 0 < ν ∧ (d.count : ℝ) * (3 * M * dt / dx + ViscousLine.diffusionWeight ν dt dx) ≤ 1

def bounded (M : ℝ) (u : State d G) : Prop :=
  ∀ p, |u p| ≤ M

def inRange (lo hi : ℝ) (u : State d G) : Prop :=
  ∀ p, lo ≤ u p ∧ u p ≤ hi

def mass (dx : ℝ) (u : State d G) : ℝ :=
  dx ^ d.count * ∑ p, u p

theorem line_admissible (d : Dimension) {ν dt dx M : ℝ} (h : Admissible d ν dt dx M) :
    ViscousLine.Admissible ν ((d.count : ℝ) * dt) dx M := by
  obtain ⟨hx, ht, hν, hbound⟩ := h
  refine ⟨hx, mul_nonneg (count_pos d).le ht, hν, ?_⟩
  convert hbound using 1
  unfold ViscousLine.diffusionWeight
  ring

theorem euler_eq_mean {d : Dimension} {G : PeriodicGrid} (ν dt dx : ℝ) (u : State d G) (p : Point d G) :
    euler ν dt dx u p = (1 / (d.count : ℝ)) *
      ∑ axis, ViscousLine.euler ν ((d.count : ℝ) * dt) dx (line u p axis) (p axis) := by
  have hline (axis : Axis d) :
      ViscousLine.euler ν ((d.count : ℝ) * dt) dx (line u p axis) (p axis) =
        u p - ((d.count : ℝ) * dt / dx) * directionalChange ν dx u p axis := by
    simp only [ViscousLine.euler, directionalChange, line, Function.update_eq_self]
  simp only [euler, hline, Finset.sum_sub_distrib, ← Finset.mul_sum, Finset.sum_const, Finset.card_univ,
    Fintype.card_fin, nsmul_eq_mul]
  field_simp [(count_pos d).ne']

private theorem line_of_shift (u : State d G) (p : Point d G) (axis : Axis d) (offset : G.Cell) :
    line u (shift p axis offset) axis = line u p axis := by
  funext j
  simp only [line, shift, Function.update_idem]

theorem directionalChange_eq_flux_difference {d : Dimension} {G : PeriodicGrid} (ν dx : ℝ) (u : State d G)
    (p : Point d G) (axis : Axis d) (hdx : 0 < dx) :
    directionalChange ν dx u p axis = faceFlux ν dx u p axis - faceFlux ν dx u (shift p axis (-1)) axis := by
  have h := ViscousLine.euler_eq_flux_difference ν dx dx (line u p axis) (p axis)
  simp only [ViscousLine.euler, div_self hdx.ne', one_mul] at h
  unfold directionalChange faceFlux
  rw [line_of_shift]
  simp only [shift, Function.update_self, ← sub_eq_add_neg]
  linarith

theorem euler_eq_flux_divergences {d : Dimension} {G : PeriodicGrid} (ν dt dx : ℝ) (u : State d G)
    (p : Point d G) (hdx : 0 < dx) :
    euler ν dt dx u p = u p - (dt / dx) *
      ∑ axis, (faceFlux ν dx u p axis - faceFlux ν dx u (shift p axis (-1)) axis) := by
  simp only [euler, directionalChange_eq_flux_difference ν dx u _ _ hdx]

private theorem sum_shift (f : Point d G → ℝ) (axis : Axis d) (offset : G.Cell) :
    (∑ p, f (shift p axis offset)) = ∑ p, f p := by
  let permutation : Point d G ≃ Point d G := {
    toFun := fun p => shift p axis offset
    invFun := fun p => shift p axis (-offset)
    left_inv := by
      intro p
      simp only [shift, Function.update_self, add_neg_cancel_right, Function.update_idem, Function.update_eq_self]
    right_inv := by
      intro p
      simp only [shift, Function.update_self, neg_add_cancel_right, Function.update_idem, Function.update_eq_self]
  }
  exact permutation.sum_comp f

theorem euler_periodic_mass {d : Dimension} {G : PeriodicGrid} (ν dt dx : ℝ) (u : State d G) (hdx : 0 < dx) :
    mass dx (euler ν dt dx u) = mass dx u := by
  have hzero : (∑ p, ∑ axis, (faceFlux ν dx u p axis - faceFlux ν dx u (shift p axis (-1)) axis)) = 0 := by
    rw [Finset.sum_comm]
    apply Finset.sum_eq_zero
    intro axis _
    simp only [Finset.sum_sub_distrib, sum_shift (fun p => faceFlux ν dx u p axis), sub_self]
  simp only [Finset.sum_sub_distrib] at hzero
  simp only [mass, euler_eq_flux_divergences ν dt dx u _ hdx, Finset.sum_sub_distrib, ← Finset.mul_sum,
    hzero, mul_zero, sub_zero]

theorem ssprk2_periodic_mass {d : Dimension} {G : PeriodicGrid} (ν dt dx : ℝ) (u : State d G) (hdx : 0 < dx) :
    mass dx (ssprk2 ν dt dx u) = mass dx u := by
  have hline (v : State d G) : (∑ p, euler ν dt dx v p) = ∑ p, v p := by
    have h := euler_periodic_mass ν dt dx v hdx
    unfold mass at h
    exact mul_left_cancel₀ (pow_ne_zero _ hdx.ne') h
  simp only [mass, ssprk2, Finset.sum_add_distrib, ← Finset.mul_sum, hline]
  ring

theorem iterate_periodic_mass {d : Dimension} {G : PeriodicGrid} (ν dt dx : ℝ) (u : State d G) (steps : ℕ)
    (hdx : 0 < dx) : mass dx (iterate ν dt dx steps u) = mass dx u := by
  induction steps with
  | zero => rfl
  | succ k ih => rw [iterate, ssprk2_periodic_mass _ _ _ _ hdx, ih]

theorem euler_inRange {d : Dimension} {G : PeriodicGrid} {ν dt dx M lo hi : ℝ} {u : State d G}
    (h : Admissible d ν dt dx M) (hu : bounded M u) (hrange : inRange lo hi u) :
    inRange lo hi (euler ν dt dx u) := by
  intro p
  have hline (axis : Axis d) : BurgersEvolution.inRange lo hi
      (ViscousLine.euler ν ((d.count : ℝ) * dt) dx (line u p axis)) :=
    ViscousLine.euler_inRange (line_admissible d h) (fun j => hu (Function.update p axis j))
      (fun j => hrange (Function.update p axis j))
  rw [euler_eq_mean]
  have hd := count_pos d
  have hcancel (r : ℝ) : (1 / (d.count : ℝ)) * ∑ _axis : Axis d, r = r := by
    simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    field_simp [hd.ne']
  constructor
  · calc
      lo = (1 / (d.count : ℝ)) * ∑ _axis : Axis d, lo := (hcancel lo).symm
      _ ≤ _ := mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun axis _ => (hline axis (p axis)).1)
        (div_nonneg (by norm_num) hd.le)
  · calc
      _ ≤ (1 / (d.count : ℝ)) * ∑ _axis : Axis d, hi :=
        mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun axis _ => (hline axis (p axis)).2)
          (div_nonneg (by norm_num) hd.le)
      _ = hi := hcancel hi

private theorem euler_bounded {ν dt dx M : ℝ} {u : State d G}
    (h : Admissible d ν dt dx M) (hu : bounded M u) : bounded M (euler ν dt dx u) :=
  fun p => abs_le.mpr (euler_inRange h hu (fun q => abs_le.mp (hu q)) p)

theorem ssprk2_inRange {d : Dimension} {G : PeriodicGrid} {ν dt dx M lo hi : ℝ} {u : State d G}
    (h : Admissible d ν dt dx M) (hu : bounded M u) (hrange : inRange lo hi u) :
    inRange lo hi (ssprk2 ν dt dx u) := by
  have hEnd := euler_inRange h (euler_bounded h hu) (euler_inRange h hu hrange)
  intro p
  unfold ssprk2
  constructor <;> linarith [(hrange p).1, (hrange p).2, (hEnd p).1, (hEnd p).2]

theorem iterate_bounded {d : Dimension} {G : PeriodicGrid} {ν dt dx M : ℝ} {u : State d G}
    (h : Admissible d ν dt dx M) (hu : bounded M u) (steps : ℕ) : bounded M (iterate ν dt dx steps u) := by
  induction steps with
  | zero => exact hu
  | succ k ih =>
    exact fun p => abs_le.mpr (ssprk2_inRange h ih (fun q => abs_le.mp (ih q)) p)

theorem iterate_inRange {d : Dimension} {G : PeriodicGrid} {ν dt dx M lo hi : ℝ} {u : State d G}
    (h : Admissible d ν dt dx M) (hu : bounded M u) (hrange : inRange lo hi u) (steps : ℕ) :
    inRange lo hi (iterate ν dt dx steps u) := by
  induction steps with
  | zero => exact hrange
  | succ k ih => exact ssprk2_inRange h (iterate_bounded h hu k) ih

abbrev Coordinates (d : Dimension) := Axis d → ℝ

def spatialProfile (f : Coordinates d → ℝ) (p : Coordinates d) (axis : Axis d) : ℝ → ℝ :=
  fun s => f (Function.update p axis s)

/-- The scalar viscous Burgers equation with the same flux in all directions. -/
def Solves (ν : ℝ) (f : ℝ → Coordinates d → ℝ) (t : ℝ) (p : Coordinates d) : Prop :=
  deriv (fun s => f s p) t + f t p * (∑ axis, deriv (spatialProfile (f t) p axis) (p axis)) =
    ν * ∑ axis, deriv (deriv (spatialProfile (f t) p axis)) (p axis)

def axisField (ν b : ℝ) (active : Axis d) (t : ℝ) (p : Coordinates d) : ℝ :=
  ColeHopf.u ν b t (p active)

def diagonalField (ν b : ℝ) (t : ℝ) (p : Coordinates d) : ℝ :=
  ColeHopf.u ν b ((d.count : ℝ) * t) (∑ axis, p axis)

theorem axis_pde {d : Dimension} (ν b t : ℝ) (active : Axis d) (p : Coordinates d)
    (hν : 0 < ν) (ht : 0 ≤ t) : Solves ν (axisField ν b active) t p := by
  have hprofile (axis : Axis d) : spatialProfile (axisField ν b active t) p axis =
      if axis = active then ColeHopf.u ν b t else fun _ => ColeHopf.u ν b t (p active) := by
    funext z
    by_cases h : axis = active
    · subst axis
      simp [spatialProfile, axisField]
    · simp [spatialProfile, axisField, h, Ne.symm h]
  have h₁ (axis : Axis d) :
      deriv (spatialProfile (axisField ν b active t) p axis) (p axis) =
        if axis = active then deriv (ColeHopf.u ν b t) (p active) else 0 := by
    rw [hprofile]
    by_cases h : axis = active
    · subst axis
      simp
    · simp [h]
  have h₂ (axis : Axis d) :
      deriv (deriv (spatialProfile (axisField ν b active t) p axis)) (p axis) =
        if axis = active then deriv (deriv (ColeHopf.u ν b t)) (p active) else 0 := by
    rw [hprofile]
    by_cases h : axis = active
    · subst axis
      simp
    · simp [h]
  simp only [Solves, h₁, h₂, Finset.sum_ite_eq', Finset.mem_univ, if_true, axisField]
  exact ColeHopf.viscous_burgers ν b t (p active) hν ht

private theorem sum_update (p : Coordinates d) (axis : Axis d) (z : ℝ) :
    (∑ i, Function.update p axis z i) = z + ((∑ i, p i) - p axis) := by
  have h (i : Axis d) : Function.update p axis z i = p i + if i = axis then z - p axis else 0 := by
    by_cases hi : i = axis
    · subst i
      simp
    · simp [hi]
  simp only [h, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ, if_true]
  ring

private theorem deriv_translate (f g : ℝ → ℝ) (hf : ∀ z, HasDerivAt f (g z) z) (c : ℝ) :
    deriv (fun z => f (z + c)) = fun z => deriv f (z + c) := by
  funext z
  rw [(hf (z + c)).deriv]
  have h := ((hf (z + c)).comp z ((hasDerivAt_id' z).add_const c)).deriv
  have heq : (f ∘ fun y : ℝ => y + c) = fun y => f (y + c) := rfl
  rwa [heq, mul_one] at h

theorem diagonal_time_deriv {d : Dimension} (ν b t : ℝ) (p : Coordinates d) (hν : 0 < ν) (ht : 0 ≤ t) :
    deriv (fun s => diagonalField ν b s p) t =
      (d.count : ℝ) * deriv (fun s => ColeHopf.u ν b s (∑ axis, p axis)) ((d.count : ℝ) * t) := by
  let time := (d.count : ℝ) * t
  let coord := ∑ axis, p axis
  have ht' : 0 ≤ time := mul_nonneg (count_pos d).le ht
  have h := ColeHopf.hasDerivAt_u_time ν b time coord hν ht'
  change deriv (fun s => ColeHopf.u ν b ((d.count : ℝ) * s) coord) t =
    (d.count : ℝ) * deriv (fun s => ColeHopf.u ν b s coord) time
  rw [h.deriv]
  have hc := (h.comp t ((hasDerivAt_id' t).const_mul (d.count : ℝ))).deriv
  rw [mul_one, mul_comm (-2 * ν * ColeHopf.ratioT ν b time coord)] at hc
  exact hc

theorem diagonal_spatial_derivs {d : Dimension} (ν b t : ℝ) (p : Coordinates d) (axis : Axis d)
    (hν : 0 < ν) (ht : 0 ≤ t) :
    deriv (spatialProfile (diagonalField ν b t) p axis) (p axis) =
      deriv (ColeHopf.u ν b ((d.count : ℝ) * t)) (∑ i, p i) ∧
    deriv (deriv (spatialProfile (diagonalField ν b t) p axis)) (p axis) =
      deriv (deriv (ColeHopf.u ν b ((d.count : ℝ) * t))) (∑ i, p i) := by
  let time := (d.count : ℝ) * t
  let c := (∑ i, p i) - p axis
  have ht' : 0 ≤ time := mul_nonneg (count_pos d).le ht
  have hprofile : spatialProfile (diagonalField ν b t) p axis = fun z => ColeHopf.u ν b time (z + c) := by
    funext z
    simp only [spatialProfile, diagonalField, sum_update, time, c]
  have hcoord : p axis + c = ∑ i, p i := by dsimp [c]; ring
  rw [hprofile, deriv_translate _ _ (fun z => ColeHopf.hasDerivAt_u_space ν b time z hν ht') c,
    deriv_translate _ _ (fun z => ColeHopf.hasDerivAt_deriv_u_space ν b time z hν ht') c]
  simp [hcoord, time]

theorem diagonal_pde {d : Dimension} (ν b t : ℝ) (p : Coordinates d) (hν : 0 < ν) (ht : 0 ≤ t) :
    Solves ν (diagonalField ν b) t p := by
  have ht' := mul_nonneg (count_pos d).le ht
  have h₁ (axis : Axis d) := (diagonal_spatial_derivs ν b t p axis hν ht).1
  have h₂ (axis : Axis d) := (diagonal_spatial_derivs ν b t p axis hν ht).2
  unfold Solves
  rw [diagonal_time_deriv ν b t p hν ht]
  simp only [h₁, h₂, diagonalField,
    Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
  linarith [congrArg ((d.count : ℝ) * ·)
    (ColeHopf.viscous_burgers ν b ((d.count : ℝ) * t) (∑ axis, p axis) hν ht')]

theorem axis_field_speed_bound {d : Dimension} (b t : ℝ) (axis : Axis d) (p : Coordinates d) (ht : 0 ≤ t) :
    |axisField (1 / 64) b axis t p - b| ≤ Real.pi / 16 :=
  ColeHopf.field_speed_deviation b t (p axis) ht

theorem diagonal_field_speed_bound {d : Dimension} (b t : ℝ) (p : Coordinates d) (ht : 0 ≤ t) :
    |diagonalField (1 / 64) b t p - b| ≤ Real.pi / 16 :=
  ColeHopf.field_speed_deviation b ((d.count : ℝ) * t) (∑ axis, p axis) (mul_nonneg (count_pos d).le ht)

end
end CourantKernel.ViscousGrids
