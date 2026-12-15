import CourantKernel.BurgersLine
import CourantKernel.Harten

/-! Variation, range, and mass of the real scalar Burgers finite-volume evolution. -/
namespace CourantKernel.BurgersEvolution

open PeriodicGrid BurgersLine
open scoped BigOperators Classical

noncomputable section

variable {G : PeriodicGrid}

/-- Variation across active faces. The open boundary omits the periodic seam. -/
def totalVariation (boundary : Boundary) (u : State G) : ℝ :=
  ∑ j, |difference boundary u j|

theorem totalVariation_periodic_eq (u : State G) :
    totalVariation .periodic u = PeriodicGrid.totalVariation u := by
  simp [totalVariation, PeriodicGrid.totalVariation, difference, activeFace, forwardDifference]

theorem totalVariation_open_eq (u : State G) :
    totalVariation .openEnds u =
      ∑ j ∈ Finset.univ.filter (fun j : Cell G => j ≠ -1), |forwardDifference u j| := by
  rw [totalVariation, Finset.sum_filter]
  apply Finset.sum_congr rfl
  intro j _
  by_cases hj : j = -1 <;> simp [difference, activeFace, forwardDifference, hj]

/-- All cell averages lie in the closed interval with the given endpoints. -/
def inRange (lower upper : ℝ) (u : State G) : Prop :=
  ∀ j, lower ≤ u j ∧ u j ≤ upper

private theorem scaled_face_bound (boundary : Boundary) {scale M : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : scale * M ≤ 1 / 3) (hu : bounded M u) (j : Cell G) :
    scale * negativeCoefficient boundary u j + scale * positiveCoefficient boundary u j ≤ 1 := by
  calc
    scale * negativeCoefficient boundary u j + scale * positiveCoefficient boundary u j =
        scale * (negativeCoefficient boundary u j + positiveCoefficient boundary u j) := by ring
    _ ≤ scale * (2 * M) := mul_le_mul_of_nonneg_left (face_coefficient_sum_le boundary hu j) hscale
    _ ≤ 1 := by linarith

private theorem scaled_row_bound (boundary : Boundary) {scale M : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : scale * M ≤ 1 / 3) (hu : bounded M u) (j : Cell G) :
    scale * negativeCoefficient boundary u j + scale * positiveCoefficient boundary u (j - 1) ≤ 1 := by
  calc
    scale * negativeCoefficient boundary u j + scale * positiveCoefficient boundary u (j - 1) =
        scale * (negativeCoefficient boundary u j + positiveCoefficient boundary u (j - 1)) := by ring
    _ ≤ scale * (3 * M) := mul_le_mul_of_nonneg_left (row_coefficient_sum_le boundary hu j) hscale
    _ ≤ 1 := by linarith

/-- The Euler stage decreases variation on both boundary types. -/
theorem euler_tvd (boundary : Boundary) {scale M : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : scale * M ≤ 1 / 3) (hu : bounded M u) :
    totalVariation boundary (euler boundary scale u) ≤ totalVariation boundary u := by
  let c := fun j : Cell G => scale * negativeCoefficient boundary u j
  let a := fun j : Cell G => scale * positiveCoefficient boundary u j
  let d := difference boundary u
  have hC (j : Cell G) : 0 ≤ c j := mul_nonneg hscale (coefficient_nonnegative boundary u j).1
  have hA (j : Cell G) : 0 ≤ a j := mul_nonneg hscale (coefficient_nonnegative boundary u j).2
  have hCenter (j : Cell G) : 0 ≤ 1 - c j - a j := by
    linarith [show c j + a j ≤ 1 from scaled_face_bound boundary hscale hcfl hu j]
  have hUpdate (j : Cell G) : euler boundary scale u j =
      u j + c j * d j - a (j - 1) * d (j - 1) := by
    rw [euler_eq_incremental]
    dsimp [c, a, d]
    ring
  have hPointwise (j : Cell G) : |difference boundary (euler boundary scale u) j| ≤
      c (j + 1) * |d (j + 1)| + (1 - c j - a j) * |d j| + a (j - 1) * |d (j - 1)| := by
    have hL := mul_nonneg (hC (j + 1)) (abs_nonneg (d (j + 1)))
    have hM := mul_nonneg (hCenter j) (abs_nonneg (d j))
    have hR := mul_nonneg (hA (j - 1)) (abs_nonneg (d (j - 1)))
    by_cases hj : activeFace boundary j
    · have hd : d j = u (j + 1) - u j := by simp [d, difference, hj]
      have hDiff : difference boundary (euler boundary scale u) j =
          c (j + 1) * d (j + 1) + (1 - c j - a j) * d j + a (j - 1) * d (j - 1) := by
        simp only [difference, if_pos hj, hUpdate, add_sub_cancel_right]
        rw [hd]
        ring
      rw [hDiff]
      simpa only [abs_mul, abs_of_nonneg (hC (j + 1)), abs_of_nonneg (hCenter j),
        abs_of_nonneg (hA (j - 1))] using
        abs_add_three (c (j + 1) * d (j + 1)) ((1 - c j - a j) * d j) (a (j - 1) * d (j - 1))
    · simp only [difference, if_neg hj, abs_zero]
      exact add_nonneg (add_nonneg hL hM) hR
  calc
    totalVariation boundary (euler boundary scale u) ≤
        ∑ j, (c (j + 1) * |d (j + 1)| + (1 - c j - a j) * |d j| + a (j - 1) * |d (j - 1)|) :=
      Finset.sum_le_sum fun j _ => hPointwise j
    _ = (∑ j, c j * |d j|) + (∑ j, (1 - c j - a j) * |d j|) + (∑ j, a j * |d j|) := by
      have hl := sum_cyclicShift (fun j => c j * |d j|) (1 : Cell G)
      have hr := sum_cyclicShift (fun j => a j * |d j|) (-1 : Cell G)
      simp only [Finset.sum_add_distrib, sub_eq_add_neg, hl, hr]
    _ = totalVariation boundary u := by
      rw [← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
      unfold totalVariation
      apply Finset.sum_congr rfl
      intro j _
      change c j * |d j| + (1 - c j - a j) * |d j| + a j * |d j| = |d j|
      ring

/-- The Euler stage keeps every cell in the range of the input. -/
theorem euler_inRange (boundary : Boundary) {scale M lower upper : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : scale * M ≤ 1 / 3) (hu : bounded M u) (hrange : inRange lower upper u) :
    inRange lower upper (euler boundary scale u) := by
  intro j
  let forward := if activeFace boundary j then u (j + 1) else u j
  let backward := if activeFace boundary (j - 1) then u (j - 1) else u j
  have hf : lower ≤ forward ∧ forward ≤ upper := by
    unfold forward
    split <;> apply hrange
  have hb : lower ≤ backward ∧ backward ≤ upper := by
    unfold backward
    split <;> apply hrange
  have hForward : difference boundary u j = forward - u j := by
    by_cases h : activeFace boundary j <;> simp [difference, forward, h]
  have hBackward : difference boundary u (j - 1) = u j - backward := by
    by_cases h : activeFace boundary (j - 1) <;> simp [difference, backward, h]
  let c := scale * negativeCoefficient boundary u j
  let a := scale * positiveCoefficient boundary u (j - 1)
  let center := 1 - c - a
  have hc : 0 ≤ c := mul_nonneg hscale (coefficient_nonnegative boundary u j).1
  have ha : 0 ≤ a := mul_nonneg hscale (coefficient_nonnegative boundary u (j - 1)).2
  have hm : 0 ≤ center := by
    have h : c + a ≤ 1 := scaled_row_bound boundary hscale hcfl hu j
    dsimp [center]
    linarith
  rw [euler_eq_incremental, hForward, hBackward]
  rw [show u j + scale * (negativeCoefficient boundary u j * (forward - u j) -
        positiveCoefficient boundary u (j - 1) * (u j - backward)) =
      center * u j + c * forward + a * backward by dsimp [center, c, a]; ring]
  constructor
  · calc
      lower = center * lower + c * lower + a * lower := by dsimp [center]; ring
      _ ≤ _ := add_le_add
        (add_le_add (mul_le_mul_of_nonneg_left (hrange j).1 hm) (mul_le_mul_of_nonneg_left hf.1 hc))
        (mul_le_mul_of_nonneg_left hb.1 ha)
  · calc
      _ ≤ center * upper + c * upper + a * upper := add_le_add
        (add_le_add (mul_le_mul_of_nonneg_left (hrange j).2 hm) (mul_le_mul_of_nonneg_left hf.2 hc))
        (mul_le_mul_of_nonneg_left hb.2 ha)
      _ = upper := by dsimp [center]; ring

theorem euler_bounded (boundary : Boundary) {scale M : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : scale * M ≤ 1 / 3) (hu : bounded M u) :
    bounded M (euler boundary scale u) := by
  intro j
  exact abs_le.mpr (euler_inRange boundary hscale hcfl hu (fun k => abs_le.mp (hu k)) j)

private def midpoint (u v : State G) : State G :=
  fun j => (1 / 2) * u j + (1 / 2) * v j

private theorem totalVariation_midpoint_le (boundary : Boundary) (u v : State G) :
    totalVariation boundary (midpoint u v) ≤ (1 / 2) * totalVariation boundary u +
      (1 / 2) * totalVariation boundary v := by
  unfold totalVariation
  rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro j _
  have hd : difference boundary (midpoint u v) j =
      (1 / 2) * (difference boundary u j + difference boundary v j) := by
    by_cases h : activeFace boundary j <;> simp only [difference, h, if_true, if_false, midpoint] <;> ring
  rw [hd, abs_mul, abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 1 / 2), ← mul_add]
  exact mul_le_mul_of_nonneg_left (abs_add_le _ _) (by norm_num)

/-- Both Euler stages preserve the range, as does their SSPRK2 blend with the input. -/
theorem ssprk2_inRange (boundary : Boundary) {scale M lower upper : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : scale * M ≤ 1 / 3) (hu : bounded M u) (hrange : inRange lower upper u) :
    inRange lower upper (ssprk2 boundary scale u) := by
  have hStage := euler_inRange boundary hscale hcfl hu hrange
  have hEnd := euler_inRange boundary hscale hcfl (euler_bounded boundary hscale hcfl hu) hStage
  intro j
  unfold ssprk2
  constructor <;> linarith [(hrange j).1, (hrange j).2, (hEnd j).1, (hEnd j).2]

theorem ssprk2_bounded (boundary : Boundary) {scale M : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : scale * M ≤ 1 / 3) (hu : bounded M u) :
    bounded M (ssprk2 boundary scale u) := by
  intro j
  exact abs_le.mpr (ssprk2_inRange boundary hscale hcfl hu (fun k => abs_le.mp (hu k)) j)

/-- The full SSPRK2 step decreases the variation across active faces. -/
theorem ssprk2_tvd (boundary : Boundary) {scale M : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : scale * M ≤ 1 / 3) (hu : bounded M u) :
    totalVariation boundary (ssprk2 boundary scale u) ≤ totalVariation boundary u := by
  change totalVariation boundary (midpoint u (euler boundary scale (euler boundary scale u))) ≤ _
  refine (totalVariation_midpoint_le boundary _ _).trans ?_
  have hStage := euler_tvd boundary hscale hcfl hu
  have hEnd := euler_tvd boundary hscale hcfl (euler_bounded boundary hscale hcfl hu)
  linarith

/-- Fixed-step repeated SSPRK2 integration. -/
def iterate (boundary : Boundary) (scale : ℝ) (steps : ℕ) (u : State G) : State G :=
  match steps with
  | 0 => u
  | k + 1 => ssprk2 boundary scale (iterate boundary scale k u)

theorem iterate_bounded (boundary : Boundary) {scale M : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : scale * M ≤ 1 / 3) (hu : bounded M u) (steps : ℕ) :
    bounded M (iterate boundary scale steps u) := by
  induction steps with
  | zero => exact hu
  | succ k ih => exact ssprk2_bounded boundary hscale hcfl ih

theorem iterate_inRange (boundary : Boundary) {scale M lower upper : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : scale * M ≤ 1 / 3) (hu : bounded M u)
    (hrange : inRange lower upper u) (steps : ℕ) : inRange lower upper (iterate boundary scale steps u) := by
  induction steps with
  | zero => exact hrange
  | succ k ih => exact ssprk2_inRange boundary hscale hcfl (iterate_bounded boundary hscale hcfl hu k) ih

theorem iterate_tvd (boundary : Boundary) {scale M : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : scale * M ≤ 1 / 3) (hu : bounded M u) (steps : ℕ) :
    totalVariation boundary (iterate boundary scale steps u) ≤ totalVariation boundary u := by
  induction steps with
  | zero => exact le_rfl
  | succ k ih => exact (ssprk2_tvd boundary hscale hcfl (iterate_bounded boundary hscale hcfl hu k)).trans ih

/-- The integral of the piecewise constant grid state on cells of width `dx`. -/
def mass (dx : ℝ) (u : State G) : ℝ := dx * ∑ j, u j

/-- Euler mass changes by the inflow flux minus the outflow flux, weighted by `dt`. -/
theorem euler_mass_balance (boundary : Boundary) (dt dx : ℝ) (hdx : 0 < dx) (u : State G) :
    mass dx (euler boundary (dt / dx) u) = mass dx u + dt * transfer boundary u := by
  unfold mass
  let fluxDiff := fun j : Cell G => numericalFlux boundary u j - numericalFlux boundary u (j - 1)
  let endpoint := fun j : Cell G => if j = 0 then transfer boundary u else 0
  have hFlux : ∑ j, fluxDiff j = 0 := by
    have hShift : (∑ j, numericalFlux boundary u (j - 1)) = ∑ j, numericalFlux boundary u j := by
      simpa only [sub_eq_add_neg] using sum_cyclicShift (numericalFlux boundary u) (-1 : Cell G)
    simp only [fluxDiff, Finset.sum_sub_distrib, hShift, sub_self]
  have hEnd : ∑ j, endpoint j = transfer boundary u := by simp [endpoint]
  have hPoint (j : Cell G) : euler boundary (dt / dx) u j =
      u j - (dt / dx) * fluxDiff j + (dt / dx) * endpoint j := euler_eq_flux_difference boundary _ u j
  simp only [hPoint, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, hFlux, hEnd,
    mul_zero, sub_zero]
  field_simp

theorem euler_periodic_mass (dt dx : ℝ) (hdx : 0 < dx) (u : State G) :
    mass dx (euler .periodic (dt / dx) u) = mass dx u := by
  rw [euler_mass_balance .periodic dt dx hdx]
  simp [transfer]

/-- Time-integrated open boundary flux for one SSPRK2 step. -/
def transferIncrement (boundary : Boundary) (dt dx : ℝ) (u : State G) : ℝ :=
  (dt / 2) * (transfer boundary u + transfer boundary (euler boundary (dt / dx) u))

theorem ssprk2_mass_balance (boundary : Boundary) (dt dx : ℝ) (hdx : 0 < dx) (u : State G) :
    mass dx (ssprk2 boundary (dt / dx) u) = mass dx u + transferIncrement boundary dt dx u := by
  have hmid : ∀ v w : State G, mass dx (midpoint v w) = (1 / 2) * mass dx v + (1 / 2) * mass dx w := by
    intro v w
    simp only [mass, midpoint, Finset.sum_add_distrib, ← Finset.mul_sum]
    ring
  change mass dx (midpoint u (euler boundary (dt / dx) (euler boundary (dt / dx) u))) = _
  rw [hmid, euler_mass_balance boundary dt dx hdx, euler_mass_balance boundary dt dx hdx]
  unfold transferIncrement
  ring

/-- Sum the stage-weighted transfer over all completed steps. -/
theorem iterate_mass_balance (boundary : Boundary) (dt dx : ℝ) (hdx : 0 < dx) (u : State G) (steps : ℕ) :
    mass dx (iterate boundary (dt / dx) steps u) = mass dx u +
      ∑ k ∈ Finset.range steps, transferIncrement boundary dt dx (iterate boundary (dt / dx) k u) := by
  induction steps with
  | zero => simp [iterate]
  | succ k ih =>
    rw [iterate, ssprk2_mass_balance boundary dt dx hdx, ih, Finset.sum_range_succ, add_assoc]

/-- The periodic step has zero boundary transfer. -/
theorem ssprk2_periodic_mass (dt dx : ℝ) (hdx : 0 < dx) (u : State G) :
    mass dx (ssprk2 .periodic (dt / dx) u) = mass dx u := by
  rw [ssprk2_mass_balance .periodic dt dx hdx]
  simp [transferIncrement, transfer]

theorem iterate_periodic_mass (dt dx : ℝ) (hdx : 0 < dx) (u : State G) (steps : ℕ) :
    mass dx (iterate .periodic (dt / dx) steps u) = mass dx u := by
  rw [iterate_mass_balance .periodic dt dx hdx]
  simp [transferIncrement, transfer]

end
end CourantKernel.BurgersEvolution
