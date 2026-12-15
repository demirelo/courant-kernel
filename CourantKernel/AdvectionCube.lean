import CourantKernel.BurgersCube

/-!
# Signed constant advection on the periodic cube

The three face formulas at Lanyon AdvectionDiffusion revision
`71d2724e9d5bee03913a5a0fd151255f0478feed`, blob
`df5d9b5e72769d1a61a92f2f4cf839d5f808f2a6`, use the same signed LF
fluctuations with the corresponding velocity component. The exact real
transcriptions are available in `Lanyon.LinearAdvection1D`. This file
uses an explicit zero-speed branch in the guarded formulas.
-/
namespace CourantKernel.AdvectionCube

open BurgersCube (Axis State line inRange mass)
open scoped BigOperators

noncomputable section

abbrev Velocity := Axis → ℝ

def fluctuationMinus (a left right : ℝ) : ℝ := min a 0 * (right - left)

def fluctuationPlus (a left right : ℝ) : ℝ := max a 0 * (right - left)

def guardedPublicMinus (a left right : ℝ) : ℝ :=
  if a = 0 then 0 else Lanyon.LinearAdvection1D.leftFluctuation a left right

def guardedPublicPlus (a left right : ℝ) : ℝ :=
  if a = 0 then 0 else Lanyon.LinearAdvection1D.rightFluctuation a left right

theorem speedDenominator_eq_zero_iff (a : ℝ) : |a| = 0 ↔ a = 0 := abs_eq_zero

theorem fluctuations_zero (left right : ℝ) :
    fluctuationMinus 0 left right = 0 ∧ fluctuationPlus 0 left right = 0 := by
  simp [fluctuationMinus, fluctuationPlus]

/-- Interpret `a axis` as the directional velocity in any of the three pinned formulas. -/
theorem guarded_public_waves_eq_native (a : Velocity) (axis : Axis) (left right : ℝ) :
    guardedPublicMinus (a axis) left right = fluctuationMinus (a axis) left right ∧
    guardedPublicPlus (a axis) left right = fluctuationPlus (a axis) left right := by
  by_cases hz : a axis = 0
  · simp [hz, guardedPublicMinus, guardedPublicPlus, fluctuationMinus, fluctuationPlus]
  have habs : 0 < |a axis| := abs_pos.mpr hz
  have hneg : -|a axis| ≤ 0 := by linarith
  simp only [guardedPublicMinus, guardedPublicPlus, if_neg hz, fluctuationMinus, fluctuationPlus,
    Lanyon.LinearAdvection1D.leftFluctuation, Lanyon.LinearAdvection1D.rightFluctuation,
    Lanyon.LinearAdvection1D.speed1, Lanyon.LinearAdvection1D.speed2,
    Lanyon.LinearAdvection1D.wave1, Lanyon.LinearAdvection1D.wave2,
    min_eq_left hneg, min_eq_right habs.le, max_eq_right hneg, max_eq_left habs.le,
    mul_zero, zero_add, add_zero]
  rcases lt_or_gt_of_ne hz with ha | ha
  · rw [abs_of_neg ha, min_eq_left ha.le, max_eq_right ha.le]
    constructor <;> field_simp <;> ring
  · rw [abs_of_pos ha, min_eq_right ha.le, max_eq_left ha.le]
    constructor <;> field_simp <;> ring

variable {G : PeriodicGrid}

/-- Advective change from the incoming face fluctuations and the reconstructed cell fluxes. -/
def lineChange (a : ℝ) (u : G.State) (j : G.Cell) : ℝ :=
  fluctuationPlus a (Minmod.leftInterfaceState u (j - 1)) (Minmod.rightInterfaceState u (j - 1)) +
    fluctuationMinus a (Minmod.leftInterfaceState u j) (Minmod.rightInterfaceState u j) +
    (a * Minmod.rightReconstruction u j - a * Minmod.leftReconstruction u j)

theorem cellFluxChange_eq_slope {G : PeriodicGrid} (a : ℝ) (u : G.State) (j : G.Cell) :
    a * Minmod.rightReconstruction u j - a * Minmod.leftReconstruction u j = a * Minmod.slope u j := by
  rw [Minmod.leftReconstruction_eq_slope, Minmod.rightReconstruction_eq_slope]
  ring

theorem lineChange_eq_fluxDifference {G : PeriodicGrid} (a : ℝ) (u : G.State) (j : G.Cell) :
    lineChange a u j = Minmod.numericalFlux a u j - Minmod.numericalFlux a u (j - 1) := by
  unfold lineChange fluctuationPlus fluctuationMinus
  simp only [Minmod.rightInterfaceState, Minmod.leftInterfaceState, sub_add_cancel]
  by_cases ha : 0 ≤ a
  · rw [min_eq_right ha, max_eq_left ha, Minmod.numericalFlux_of_nonnegativeVelocity a ha,
      Minmod.numericalFlux_of_nonnegativeVelocity a ha]
    ring
  · have h := lt_of_not_ge ha
    rw [min_eq_left h.le, max_eq_right h.le, Minmod.numericalFlux_of_negativeVelocity a h,
      Minmod.numericalFlux_of_negativeVelocity a h, sub_add_cancel]
    ring

private theorem lineUpdate_eq (a scale : ℝ) (u : G.State) (j : G.Cell) :
    Minmod.update a scale 1 u j = u j - scale * lineChange a u j := by
  rw [lineChange_eq_fluxDifference]
  simp [Minmod.update, Minmod.spatialOperator]
  ring

private theorem lineChange_zero (u : G.State) (j : G.Cell) : lineChange 0 u j = 0 := by
  simp [lineChange, fluctuationPlus, fluctuationMinus]

/-- Unsplit Euler at the common scale `Δt / Δx`. All changes use `u`. -/
def euler (a : Velocity) (scale : ℝ) (u : State G) : State G := fun x y z =>
  u x y z - scale * (lineChange (a .x) (line .x u y z) x +
    lineChange (a .y) (line .y u x z) y + lineChange (a .z) (line .z u x y) z)

def ssprk2 (a : Velocity) (scale : ℝ) (u : State G) : State G := fun x y z =>
  (1 / 2) * u x y z + (1 / 2) * euler a scale (euler a scale u) x y z

def advance (a : Velocity) (scales : List ℝ) (u : State G) : State G :=
  scales.foldl (fun v scale => ssprk2 a scale v) u

def speedSum (a : Velocity) : ℝ := |a .x| + |a .y| + |a .z|

/-- Each active line takes the normalized scale `speedSum a * scale`. -/
def direction (a : ℝ) : ℝ := if 0 ≤ a then 1 else -1

def weight (a : Velocity) (axis : Axis) : ℝ := |a axis| / speedSum a

theorem speedSum_eq_zero_iff (a : Velocity) : speedSum a = 0 ↔ ∀ axis, a axis = 0 := by
  constructor
  · intro h axis
    unfold speedSum at h
    have hx := abs_nonneg (a .x)
    have hy := abs_nonneg (a .y)
    have hz := abs_nonneg (a .z)
    cases axis <;> apply abs_eq_zero.mp <;> linarith
  · intro h
    simp [speedSum, h]

theorem weights_form_convex_combination (a : Velocity) (hs : 0 < speedSum a) :
    (∀ axis, 0 ≤ weight a axis) ∧ weight a .x + weight a .y + weight a .z = 1 := by
  constructor
  · intro axis
    exact div_nonneg (abs_nonneg _) hs.le
  · simp only [weight, ← add_div]
    exact div_self (ne_of_gt hs)

private theorem abs_direction (a : ℝ) : |direction a| = 1 := by
  by_cases h : 0 ≤ a <;> simp [direction, h]

theorem line_courant_eq (a : Velocity) (axis : Axis) (scale : ℝ) :
    SignedUpwind.courant (direction (a axis)) (speedSum a * scale) 1 = speedSum a * scale := by
  simp [SignedUpwind.courant, abs_direction]

/-- A zero-speed axis has no contribution to the weighted representation. -/
def weightedLine (a : Velocity) (axis : Axis) (scale : ℝ) (u : G.State) (j : G.Cell) : ℝ :=
  if a axis = 0 then 0
  else weight a axis * Minmod.update (direction (a axis)) (speedSum a * scale) 1 u j

theorem weightedLine_eq_zero {G : PeriodicGrid} (a : Velocity) (axis : Axis) (scale : ℝ)
    (u : G.State) (j : G.Cell) (ha : a axis = 0) :
    weight a axis = 0 ∧ weightedLine a axis scale u j = 0 := by
  simp [weight, weightedLine, ha]

private theorem lineChange_direction (a : ℝ) (u : G.State) (j : G.Cell) :
    |a| * lineChange (direction a) u j = lineChange a u j := by
  simp only [lineChange_eq_fluxDifference]
  by_cases ha : 0 ≤ a
  · simp [direction, ha, Minmod.numericalFlux_of_nonnegativeVelocity, abs_of_nonneg]
    ring
  · have h := lt_of_not_ge ha
    simp [direction, ha, Minmod.numericalFlux_of_negativeVelocity, h, abs_of_neg]
    ring

private theorem weightedLine_eq (a : Velocity) (axis : Axis) (scale : ℝ)
    (u : G.State) (j : G.Cell) (hs : 0 < speedSum a) :
    weightedLine a axis scale u j = weight a axis * u j - scale * lineChange (a axis) u j := by
  by_cases ha : a axis = 0
  · simp [weightedLine, weight, ha, lineChange_zero]
  · rw [weightedLine, if_neg ha, lineUpdate_eq, ← lineChange_direction (a axis) u j]
    unfold weight
    field_simp [ne_of_gt hs]

theorem euler_eq_weighted_lines {G : PeriodicGrid} (a : Velocity) (scale : ℝ) (u : State G)
    (x y z : G.Cell) (hs : 0 < speedSum a) :
    euler a scale u x y z =
      weightedLine a .x scale (line .x u y z) x +
      weightedLine a .y scale (line .y u x z) y +
      weightedLine a .z scale (line .z u x y) z := by
  have hweights := (weights_form_convex_combination a hs).2
  simp only [weightedLine_eq _ _ _ _ _ hs, euler, line]
  linarith [congrArg (· * u x y z) hweights]

theorem euler_zero {G : PeriodicGrid} (a : Velocity) (scale : ℝ) (u : State G) (hs : speedSum a = 0) :
    euler a scale u = u := by
  have h := (speedSum_eq_zero_iff a).mp hs
  funext x y z
  simp [euler, h, lineChange_zero]

theorem ssprk2_zero {G : PeriodicGrid} (a : Velocity) (scale : ℝ) (u : State G) (hs : speedSum a = 0) :
    ssprk2 a scale u = u := by
  funext x y z
  simp only [ssprk2, euler_zero a _ _ hs]
  ring

theorem advance_zero {G : PeriodicGrid} (a : Velocity) (scales : List ℝ) (u : State G) (hs : speedSum a = 0) :
    advance a scales u = u := by
  induction scales with
  | nil => rfl
  | cons scale rest ih =>
    change advance a rest (ssprk2 a scale u) = u
    rwa [ssprk2_zero a scale u hs]

private theorem mix_inRange {lo hi p q r x y z : ℝ}
    (hp : 0 ≤ p) (hq : 0 ≤ q) (hr : 0 ≤ r) (hs : p + q + r = 1)
    (hx : lo ≤ x ∧ x ≤ hi) (hy : lo ≤ y ∧ y ≤ hi) (hz : lo ≤ z ∧ z ≤ hi) :
    lo ≤ p * x + q * y + r * z ∧ p * x + q * y + r * z ≤ hi := by
  constructor
  · linarith [mul_le_mul_of_nonneg_left hx.1 hp, mul_le_mul_of_nonneg_left hy.1 hq,
      mul_le_mul_of_nonneg_left hz.1 hr, congrArg (lo * ·) hs]
  · linarith [mul_le_mul_of_nonneg_left hx.2 hp, mul_le_mul_of_nonneg_left hy.2 hq,
      mul_le_mul_of_nonneg_left hz.2 hr, congrArg (hi * ·) hs]

private theorem line_inRange (a scale lo hi : ℝ) (u : G.State) (j : G.Cell)
    (hcfl : Minmod.CFL a scale 1) (hu : ∀ i, lo ≤ u i ∧ u i ≤ hi) :
    lo ≤ Minmod.update a scale 1 u j ∧ Minmod.update a scale 1 u j ≤ hi := by
  let q := Minmod.coefficients (G := G) a scale 1
  have hq : Harten.Admissible q := Minmod.coefficients_admissible a scale 1 hcfl
  have hrow : q.C u j + q.D u (j - 1) ≤ 1 := by
    by_cases ha : 0 ≤ a
    · have hC : ∀ i, q.C u i = 0 := fun i => (Minmod.coefficients_of_nonnegativeVelocity a scale 1 ha u i).1
      simpa only [hC, zero_add] using hq.sum_le_one u (j - 1)
    · have hD : ∀ i, q.D u i = 0 := fun i => (Minmod.coefficients_of_negativeVelocity a scale 1 (lt_of_not_ge ha) u i).2
      simpa only [hD, add_zero] using hq.sum_le_one u j
  have heval : Minmod.update a scale 1 u j =
      (1 - q.C u j - q.D u (j - 1)) * u j + q.C u j * u (j + 1) + q.D u (j - 1) * u (j - 1) := by
    rw [Minmod.coefficients_realize a scale 1 hcfl.1 u j]
    simp only [Harten.Coefficients.incrementalUpdate, PeriodicGrid.forwardDifference, sub_add_cancel, q]
    ring
  rw [heval]
  exact mix_inRange (by linarith) (hq.C_nonnegative u j) (hq.D_nonnegative u (j - 1)) (by ring)
    (hu j) (hu (j + 1)) (hu (j - 1))

private theorem weightedLine_bounds (a : Velocity) (axis : Axis) (scale lo hi : ℝ)
    (u : G.State) (j : G.Cell) (hs : 0 < speedSum a) (hscale : 0 ≤ scale)
    (hcfl : speedSum a * scale ≤ 1 / 3) (hu : ∀ i, lo ≤ u i ∧ u i ≤ hi) :
    weight a axis * lo ≤ weightedLine a axis scale u j ∧
      weightedLine a axis scale u j ≤ weight a axis * hi := by
  unfold weightedLine
  by_cases hz : a axis = 0
  · simp [hz, weight]
  · rw [if_neg hz]
    have hline : Minmod.CFL (direction (a axis)) (speedSum a * scale) 1 := by
      refine ⟨⟨mul_nonneg hs.le hscale, by norm_num⟩, ?_⟩
      rw [line_courant_eq]
      linarith
    have h := line_inRange (direction (a axis)) (speedSum a * scale) lo hi u j hline hu
    have hw := (weights_form_convex_combination a hs).1 axis
    exact ⟨mul_le_mul_of_nonneg_left h.1 hw, mul_le_mul_of_nonneg_left h.2 hw⟩

theorem euler_inRange {G : PeriodicGrid} (a : Velocity) {scale lo hi : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : speedSum a * scale ≤ 1 / 3) (hu : inRange lo hi u) :
    inRange lo hi (euler a scale u) := by
  by_cases hzero : speedSum a = 0
  · rwa [euler_zero a scale u hzero]
  have hs : 0 < speedSum a :=
    lt_of_le_of_ne (by unfold speedSum; positivity) (Ne.symm hzero)
  intro x y z
  rw [euler_eq_weighted_lines a scale u x y z hs]
  have hx := weightedLine_bounds a .x scale lo hi (line .x u y z) x hs hscale hcfl (fun i => hu i y z)
  have hy := weightedLine_bounds a .y scale lo hi (line .y u x z) y hs hscale hcfl (fun i => hu x i z)
  have hz := weightedLine_bounds a .z scale lo hi (line .z u x y) z hs hscale hcfl (fun i => hu x y i)
  have hweights := (weights_form_convex_combination a hs).2
  constructor
  · linarith [hx.1, hy.1, hz.1, congrArg (· * lo) hweights]
  · linarith [hx.2, hy.2, hz.2, congrArg (· * hi) hweights]

theorem ssprk2_inRange {G : PeriodicGrid} (a : Velocity) {scale lo hi : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : speedSum a * scale ≤ 1 / 3) (hu : inRange lo hi u) :
    inRange lo hi (ssprk2 a scale u) := by
  have hnext := euler_inRange a hscale hcfl (euler_inRange a hscale hcfl hu)
  intro x y z
  unfold ssprk2
  constructor <;> linarith [(hu x y z).1, (hu x y z).2, (hnext x y z).1, (hnext x y z).2]

theorem advance_inRange {G : PeriodicGrid} (a : Velocity) {lo hi : ℝ} {u : State G} (scales : List ℝ)
    (hscales : ∀ scale ∈ scales, 0 ≤ scale ∧ speedSum a * scale ≤ 1 / 3) (hu : inRange lo hi u) :
    inRange lo hi (advance a scales u) := by
  induction scales generalizing u with
  | nil => exact hu
  | cons scale rest ih =>
    have h := hscales scale List.mem_cons_self
    exact ih (fun s hs => hscales s (List.mem_cons_of_mem _ hs)) (ssprk2_inRange a h.1 h.2 hu)

theorem advance_inRange_of_physical_steps {G : PeriodicGrid} (a : Velocity) {dx lo hi : ℝ}
    {u : State G} (steps : List ℝ) (hdx : 0 < dx)
    (hsteps : ∀ dt ∈ steps, 0 ≤ dt ∧ speedSum a * dt / dx ≤ 1 / 3)
    (hu : inRange lo hi u) :
    inRange lo hi (advance a (steps.map (· / dx)) u) := by
  apply advance_inRange a _ _ hu
  intro scale hscale
  obtain ⟨dt, hdt, rfl⟩ := List.mem_map.mp hscale
  exact ⟨div_nonneg (hsteps dt hdt).1 hdx.le, by simpa only [mul_div_assoc] using (hsteps dt hdt).2⟩

private theorem sum_lineChange (a : ℝ) (u : G.State) : (∑ j, lineChange a u j) = 0 := by
  have hshift : (∑ j, Minmod.numericalFlux a u (j - 1)) = ∑ j, Minmod.numericalFlux a u j := by
    simpa only [sub_eq_add_neg] using
      PeriodicGrid.sum_cyclicShift (Minmod.numericalFlux a u) (-1 : G.Cell)
  simp only [lineChange_eq_fluxDifference, Finset.sum_sub_distrib, hshift, sub_self]

private theorem sum_change_x (a : ℝ) (u : State G) :
    (∑ z, ∑ y, ∑ x, lineChange a (line .x u y z) x) = 0 := by
  simp only [sum_lineChange, Finset.sum_const_zero]

private theorem sum_change_y (a : ℝ) (u : State G) :
    (∑ z, ∑ y, ∑ x, lineChange a (line .y u x z) y) = 0 := by
  apply Finset.sum_eq_zero
  intro z _
  rw [Finset.sum_comm]
  simp only [sum_lineChange, Finset.sum_const_zero]

private theorem sum_change_z (a : ℝ) (u : State G) :
    (∑ z, ∑ y, ∑ x, lineChange a (line .z u x y) z) = 0 := by
  rw [Finset.sum_comm]
  apply Finset.sum_eq_zero
  intro y _
  rw [Finset.sum_comm]
  simp only [sum_lineChange, Finset.sum_const_zero]

theorem euler_periodic_sum {G : PeriodicGrid} (a : Velocity) (scale : ℝ) (u : State G) :
    (∑ z, ∑ y, ∑ x, euler a scale u x y z) = ∑ z, ∑ y, ∑ x, u x y z := by
  simp only [euler, Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
    sum_change_x, sum_change_y, sum_change_z, add_zero, mul_zero, sub_zero]

theorem ssprk2_periodic_sum {G : PeriodicGrid} (a : Velocity) (scale : ℝ) (u : State G) :
    (∑ z, ∑ y, ∑ x, ssprk2 a scale u x y z) = ∑ z, ∑ y, ∑ x, u x y z := by
  simp only [ssprk2, Finset.sum_add_distrib, ← Finset.mul_sum, euler_periodic_sum]
  ring

theorem advance_periodic_mass {G : PeriodicGrid} (a : Velocity) (dx : ℝ) (scales : List ℝ) (u : State G) :
    mass dx (advance a scales u) = mass dx u := by
  induction scales generalizing u with
  | nil => rfl
  | cons scale rest ih =>
    change mass dx (advance a rest (ssprk2 a scale u)) = mass dx u
    rw [ih]
    simp only [mass, ssprk2_periodic_sum]

end
end CourantKernel.AdvectionCube
