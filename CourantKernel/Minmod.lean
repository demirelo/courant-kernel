import CourantKernel.Harten

/-!
# Minmod scheme — TVD, mass preservation, and an exact boundary family

This module certifies TVD for the frozen conservative minmod scheme under the CFL condition
`3 * |a| * Δt / Δx ≤ 2` (`Minmod.CFL`), periodic mass preservation with no CFL upper bound,
and an exact boundary family showing the bound is tight.

The TVD certificate is realized through `CourantKernel/Harten.lean`'s incremental-coefficient
interface, which builds on `CourantKernel/Grid.lean`.
-/

namespace CourantKernel

noncomputable section

namespace Minmod

abbrev sourceMinmod := Lanyon.LinearAdvection1D.minmod

/-- Published minmod slope on the frozen periodic stencil. -/
def slope {G : PeriodicGrid}
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) : ℝ :=
  sourceMinmod (u j - u (j - 1)) (u (j + 1) - u j)

/-- Published left reconstruction applied to one periodic cell. -/
def leftReconstruction {G : PeriodicGrid}
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) : ℝ :=
  Lanyon.LinearAdvection1D.leftReconstruction (u (j - 1)) (u j) (u (j + 1))

/-- Published right reconstruction applied to one periodic cell. -/
def rightReconstruction {G : PeriodicGrid}
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) : ℝ :=
  Lanyon.LinearAdvection1D.rightReconstruction (u (j - 1)) (u j) (u (j + 1))

/-- State immediately to the left of interface `j + 1/2`. -/
def leftInterfaceState {G : PeriodicGrid}
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) : ℝ :=
  rightReconstruction u j

/-- State immediately to the right of interface `j + 1/2`. -/
def rightInterfaceState {G : PeriodicGrid}
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) : ℝ :=
  leftReconstruction u (j + 1)

/-- Project-selected signed-upwind flux applied to the published reconstructions. -/
def numericalFlux {G : PeriodicGrid}
    (a : ℝ) (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) : ℝ :=
  SignedUpwind.numericalFlux a (leftInterfaceState u j) (rightInterfaceState u j)

/-- Frozen conservative minmod spatial operator. -/
def spatialOperator {G : PeriodicGrid} (a dx : ℝ) : GridOperator G :=
  fun u j => -(numericalFlux a u j - numericalFlux a u (j - 1)) / dx

/-- Frozen forward-Euler minmod update. -/
def update {G : PeriodicGrid} (a dt dx : ℝ) : GridOperator G :=
  fun u j => u j + dt * spatialOperator a dx u j

/-- Derived sufficient CFL condition for the frozen forward-Euler update. -/
def CFL (a dt dx : ℝ) : Prop :=
  SignedUpwind.StepAdmissible dt dx ∧ 3 * SignedUpwind.courant a dt dx ≤ 2

/-- Safe normalized jump between the two slopes adjacent to one interface. -/
def slopeJumpRatio {G : PeriodicGrid}
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) : ℝ :=
  if PeriodicGrid.forwardDifference u j = 0 then 0
  else
    (slope u (j + 1) - slope u j) /
      (2 * PeriodicGrid.forwardDifference u j)

/-- Positive-velocity interface factor. -/
def positiveFactor {G : PeriodicGrid}
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) : ℝ :=
  1 + slopeJumpRatio u j

/-- Negative-velocity interface factor. -/
def negativeFactor {G : PeriodicGrid}
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) : ℝ :=
  1 - slopeJumpRatio u j

/-- State-dependent Harten coefficients for the frozen minmod update. -/
def coefficients {G : PeriodicGrid}
    (a dt dx : ℝ) : Harten.Coefficients G where
  C := fun u j =>
    if 0 ≤ a then 0 else SignedUpwind.courant a dt dx * negativeFactor u j
  D := fun u j =>
    if 0 ≤ a then SignedUpwind.courant a dt dx * positiveFactor u j else 0

theorem leftReconstruction_eq_slope
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    leftReconstruction u j = u j - ((1 : ℝ) / 2) * slope u j := by
  rfl

theorem rightReconstruction_eq_slope
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    rightReconstruction u j = u j + ((1 : ℝ) / 2) * slope u j := by
  rfl

theorem interfaceStates_eq_slope
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    leftInterfaceState u j = u j + ((1 : ℝ) / 2) * slope u j ∧
      rightInterfaceState u j =
        u (j + 1) - ((1 : ℝ) / 2) * slope u (j + 1) := by
  constructor
  · exact rightReconstruction_eq_slope u j
  · exact leftReconstruction_eq_slope u (j + 1)

theorem numericalFlux_of_nonnegativeVelocity
    {G : PeriodicGrid} (a : ℝ) (ha : 0 ≤ a)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    numericalFlux a u j = a * rightReconstruction u j := by
  simp [numericalFlux, SignedUpwind.numericalFlux, leftInterfaceState, ha]

theorem numericalFlux_of_negativeVelocity
    {G : PeriodicGrid} (a : ℝ) (ha : a < 0)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    numericalFlux a u j = a * leftReconstruction u (j + 1) := by
  simp [numericalFlux, SignedUpwind.numericalFlux, rightInterfaceState,
    not_le.mpr ha]

theorem update_of_nonnegativeVelocity
    {G : PeriodicGrid} (a dt dx : ℝ)
    (ha : 0 ≤ a) (hstep : SignedUpwind.StepAdmissible dt dx)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    update a dt dx u j =
      u j - SignedUpwind.courant a dt dx *
        (rightReconstruction u j - rightReconstruction u (j - 1)) := by
  rw [update, spatialOperator,
    numericalFlux_of_nonnegativeVelocity a ha u j,
    numericalFlux_of_nonnegativeVelocity a ha u (j - 1)]
  simp only [SignedUpwind.courant, abs_of_nonneg ha]
  field_simp [ne_of_gt hstep.2]
  ring

theorem update_of_negativeVelocity
    {G : PeriodicGrid} (a dt dx : ℝ)
    (ha : a < 0) (hstep : SignedUpwind.StepAdmissible dt dx)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    update a dt dx u j =
      u j + SignedUpwind.courant a dt dx *
        (leftReconstruction u (j + 1) - leftReconstruction u j) := by
  rw [update, spatialOperator,
    numericalFlux_of_negativeVelocity a ha u j,
    numericalFlux_of_negativeVelocity a ha u (j - 1)]
  simp only [SignedUpwind.courant, abs_of_neg ha]
  field_simp [ne_of_gt hstep.2]
  ring_nf

set_option linter.unusedVariables false in
theorem update_zeroVelocity
    {G : PeriodicGrid} (dt dx : ℝ)
    (hstep : SignedUpwind.StepAdmissible dt dx) :
    update (G := G) 0 dt dx = id := by
  funext u
  funext j
  simp [update, spatialOperator, numericalFlux, SignedUpwind.numericalFlux,
    leftInterfaceState]

set_option linter.unusedVariables false in
theorem update_zeroTime
    {G : PeriodicGrid} (a dx : ℝ) (hdx : 0 < dx) :
    update (G := G) a 0 dx = id := by
  funext u
  funext j
  simp [update]

set_option linter.unusedVariables false in
theorem update_constant
    {G : PeriodicGrid} (a dt dx c : ℝ)
    (hstep : SignedUpwind.StepAdmissible dt dx) :
    update a dt dx (fun _ : PeriodicGrid.Cell G => c) =
      fun _ : PeriodicGrid.Cell G => c := by
  funext j
  simp [update, spatialOperator, numericalFlux, SignedUpwind.numericalFlux,
    leftInterfaceState, rightInterfaceState, leftReconstruction,
    rightReconstruction, Lanyon.LinearAdvection1D.leftReconstruction,
    Lanyon.LinearAdvection1D.rightReconstruction,
    Lanyon.LinearAdvection1D.minmod]

/-- Conservation follows from the periodic flux-difference form; no CFL upper bound is needed. -/
theorem update_massPreserving
    {G : PeriodicGrid} (a dt dx : ℝ)
    (_hstep : SignedUpwind.StepAdmissible dt dx) :
    GridOperator.MassPreserving (update (G := G) a dt dx) := by
  intro u
  simp only [GridOperator.mass]
  calc
    ∑ j, update a dt dx u j =
        ∑ j, (u j - dt / dx * (numericalFlux a u j - numericalFlux a u (j - 1))) := by
      apply Finset.sum_congr rfl
      intro j _
      rw [update, spatialOperator]
      ring
    _ = ∑ j, u j - dt / dx * (∑ j, numericalFlux a u j -
        ∑ j, numericalFlux a u (j - 1)) := by
      rw [Finset.sum_sub_distrib, ← Finset.mul_sum, Finset.sum_sub_distrib]
    _ = ∑ j, u j := by
      have hshift : (∑ j, numericalFlux a u (j - 1)) = ∑ j, numericalFlux a u j := by
        simpa [sub_eq_add_neg] using
          PeriodicGrid.sum_cyclicShift (fun j => numericalFlux a u j)
            (-1 : PeriodicGrid.Cell G)
      rw [hshift]
      ring

theorem sourceMinmod_eq_zero_of_product_nonpositive
    (x y : ℝ) (hxy : x * y ≤ 0) :
    sourceMinmod x y = 0 := by
  change max 0 (min x y) + min 0 (max x y) = 0
  by_cases hx : x ≤ 0
  · by_cases hy : y ≤ 0
    · have hnonnegative : 0 ≤ x * y := mul_nonneg_of_nonpos_of_nonpos hx hy
      have hzero : x * y = 0 := le_antisymm hxy hnonnegative
      rcases mul_eq_zero.mp hzero with hxzero | hyzero
      · subst x
        simp
      · subst y
        simp
    · have hy' : 0 < y := lt_of_not_ge hy
      rw [show min x y = x by exact min_eq_left (by linarith),
        show max x y = y by exact max_eq_right (by linarith)]
      simp [hx, le_of_lt hy']
  · have hx' : 0 < x := lt_of_not_ge hx
    by_cases hy : y ≤ 0
    · rw [show min x y = y by exact min_eq_right (by linarith),
        show max x y = x by exact max_eq_left (by linarith)]
      simp [hy, le_of_lt hx']
    · have hy' : 0 < y := lt_of_not_ge hy
      have hnonnegative : 0 ≤ x * y :=
        mul_nonneg (le_of_lt hx') (le_of_lt hy')
      have hzero : x * y = 0 := le_antisymm hxy hnonnegative
      rcases mul_eq_zero.mp hzero with hxzero | hyzero
      · exact (ne_of_gt hx' hxzero).elim
      · exact (ne_of_gt hy' hyzero).elim

theorem sourceMinmod_between_zero_left (x y : ℝ) :
    min 0 x ≤ sourceMinmod x y ∧ sourceMinmod x y ≤ max 0 x := by
  by_cases hx : 0 ≤ x
  · by_cases hy : 0 ≤ y
    · have hmin : 0 ≤ min x y := le_min hx hy
      have hmax : 0 ≤ max x y := le_trans hx (le_max_left x y)
      rw [show sourceMinmod x y = min x y by
        simp [sourceMinmod, Lanyon.LinearAdvection1D.minmod,
          max_eq_right hmin, min_eq_left hmax]]
      simp [hx, hmin]
    · have hy' : y < 0 := lt_of_not_ge hy
      rw [sourceMinmod_eq_zero_of_product_nonpositive x y
        (mul_nonpos_of_nonneg_of_nonpos hx (le_of_lt hy'))]
      simp [hx]
  · have hx' : x < 0 := lt_of_not_ge hx
    by_cases hy : y ≤ 0
    · have hmin : min x y ≤ 0 := le_trans (min_le_left x y) (le_of_lt hx')
      have hmax : max x y ≤ 0 := max_le (le_of_lt hx') hy
      rw [show sourceMinmod x y = max x y by
        simp [sourceMinmod, Lanyon.LinearAdvection1D.minmod,
          max_eq_left hmin, min_eq_right hmax]]
      simp [le_of_lt hx', hmax]
    · have hy' : 0 < y := lt_of_not_ge hy
      rw [sourceMinmod_eq_zero_of_product_nonpositive x y
        (mul_nonpos_of_nonpos_of_nonneg (le_of_lt hx') (le_of_lt hy'))]
      simp [le_of_lt hx']

theorem sourceMinmod_between_zero_right (x y : ℝ) :
    min 0 y ≤ sourceMinmod x y ∧ sourceMinmod x y ≤ max 0 y := by
  simpa [sourceMinmod, Lanyon.LinearAdvection1D.minmod, min_comm, max_comm] using
    sourceMinmod_between_zero_left y x

theorem sourceMinmod_signAgreement (x y : ℝ) :
    0 ≤ sourceMinmod x y * x ∧ 0 ≤ sourceMinmod x y * y := by
  constructor
  · rcases le_total 0 x with hx | hx
    · have hm : 0 ≤ sourceMinmod x y := by
        simpa [min_eq_left hx] using (sourceMinmod_between_zero_left x y).1
      exact mul_nonneg hm hx
    · have hm : sourceMinmod x y ≤ 0 := by
        simpa [max_eq_left hx] using (sourceMinmod_between_zero_left x y).2
      exact mul_nonneg_of_nonpos_of_nonpos hm hx
  · rcases le_total 0 y with hy | hy
    · have hm : 0 ≤ sourceMinmod x y := by
        simpa [min_eq_left hy] using (sourceMinmod_between_zero_right x y).1
      exact mul_nonneg hm hy
    · have hm : sourceMinmod x y ≤ 0 := by
        simpa [max_eq_left hy] using (sourceMinmod_between_zero_right x y).2
      exact mul_nonneg_of_nonpos_of_nonpos hm hy

theorem slope_between_leftDifference
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    min 0 (u j - u (j - 1)) ≤ slope u j ∧
      slope u j ≤ max 0 (u j - u (j - 1)) := by
  exact sourceMinmod_between_zero_left _ _

theorem slope_between_rightDifference
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    min 0 (PeriodicGrid.forwardDifference u j) ≤ slope u j ∧
      slope u j ≤ max 0 (PeriodicGrid.forwardDifference u j) := by
  exact sourceMinmod_between_zero_right _ _

theorem slope_signAgreement
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    0 ≤ slope u j * (u j - u (j - 1)) ∧
      0 ≤ slope u j * PeriodicGrid.forwardDifference u j := by
  exact sourceMinmod_signAgreement _ _

theorem slope_zero_of_localExtremum
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G)
    (hext : (u j - u (j - 1)) * PeriodicGrid.forwardDifference u j ≤ 0) :
    slope u j = 0 := by
  exact sourceMinmod_eq_zero_of_product_nonpositive _ _ hext

theorem adjacentSlopes_zero_of_forwardDifference_zero
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G)
    (hzero : PeriodicGrid.forwardDifference u j = 0) :
    slope u j = 0 ∧ slope u (j + 1) = 0 := by
  constructor
  · apply slope_zero_of_localExtremum
    simp [hzero]
  · apply slope_zero_of_localExtremum
    have hleft : u (j + 1) - u j = 0 := by
      simpa [PeriodicGrid.forwardDifference] using hzero
    simp [hleft]

theorem slopeJumpRatio_zero_of_forwardDifference_zero
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G)
    (hzero : PeriodicGrid.forwardDifference u j = 0) :
    slopeJumpRatio u j = 0 := by
  simp [slopeJumpRatio, hzero]

theorem slopeJumpRatio_mul_forwardDifference
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    slopeJumpRatio u j * PeriodicGrid.forwardDifference u j =
      (slope u (j + 1) - slope u j) / 2 := by
  by_cases hzero : PeriodicGrid.forwardDifference u j = 0
  · rw [hzero, slopeJumpRatio_zero_of_forwardDifference_zero u j hzero]
    obtain ⟨hleft, hright⟩ :=
      adjacentSlopes_zero_of_forwardDifference_zero u j hzero
    simp [hleft, hright]
  · rw [slopeJumpRatio]
    simp only [hzero, ↓reduceIte]
    field_simp

theorem slopeJumpRatio_bounds
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    -((1 : ℝ) / 2) ≤ slopeJumpRatio u j ∧
      slopeJumpRatio u j ≤ (1 : ℝ) / 2 := by
  by_cases hzero : PeriodicGrid.forwardDifference u j = 0
  · simp [slopeJumpRatio_zero_of_forwardDifference_zero u j hzero]
  · have hslope := slope_between_rightDifference u j
    have hnext :
        min 0 (PeriodicGrid.forwardDifference u j) ≤ slope u (j + 1) ∧
          slope u (j + 1) ≤ max 0 (PeriodicGrid.forwardDifference u j) := by
      simpa [PeriodicGrid.forwardDifference] using
        slope_between_leftDifference u (j + 1)
    rw [slopeJumpRatio, if_neg hzero]
    rcases lt_or_gt_of_ne hzero with hneg | hpos
    · have hslopeLower : PeriodicGrid.forwardDifference u j ≤ slope u j := by
        simpa [min_eq_right (le_of_lt hneg)] using hslope.1
      have hslopeUpper : slope u j ≤ 0 := by
        simpa [max_eq_left (le_of_lt hneg)] using hslope.2
      have hnextLower : PeriodicGrid.forwardDifference u j ≤ slope u (j + 1) := by
        simpa [min_eq_right (le_of_lt hneg)] using hnext.1
      have hnextUpper : slope u (j + 1) ≤ 0 := by
        simpa [max_eq_left (le_of_lt hneg)] using hnext.2
      have hden : 2 * PeriodicGrid.forwardDifference u j < 0 := by linarith
      constructor
      · apply (le_div_iff_of_neg hden).2
        linarith
      · apply (div_le_iff_of_neg hden).2
        linarith
    · have hslopeLower : 0 ≤ slope u j := by
        simpa [min_eq_left (le_of_lt hpos)] using hslope.1
      have hslopeUpper : slope u j ≤ PeriodicGrid.forwardDifference u j := by
        simpa [max_eq_right (le_of_lt hpos)] using hslope.2
      have hnextLower : 0 ≤ slope u (j + 1) := by
        simpa [min_eq_left (le_of_lt hpos)] using hnext.1
      have hnextUpper : slope u (j + 1) ≤ PeriodicGrid.forwardDifference u j := by
        simpa [max_eq_right (le_of_lt hpos)] using hnext.2
      have hden : 0 < 2 * PeriodicGrid.forwardDifference u j := by linarith
      constructor
      · apply (le_div_iff₀ hden).2
        linarith
      · apply (div_le_iff₀ hden).2
        linarith

theorem factor_bounds
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    (1 : ℝ) / 2 ≤ positiveFactor u j ∧ positiveFactor u j ≤ (3 : ℝ) / 2 ∧
      (1 : ℝ) / 2 ≤ negativeFactor u j ∧ negativeFactor u j ≤ (3 : ℝ) / 2 := by
  rcases slopeJumpRatio_bounds u j with ⟨hlower, hupper⟩
  simp only [positiveFactor, negativeFactor]
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem factor_mul_forwardDifference
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    positiveFactor u j * PeriodicGrid.forwardDifference u j =
        PeriodicGrid.forwardDifference u j +
          (slope u (j + 1) - slope u j) / 2 ∧
      negativeFactor u j * PeriodicGrid.forwardDifference u j =
        PeriodicGrid.forwardDifference u j -
          (slope u (j + 1) - slope u j) / 2 := by
  rw [positiveFactor, negativeFactor]
  rw [add_mul, sub_mul, slopeJumpRatio_mul_forwardDifference]
  constructor <;> ring

theorem cfl_courant_le_twoThirds
    (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    SignedUpwind.courant a dt dx ≤ (2 : ℝ) / 3 := by
  rcases hCFL with ⟨_, hbound⟩
  linarith

theorem coefficients_of_nonnegativeVelocity
    {G : PeriodicGrid} (a dt dx : ℝ) (ha : 0 ≤ a) :
    ∀ u j,
      (coefficients (G := G) a dt dx).C u j = 0 ∧
        (coefficients (G := G) a dt dx).D u j =
          SignedUpwind.courant a dt dx * positiveFactor u j := by
  intro u j
  simp [coefficients, ha]

theorem coefficients_of_negativeVelocity
    {G : PeriodicGrid} (a dt dx : ℝ) (ha : a < 0) :
    ∀ u j,
      (coefficients (G := G) a dt dx).C u j =
          SignedUpwind.courant a dt dx * negativeFactor u j ∧
        (coefficients (G := G) a dt dx).D u j = 0 := by
  intro u j
  simp [coefficients, not_le.mpr ha]

theorem coefficients_zeroVelocity
    {G : PeriodicGrid} (dt dx : ℝ) :
    ∀ u j,
      (coefficients (G := G) 0 dt dx).C u j = 0 ∧
        (coefficients (G := G) 0 dt dx).D u j = 0 := by
  intro u j
  simp [coefficients, SignedUpwind.courant]

theorem coefficients_realize
    {G : PeriodicGrid} (a dt dx : ℝ)
    (hstep : SignedUpwind.StepAdmissible dt dx) :
    Harten.Realizes (update (G := G) a dt dx) (coefficients a dt dx) := by
  intro u j
  by_cases ha : 0 ≤ a
  · rw [update_of_nonnegativeVelocity a dt dx ha hstep u j]
    simp only [coefficients, Harten.Coefficients.incrementalUpdate, ha, if_true,
      zero_mul]
    have hfactor := (factor_mul_forwardDifference u (j - 1)).1
    simp only [sub_add_cancel] at hfactor
    have hreconstruction :
        rightReconstruction u j - rightReconstruction u (j - 1) =
          positiveFactor u (j - 1) *
            PeriodicGrid.forwardDifference u (j - 1) := by
      rw [rightReconstruction_eq_slope u j,
        rightReconstruction_eq_slope u (j - 1), hfactor]
      simp only [PeriodicGrid.forwardDifference]
      ring_nf
    rw [hreconstruction]
    ring
  · have ha' : a < 0 := lt_of_not_ge ha
    rw [update_of_negativeVelocity a dt dx ha' hstep u j]
    simp only [coefficients, Harten.Coefficients.incrementalUpdate, ha, if_false,
      zero_mul, sub_zero]
    have hreconstruction :
        leftReconstruction u (j + 1) - leftReconstruction u j =
          negativeFactor u j * PeriodicGrid.forwardDifference u j := by
      rw [leftReconstruction_eq_slope u (j + 1),
        leftReconstruction_eq_slope u j,
        (factor_mul_forwardDifference u j).2]
      simp only [PeriodicGrid.forwardDifference]
      ring
    rw [hreconstruction]
    ring

theorem coefficients_admissible
    {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    Harten.Admissible (coefficients (G := G) a dt dx) := by
  have hcourant : 0 ≤ SignedUpwind.courant a dt dx :=
    SignedUpwind.courant_nonnegative a dt dx hCFL.1
  have hcourantUpper := cfl_courant_le_twoThirds a dt dx hCFL
  constructor
  · intro u j
    by_cases ha : 0 ≤ a
    · simp [coefficients, ha]
    · have hfactor : 0 ≤ negativeFactor u j :=
        le_trans (by norm_num) (factor_bounds u j).2.2.1
      simpa [coefficients, ha] using mul_nonneg hcourant hfactor
  · intro u j
    by_cases ha : 0 ≤ a
    · have hfactor : 0 ≤ positiveFactor u j :=
        le_trans (by norm_num) (factor_bounds u j).1
      simpa [coefficients, ha] using mul_nonneg hcourant hfactor
    · simp [coefficients, ha]
  · intro u j
    by_cases ha : 0 ≤ a
    · have hfactorLower : 0 ≤ positiveFactor u j :=
        le_trans (by norm_num) (factor_bounds u j).1
      have hproduct := mul_le_mul hcourantUpper (factor_bounds u j).2.1
        hfactorLower (by norm_num : (0 : ℝ) ≤ 2 / 3)
      norm_num at hproduct
      simpa [coefficients, ha] using hproduct
    · have hfactorLower : 0 ≤ negativeFactor u j :=
        le_trans (by norm_num) (factor_bounds u j).2.2.1
      have hproduct := mul_le_mul hcourantUpper (factor_bounds u j).2.2.2
        hfactorLower (by norm_num : (0 : ℝ) ≤ 2 / 3)
      norm_num at hproduct
      simpa [coefficients, ha] using hproduct

def certificate {G : PeriodicGrid}
    (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    Harten.Certificate (update (G := G) a dt dx) := by
  exact
    { coefficients := coefficients a dt dx
      realizes := coefficients_realize a dt dx hCFL.1
      admissible := coefficients_admissible a dt dx hCFL }

theorem certificate_coefficients
    {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    (certificate (G := G) a dt dx hCFL).coefficients = coefficients a dt dx := by
  rfl

theorem update_tvd
    {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    Harten.TVD (update (G := G) a dt dx) := by
  exact (certificate (G := G) a dt dx hCFL).tvd

namespace Counterexample

def grid : PeriodicGrid := ⟨4, by norm_num⟩

def alternatingState : PeriodicGrid.State grid :=
  fun j => if j = 0 then 0 else if j = 1 then 1 else if j = 2 then 0 else -1

private theorem one_ne_zero : (1 : PeriodicGrid.Cell grid) ≠ 0 := by decide
private theorem two_ne_zero : (2 : PeriodicGrid.Cell grid) ≠ 0 := by decide
private theorem two_ne_one : (2 : PeriodicGrid.Cell grid) ≠ 1 := by decide
private theorem three_ne_zero : (3 : PeriodicGrid.Cell grid) ≠ 0 := by decide
private theorem three_ne_one : (3 : PeriodicGrid.Cell grid) ≠ 1 := by decide
private theorem three_ne_two : (3 : PeriodicGrid.Cell grid) ≠ 2 := by decide
private theorem negOne_ne_zero : (-1 : PeriodicGrid.Cell grid) ≠ 0 := by decide
private theorem negOne_ne_one : (-1 : PeriodicGrid.Cell grid) ≠ 1 := by decide
private theorem negOne_ne_two : (-1 : PeriodicGrid.Cell grid) ≠ 2 := by decide
private theorem negOne_eq_three : (-1 : PeriodicGrid.Cell grid) = 3 := by decide
private theorem negTwo_ne_zero : (-2 : PeriodicGrid.Cell grid) ≠ 0 := by decide
private theorem negTwo_ne_one : (-2 : PeriodicGrid.Cell grid) ≠ 1 := by decide
private theorem negTwo_eq_two : (-2 : PeriodicGrid.Cell grid) = 2 := by decide
private theorem four_eq_zero : (4 : PeriodicGrid.Cell grid) = 0 := by decide
private theorem four_ne_one : (4 : PeriodicGrid.Cell grid) ≠ 1 := by decide
private theorem four_ne_two : (4 : PeriodicGrid.Cell grid) ≠ 2 := by decide

private theorem univ_eq_four :
    (Finset.univ : Finset (PeriodicGrid.Cell grid)) = {0, 1, 2, 3} := by
  decide

private theorem rightReconstruction_zero :
    rightReconstruction alternatingState 0 = (1 : ℝ) / 2 := by
  norm_num [rightReconstruction, Lanyon.LinearAdvection1D.rightReconstruction,
    Lanyon.LinearAdvection1D.minmod, alternatingState, grid, one_ne_zero,
    negOne_ne_zero, negOne_ne_one, negOne_ne_two]

private theorem rightReconstruction_one :
    rightReconstruction alternatingState 1 = 1 := by
  norm_num [rightReconstruction, Lanyon.LinearAdvection1D.rightReconstruction,
    Lanyon.LinearAdvection1D.minmod, alternatingState, grid, one_ne_zero,
    two_ne_zero, two_ne_one]

private theorem rightReconstruction_two :
    rightReconstruction alternatingState 2 = -((1 : ℝ) / 2) := by
  norm_num [rightReconstruction, Lanyon.LinearAdvection1D.rightReconstruction,
    Lanyon.LinearAdvection1D.minmod, alternatingState, grid, one_ne_zero,
    two_ne_zero, two_ne_one, three_ne_zero, three_ne_one, three_ne_two]

private theorem rightReconstruction_three :
    rightReconstruction alternatingState 3 = -1 := by
  rw [rightReconstruction]
  change Lanyon.LinearAdvection1D.rightReconstruction
    (alternatingState 2) (alternatingState 3) (alternatingState 0) = -1
  norm_num [Lanyon.LinearAdvection1D.rightReconstruction,
    Lanyon.LinearAdvection1D.minmod, alternatingState, grid, two_ne_zero,
    two_ne_one, three_ne_zero, three_ne_one, three_ne_two]

private theorem rightReconstruction_negOne :
    rightReconstruction alternatingState (-1) = -1 := by
  simpa [negOne_eq_three] using rightReconstruction_three

theorem alternatingState_totalVariation :
    PeriodicGrid.totalVariation alternatingState = 4 := by
  unfold PeriodicGrid.totalVariation
  rw [univ_eq_four]
  rw [Finset.sum_insert (by decide :
      (0 : PeriodicGrid.Cell grid) ∉ ({1, 2, 3} : Finset (PeriodicGrid.Cell grid))),
    Finset.sum_insert (by decide :
      (1 : PeriodicGrid.Cell grid) ∉ ({2, 3} : Finset (PeriodicGrid.Cell grid))),
    Finset.sum_insert (by decide :
      (2 : PeriodicGrid.Cell grid) ∉ ({3} : Finset (PeriodicGrid.Cell grid))),
    Finset.sum_singleton]
  simp only [PeriodicGrid.forwardDifference,
    show (0 : PeriodicGrid.Cell grid) + 1 = 1 by decide,
    show (1 : PeriodicGrid.Cell grid) + 1 = 2 by decide,
    show (2 : PeriodicGrid.Cell grid) + 1 = 3 by decide,
    show (3 : PeriodicGrid.Cell grid) + 1 = 0 by decide]
  norm_num [alternatingState, grid, one_ne_zero,
    two_ne_zero, two_ne_one, three_ne_zero, three_ne_one, three_ne_two,
    negOne_ne_zero, negOne_ne_one, negOne_ne_two, negTwo_ne_zero,
    negTwo_ne_one, negTwo_eq_two, four_eq_zero, four_ne_one, four_ne_two]

theorem alternatingState_update_totalVariation
    (dt : ℝ) (hdt : 1 ≤ 2 * dt) :
    PeriodicGrid.totalVariation (update 1 dt 1 alternatingState) = 6 * dt := by
  let v : PeriodicGrid.State grid := update 1 dt 1 alternatingState
  have hstep : SignedUpwind.StepAdmissible dt 1 := by
    constructor <;> linarith
  have hv0 : v 0 = -(3 * dt / 2) := by
    rw [show v 0 = update 1 dt 1 alternatingState 0 by rfl,
      update_of_nonnegativeVelocity 1 dt 1 (by norm_num) hstep]
    simp only [show (0 : PeriodicGrid.Cell grid) - 1 = -1 by decide]
    rw [rightReconstruction_zero, rightReconstruction_negOne]
    norm_num [SignedUpwind.courant, alternatingState]
    ring
  have hv1 : v 1 = 1 - dt / 2 := by
    rw [show v 1 = update 1 dt 1 alternatingState 1 by rfl,
      update_of_nonnegativeVelocity 1 dt 1 (by norm_num) hstep]
    simp only [show (1 : PeriodicGrid.Cell grid) - 1 = 0 by decide]
    rw [rightReconstruction_one, rightReconstruction_zero]
    norm_num [SignedUpwind.courant, alternatingState, grid, one_ne_zero]
    ring
  have hv2 : v 2 = 3 * dt / 2 := by
    rw [show v 2 = update 1 dt 1 alternatingState 2 by rfl,
      update_of_nonnegativeVelocity 1 dt 1 (by norm_num) hstep]
    simp only [show (2 : PeriodicGrid.Cell grid) - 1 = 1 by decide]
    rw [rightReconstruction_two, rightReconstruction_one]
    norm_num [SignedUpwind.courant, alternatingState, grid, two_ne_zero, two_ne_one]
    ring
  have hv3 : v 3 = -1 + dt / 2 := by
    rw [show v 3 = update 1 dt 1 alternatingState 3 by rfl,
      update_of_nonnegativeVelocity 1 dt 1 (by norm_num) hstep]
    simp only [show (3 : PeriodicGrid.Cell grid) - 1 = 2 by decide]
    rw [rightReconstruction_three, rightReconstruction_two]
    norm_num [SignedUpwind.courant, alternatingState, grid, three_ne_zero,
      three_ne_one, three_ne_two]
    ring
  change PeriodicGrid.totalVariation v = 6 * dt
  unfold PeriodicGrid.totalVariation
  rw [univ_eq_four]
  rw [Finset.sum_insert (by decide :
      (0 : PeriodicGrid.Cell grid) ∉ ({1, 2, 3} : Finset (PeriodicGrid.Cell grid))),
    Finset.sum_insert (by decide :
      (1 : PeriodicGrid.Cell grid) ∉ ({2, 3} : Finset (PeriodicGrid.Cell grid))),
    Finset.sum_insert (by decide :
      (2 : PeriodicGrid.Cell grid) ∉ ({3} : Finset (PeriodicGrid.Cell grid))),
    Finset.sum_singleton]
  simp only [PeriodicGrid.forwardDifference,
    show (0 : PeriodicGrid.Cell grid) + 1 = 1 by decide,
    show (1 : PeriodicGrid.Cell grid) + 1 = 2 by decide,
    show (2 : PeriodicGrid.Cell grid) + 1 = 3 by decide,
    show (3 : PeriodicGrid.Cell grid) + 1 = 0 by decide]
  rw [hv0, hv1, hv2, hv3]
  ring_nf
  rw [abs_of_nonneg (by linarith : 0 ≤ 1 + dt),
    abs_of_nonneg (by linarith : 0 ≤ -1 + dt * 2),
    abs_of_nonpos (by linarith : -1 - dt ≤ 0),
    abs_of_nonpos (by linarith : 1 - dt * 2 ≤ 0)]
  ring

theorem alternatingState_endpoint_totalVariation :
    PeriodicGrid.totalVariation (update 1 ((2 : ℝ) / 3) 1 alternatingState) = 4 := by
  have h := alternatingState_update_totalVariation ((2 : ℝ) / 3) (by norm_num)
  norm_num at h
  exact h

theorem aboveCFL_increases_totalVariation
    (dt : ℝ) (hdt : 2 < 3 * dt) :
    PeriodicGrid.totalVariation (update 1 dt 1 alternatingState) >
      PeriodicGrid.totalVariation alternatingState := by
  rw [alternatingState_update_totalVariation dt (by linarith),
    alternatingState_totalVariation]
  linarith

theorem aboveCFL_not_tvd
    (dt : ℝ) (hdt : 2 < 3 * dt) :
    ¬ Harten.TVD (update (G := grid) 1 dt 1) := by
  intro hTVD
  have hle := hTVD alternatingState
  have hgt := aboveCFL_increases_totalVariation dt hdt
  exact (not_lt_of_ge hle) hgt

end Counterexample

end Minmod

end

end CourantKernel
