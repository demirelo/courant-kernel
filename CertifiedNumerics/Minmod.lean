import CertifiedNumerics.Harten

namespace CertifiedNumerics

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
  sorry

theorem rightReconstruction_eq_slope
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    rightReconstruction u j = u j + ((1 : ℝ) / 2) * slope u j := by
  sorry

theorem interfaceStates_eq_slope
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    leftInterfaceState u j = u j + ((1 : ℝ) / 2) * slope u j ∧
      rightInterfaceState u j =
        u (j + 1) - ((1 : ℝ) / 2) * slope u (j + 1) := by
  sorry

theorem numericalFlux_of_nonnegativeVelocity
    {G : PeriodicGrid} (a : ℝ) (ha : 0 ≤ a)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    numericalFlux a u j = a * rightReconstruction u j := by
  sorry

theorem numericalFlux_of_negativeVelocity
    {G : PeriodicGrid} (a : ℝ) (ha : a < 0)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    numericalFlux a u j = a * leftReconstruction u (j + 1) := by
  sorry

theorem update_of_nonnegativeVelocity
    {G : PeriodicGrid} (a dt dx : ℝ)
    (ha : 0 ≤ a) (hstep : SignedUpwind.StepAdmissible dt dx)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    update a dt dx u j =
      u j - SignedUpwind.courant a dt dx *
        (rightReconstruction u j - rightReconstruction u (j - 1)) := by
  sorry

theorem update_of_negativeVelocity
    {G : PeriodicGrid} (a dt dx : ℝ)
    (ha : a < 0) (hstep : SignedUpwind.StepAdmissible dt dx)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    update a dt dx u j =
      u j + SignedUpwind.courant a dt dx *
        (leftReconstruction u (j + 1) - leftReconstruction u j) := by
  sorry

theorem update_zeroVelocity
    {G : PeriodicGrid} (dt dx : ℝ)
    (hstep : SignedUpwind.StepAdmissible dt dx) :
    update (G := G) 0 dt dx = id := by
  sorry

theorem update_zeroTime
    {G : PeriodicGrid} (a dx : ℝ) (hdx : 0 < dx) :
    update (G := G) a 0 dx = id := by
  sorry

theorem update_constant
    {G : PeriodicGrid} (a dt dx c : ℝ)
    (hstep : SignedUpwind.StepAdmissible dt dx) :
    update a dt dx (fun _ : PeriodicGrid.Cell G => c) =
      fun _ : PeriodicGrid.Cell G => c := by
  sorry

theorem sourceMinmod_eq_zero_of_product_nonpositive
    (x y : ℝ) (hxy : x * y ≤ 0) :
    sourceMinmod x y = 0 := by
  sorry

theorem sourceMinmod_between_zero_left (x y : ℝ) :
    min 0 x ≤ sourceMinmod x y ∧ sourceMinmod x y ≤ max 0 x := by
  sorry

theorem sourceMinmod_between_zero_right (x y : ℝ) :
    min 0 y ≤ sourceMinmod x y ∧ sourceMinmod x y ≤ max 0 y := by
  sorry

theorem sourceMinmod_signAgreement (x y : ℝ) :
    0 ≤ sourceMinmod x y * x ∧ 0 ≤ sourceMinmod x y * y := by
  sorry

theorem slope_between_leftDifference
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    min 0 (u j - u (j - 1)) ≤ slope u j ∧
      slope u j ≤ max 0 (u j - u (j - 1)) := by
  sorry

theorem slope_between_rightDifference
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    min 0 (PeriodicGrid.forwardDifference u j) ≤ slope u j ∧
      slope u j ≤ max 0 (PeriodicGrid.forwardDifference u j) := by
  sorry

theorem slope_signAgreement
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    0 ≤ slope u j * (u j - u (j - 1)) ∧
      0 ≤ slope u j * PeriodicGrid.forwardDifference u j := by
  sorry

theorem slope_zero_of_localExtremum
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G)
    (hext : (u j - u (j - 1)) * PeriodicGrid.forwardDifference u j ≤ 0) :
    slope u j = 0 := by
  sorry

theorem adjacentSlopes_zero_of_forwardDifference_zero
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G)
    (hzero : PeriodicGrid.forwardDifference u j = 0) :
    slope u j = 0 ∧ slope u (j + 1) = 0 := by
  sorry

theorem slopeJumpRatio_zero_of_forwardDifference_zero
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G)
    (hzero : PeriodicGrid.forwardDifference u j = 0) :
    slopeJumpRatio u j = 0 := by
  sorry

theorem slopeJumpRatio_mul_forwardDifference
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    slopeJumpRatio u j * PeriodicGrid.forwardDifference u j =
      (slope u (j + 1) - slope u j) / 2 := by
  sorry

theorem slopeJumpRatio_bounds
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    -((1 : ℝ) / 2) ≤ slopeJumpRatio u j ∧
      slopeJumpRatio u j ≤ (1 : ℝ) / 2 := by
  sorry

theorem factor_bounds
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    (1 : ℝ) / 2 ≤ positiveFactor u j ∧ positiveFactor u j ≤ (3 : ℝ) / 2 ∧
      (1 : ℝ) / 2 ≤ negativeFactor u j ∧ negativeFactor u j ≤ (3 : ℝ) / 2 := by
  sorry

theorem factor_mul_forwardDifference
    {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    positiveFactor u j * PeriodicGrid.forwardDifference u j =
        PeriodicGrid.forwardDifference u j +
          (slope u (j + 1) - slope u j) / 2 ∧
      negativeFactor u j * PeriodicGrid.forwardDifference u j =
        PeriodicGrid.forwardDifference u j -
          (slope u (j + 1) - slope u j) / 2 := by
  sorry

theorem cfl_courant_le_twoThirds
    (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    SignedUpwind.courant a dt dx ≤ (2 : ℝ) / 3 := by
  sorry

theorem coefficients_of_nonnegativeVelocity
    {G : PeriodicGrid} (a dt dx : ℝ) (ha : 0 ≤ a) :
    ∀ u j,
      (coefficients (G := G) a dt dx).C u j = 0 ∧
        (coefficients (G := G) a dt dx).D u j =
          SignedUpwind.courant a dt dx * positiveFactor u j := by
  sorry

theorem coefficients_of_negativeVelocity
    {G : PeriodicGrid} (a dt dx : ℝ) (ha : a < 0) :
    ∀ u j,
      (coefficients (G := G) a dt dx).C u j =
          SignedUpwind.courant a dt dx * negativeFactor u j ∧
        (coefficients (G := G) a dt dx).D u j = 0 := by
  sorry

theorem coefficients_zeroVelocity
    {G : PeriodicGrid} (dt dx : ℝ) :
    ∀ u j,
      (coefficients (G := G) 0 dt dx).C u j = 0 ∧
        (coefficients (G := G) 0 dt dx).D u j = 0 := by
  sorry

theorem coefficients_realize
    {G : PeriodicGrid} (a dt dx : ℝ)
    (hstep : SignedUpwind.StepAdmissible dt dx) :
    Harten.Realizes (update (G := G) a dt dx) (coefficients a dt dx) := by
  sorry

theorem coefficients_admissible
    {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    Harten.Admissible (coefficients (G := G) a dt dx) := by
  sorry

def certificate {G : PeriodicGrid}
    (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    Harten.Certificate (update (G := G) a dt dx) := by
  sorry

theorem certificate_coefficients
    {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    (certificate (G := G) a dt dx hCFL).coefficients = coefficients a dt dx := by
  sorry

theorem update_tvd
    {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    Harten.TVD (update (G := G) a dt dx) := by
  sorry

namespace Counterexample

def grid : PeriodicGrid := ⟨4, by norm_num⟩

def alternatingState : PeriodicGrid.State grid :=
  fun j => if j = 0 then 0 else if j = 1 then 1 else if j = 2 then 0 else -1

theorem alternatingState_totalVariation :
    PeriodicGrid.totalVariation alternatingState = 4 := by
  sorry

theorem alternatingState_update_totalVariation
    (dt : ℝ) (hdt : 1 ≤ 2 * dt) :
    PeriodicGrid.totalVariation (update 1 dt 1 alternatingState) = 6 * dt := by
  sorry

theorem alternatingState_endpoint_totalVariation :
    PeriodicGrid.totalVariation (update 1 ((2 : ℝ) / 3) 1 alternatingState) = 4 := by
  sorry

theorem aboveCFL_increases_totalVariation
    (dt : ℝ) (hdt : 2 < 3 * dt) :
    PeriodicGrid.totalVariation (update 1 dt 1 alternatingState) >
      PeriodicGrid.totalVariation alternatingState := by
  sorry

theorem aboveCFL_not_tvd
    (dt : ℝ) (hdt : 2 < 3 * dt) :
    ¬ Harten.TVD (update (G := grid) 1 dt 1) := by
  sorry

end Counterexample

end Minmod

end

end CertifiedNumerics
