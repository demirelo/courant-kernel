import CertifiedNumerics.Minmod

open CertifiedNumerics
open CertifiedNumerics.Minmod

noncomputable section

-- Exact public definition types from the proposed R5 v1 bundle.
example : ℝ → ℝ → ℝ := sourceMinmod

example : ∀ {G : PeriodicGrid},
    PeriodicGrid.State G → PeriodicGrid.Cell G → ℝ := @slope

example : ∀ {G : PeriodicGrid},
    PeriodicGrid.State G → PeriodicGrid.Cell G → ℝ := @leftReconstruction

example : ∀ {G : PeriodicGrid},
    PeriodicGrid.State G → PeriodicGrid.Cell G → ℝ := @rightReconstruction

example : ∀ {G : PeriodicGrid},
    PeriodicGrid.State G → PeriodicGrid.Cell G → ℝ := @leftInterfaceState

example : ∀ {G : PeriodicGrid},
    PeriodicGrid.State G → PeriodicGrid.Cell G → ℝ := @rightInterfaceState

example : ∀ {G : PeriodicGrid},
    ℝ → PeriodicGrid.State G → PeriodicGrid.Cell G → ℝ := @numericalFlux

example : ∀ {G : PeriodicGrid}, ℝ → ℝ → GridOperator G := @spatialOperator

example : ∀ {G : PeriodicGrid}, ℝ → ℝ → ℝ → GridOperator G := @update

example : ℝ → ℝ → ℝ → Prop := CFL

example : ∀ {G : PeriodicGrid},
    PeriodicGrid.State G → PeriodicGrid.Cell G → ℝ := @slopeJumpRatio

example : ∀ {G : PeriodicGrid},
    PeriodicGrid.State G → PeriodicGrid.Cell G → ℝ := @positiveFactor

example : ∀ {G : PeriodicGrid},
    PeriodicGrid.State G → PeriodicGrid.Cell G → ℝ := @negativeFactor

example : ∀ {G : PeriodicGrid}, ℝ → ℝ → ℝ → Harten.Coefficients G := @coefficients

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), CFL a dt dx →
    Harten.Certificate (update (G := G) a dt dx) := @certificate

example : PeriodicGrid := Counterexample.grid

example : PeriodicGrid.State Counterexample.grid := Counterexample.alternatingState

-- Exact definition bodies and argument placement.
example (x y : ℝ) :
    sourceMinmod x y = max 0 (min x y) + min 0 (max x y) := rfl

example {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    slope u j = sourceMinmod (u j - u (j - 1)) (u (j + 1) - u j) := rfl

example {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    leftReconstruction u j =
      Lanyon.LinearAdvection1D.leftReconstruction (u (j - 1)) (u j) (u (j + 1)) := rfl

example {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    rightReconstruction u j =
      Lanyon.LinearAdvection1D.rightReconstruction (u (j - 1)) (u j) (u (j + 1)) := rfl

example {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    leftInterfaceState u j = rightReconstruction u j := rfl

example {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    rightInterfaceState u j = leftReconstruction u (j + 1) := rfl

example {G : PeriodicGrid} (a : ℝ)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    numericalFlux a u j =
      SignedUpwind.numericalFlux a (leftInterfaceState u j) (rightInterfaceState u j) := rfl

example {G : PeriodicGrid} (a dx : ℝ)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    spatialOperator a dx u j =
      -(numericalFlux a u j - numericalFlux a u (j - 1)) / dx := rfl

example {G : PeriodicGrid} (a dt dx : ℝ)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    update a dt dx u j = u j + dt * spatialOperator a dx u j := rfl

example (a dt dx : ℝ) :
    CFL a dt dx ↔
      SignedUpwind.StepAdmissible dt dx ∧ 3 * SignedUpwind.courant a dt dx ≤ 2 := Iff.rfl

example {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    slopeJumpRatio u j =
      if PeriodicGrid.forwardDifference u j = 0 then 0
      else
        (slope u (j + 1) - slope u j) /
          (2 * PeriodicGrid.forwardDifference u j) := rfl

example {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    positiveFactor u j = 1 + slopeJumpRatio u j := rfl

example {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    negativeFactor u j = 1 - slopeJumpRatio u j := rfl

example {G : PeriodicGrid} (a dt dx : ℝ)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    (coefficients a dt dx).C u j =
      if 0 ≤ a then 0 else SignedUpwind.courant a dt dx * negativeFactor u j := rfl

example {G : PeriodicGrid} (a dt dx : ℝ)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    (coefficients a dt dx).D u j =
      if 0 ≤ a then SignedUpwind.courant a dt dx * positiveFactor u j else 0 := rfl

example : Counterexample.grid.cells = 4 := rfl

example (j : PeriodicGrid.Cell Counterexample.grid) :
    Counterexample.alternatingState j =
      if j = 0 then 0 else if j = 1 then 1 else if j = 2 then 0 else -1 := rfl

-- Exact theorem types from the proposed R5 v1 bundle.
example : ∀ {G : PeriodicGrid} (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G),
    leftReconstruction u j = u j - ((1 : ℝ) / 2) * slope u j :=
  @leftReconstruction_eq_slope

example : ∀ {G : PeriodicGrid} (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G),
    rightReconstruction u j = u j + ((1 : ℝ) / 2) * slope u j :=
  @rightReconstruction_eq_slope

example : ∀ {G : PeriodicGrid} (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G),
    leftInterfaceState u j = u j + ((1 : ℝ) / 2) * slope u j ∧
      rightInterfaceState u j =
        u (j + 1) - ((1 : ℝ) / 2) * slope u (j + 1) :=
  @interfaceStates_eq_slope

example : ∀ {G : PeriodicGrid} (a : ℝ), 0 ≤ a →
    ∀ (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G),
    numericalFlux a u j = a * rightReconstruction u j :=
  @numericalFlux_of_nonnegativeVelocity

example : ∀ {G : PeriodicGrid} (a : ℝ), a < 0 →
    ∀ (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G),
    numericalFlux a u j = a * leftReconstruction u (j + 1) :=
  @numericalFlux_of_negativeVelocity

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), 0 ≤ a →
    SignedUpwind.StepAdmissible dt dx →
    ∀ (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G),
    update a dt dx u j =
      u j - SignedUpwind.courant a dt dx *
        (rightReconstruction u j - rightReconstruction u (j - 1)) :=
  @update_of_nonnegativeVelocity

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), a < 0 →
    SignedUpwind.StepAdmissible dt dx →
    ∀ (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G),
    update a dt dx u j =
      u j + SignedUpwind.courant a dt dx *
        (leftReconstruction u (j + 1) - leftReconstruction u j) :=
  @update_of_negativeVelocity

example : ∀ {G : PeriodicGrid} (dt dx : ℝ),
    SignedUpwind.StepAdmissible dt dx → update (G := G) 0 dt dx = id :=
  @update_zeroVelocity

example : ∀ {G : PeriodicGrid} (a dx : ℝ), 0 < dx →
    update (G := G) a 0 dx = id := @update_zeroTime

example : ∀ {G : PeriodicGrid} (a dt dx c : ℝ),
    SignedUpwind.StepAdmissible dt dx →
    update a dt dx (fun _ : PeriodicGrid.Cell G => c) =
      fun _ : PeriodicGrid.Cell G => c := @update_constant

example : ∀ (x y : ℝ), x * y ≤ 0 → sourceMinmod x y = 0 :=
  sourceMinmod_eq_zero_of_product_nonpositive

example : ∀ x y : ℝ,
    min 0 x ≤ sourceMinmod x y ∧ sourceMinmod x y ≤ max 0 x :=
  sourceMinmod_between_zero_left

example : ∀ x y : ℝ,
    min 0 y ≤ sourceMinmod x y ∧ sourceMinmod x y ≤ max 0 y :=
  sourceMinmod_between_zero_right

example : ∀ x y : ℝ,
    0 ≤ sourceMinmod x y * x ∧ 0 ≤ sourceMinmod x y * y :=
  sourceMinmod_signAgreement

example : ∀ {G : PeriodicGrid} (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G),
    min 0 (u j - u (j - 1)) ≤ slope u j ∧
      slope u j ≤ max 0 (u j - u (j - 1)) :=
  @slope_between_leftDifference

example : ∀ {G : PeriodicGrid} (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G),
    min 0 (PeriodicGrid.forwardDifference u j) ≤ slope u j ∧
      slope u j ≤ max 0 (PeriodicGrid.forwardDifference u j) :=
  @slope_between_rightDifference

example : ∀ {G : PeriodicGrid} (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G),
    0 ≤ slope u j * (u j - u (j - 1)) ∧
      0 ≤ slope u j * PeriodicGrid.forwardDifference u j :=
  @slope_signAgreement

example : ∀ {G : PeriodicGrid} (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G),
    (u j - u (j - 1)) * PeriodicGrid.forwardDifference u j ≤ 0 →
      slope u j = 0 := @slope_zero_of_localExtremum

example : ∀ {G : PeriodicGrid} (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G),
    PeriodicGrid.forwardDifference u j = 0 →
      slope u j = 0 ∧ slope u (j + 1) = 0 :=
  @adjacentSlopes_zero_of_forwardDifference_zero

example : ∀ {G : PeriodicGrid} (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G),
    PeriodicGrid.forwardDifference u j = 0 → slopeJumpRatio u j = 0 :=
  @slopeJumpRatio_zero_of_forwardDifference_zero

example : ∀ {G : PeriodicGrid} (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G),
    slopeJumpRatio u j * PeriodicGrid.forwardDifference u j =
      (slope u (j + 1) - slope u j) / 2 :=
  @slopeJumpRatio_mul_forwardDifference

example : ∀ {G : PeriodicGrid} (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G),
    -((1 : ℝ) / 2) ≤ slopeJumpRatio u j ∧
      slopeJumpRatio u j ≤ (1 : ℝ) / 2 := @slopeJumpRatio_bounds

example : ∀ {G : PeriodicGrid} (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G),
    (1 : ℝ) / 2 ≤ positiveFactor u j ∧ positiveFactor u j ≤ (3 : ℝ) / 2 ∧
      (1 : ℝ) / 2 ≤ negativeFactor u j ∧ negativeFactor u j ≤ (3 : ℝ) / 2 :=
  @factor_bounds

example : ∀ {G : PeriodicGrid} (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G),
    positiveFactor u j * PeriodicGrid.forwardDifference u j =
        PeriodicGrid.forwardDifference u j +
          (slope u (j + 1) - slope u j) / 2 ∧
      negativeFactor u j * PeriodicGrid.forwardDifference u j =
        PeriodicGrid.forwardDifference u j -
          (slope u (j + 1) - slope u j) / 2 :=
  @factor_mul_forwardDifference

example : ∀ (a dt dx : ℝ), CFL a dt dx →
    SignedUpwind.courant a dt dx ≤ (2 : ℝ) / 3 :=
  cfl_courant_le_twoThirds

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), 0 ≤ a → ∀ u j,
    (coefficients (G := G) a dt dx).C u j = 0 ∧
      (coefficients (G := G) a dt dx).D u j =
        SignedUpwind.courant a dt dx * positiveFactor u j :=
  @coefficients_of_nonnegativeVelocity

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), a < 0 → ∀ u j,
    (coefficients (G := G) a dt dx).C u j =
        SignedUpwind.courant a dt dx * negativeFactor u j ∧
      (coefficients (G := G) a dt dx).D u j = 0 :=
  @coefficients_of_negativeVelocity

example : ∀ {G : PeriodicGrid} (dt dx : ℝ), ∀ u j,
    (coefficients (G := G) 0 dt dx).C u j = 0 ∧
      (coefficients (G := G) 0 dt dx).D u j = 0 :=
  @coefficients_zeroVelocity

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ),
    SignedUpwind.StepAdmissible dt dx →
      Harten.Realizes (update (G := G) a dt dx) (coefficients a dt dx) :=
  @coefficients_realize

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), CFL a dt dx →
    Harten.Admissible (coefficients (G := G) a dt dx) :=
  @coefficients_admissible

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : CFL a dt dx),
    (certificate (G := G) a dt dx hCFL).coefficients = coefficients a dt dx :=
  @certificate_coefficients

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), CFL a dt dx →
    Harten.TVD (update (G := G) a dt dx) := @update_tvd

example : PeriodicGrid.totalVariation Counterexample.alternatingState = 4 :=
  Counterexample.alternatingState_totalVariation

example : ∀ (dt : ℝ), 1 ≤ 2 * dt →
    PeriodicGrid.totalVariation (update 1 dt 1 Counterexample.alternatingState) =
      6 * dt := Counterexample.alternatingState_update_totalVariation

example :
    PeriodicGrid.totalVariation
      (update 1 ((2 : ℝ) / 3) 1 Counterexample.alternatingState) = 4 :=
  Counterexample.alternatingState_endpoint_totalVariation

example : ∀ (dt : ℝ), 2 < 3 * dt →
    PeriodicGrid.totalVariation (update 1 dt 1 Counterexample.alternatingState) >
      PeriodicGrid.totalVariation Counterexample.alternatingState :=
  Counterexample.aboveCFL_increases_totalVariation

example : ∀ (dt : ℝ), 2 < 3 * dt →
    ¬ Harten.TVD (update (G := Counterexample.grid) 1 dt 1) :=
  Counterexample.aboveCFL_not_tvd
