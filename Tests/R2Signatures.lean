import CertifiedNumerics.Upwind

open CertifiedNumerics
open CertifiedNumerics.SignedUpwind

noncomputable section

-- Exact public definition types from the signed R2 v2 bundle.
example : ℝ → ℝ → ℝ → ℝ := courant
example : ℝ → ℝ → Prop := StepAdmissible
example : ℝ → ℝ → ℝ → Prop := CFL
example : ℝ → ℝ → ℝ → ℝ := numericalFlux
example : ℝ → ℝ → ℝ → ℝ := rusanovFlux
example : ∀ {G : PeriodicGrid}, ℝ → ℝ → GridOperator G := @spatialOperator
example : ∀ {G : PeriodicGrid}, ℝ → ℝ → ℝ → GridOperator G := @update
example : ∀ G : PeriodicGrid, ShiftFamily G StencilPoint := nonnegativeVelocityShifts
example : ∀ G : PeriodicGrid, ShiftFamily G StencilPoint := negativeVelocityShifts
example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), CFL a dt dx →
    FixedStencil G StencilPoint (nonnegativeVelocityShifts G) := @nonnegativeVelocityStencil
example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), CFL a dt dx →
    FixedStencil G StencilPoint (negativeVelocityShifts G) := @negativeVelocityStencil
example : PeriodicGrid := Counterexample.grid
example : PeriodicGrid.State Counterexample.grid := Counterexample.state01
example : PeriodicGrid.State Counterexample.grid := Counterexample.state10
example : ℝ → GridOperator Counterexample.grid := Counterexample.affineLeftUpdate

-- Definition bodies pin the branch and argument placement, including the zero branch.
example (a dt dx : ℝ) : courant a dt dx = |a| * dt / dx := rfl
example (dt dx : ℝ) : StepAdmissible dt dx = (0 ≤ dt ∧ 0 < dx) := rfl
example (a dt dx : ℝ) : CFL a dt dx = (StepAdmissible dt dx ∧ courant a dt dx ≤ 1) := rfl
example (a uL uR : ℝ) :
    numericalFlux a uL uR = if 0 ≤ a then a * uL else a * uR := rfl
example (a uL uR : ℝ) :
    rusanovFlux a uL uR =
      ((1 : ℝ) / 2) * a * (uL + uR) - ((1 : ℝ) / 2) * |a| * (uR - uL) := rfl
example {G : PeriodicGrid} (a dx : ℝ) (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G) :
    spatialOperator a dx u j =
      -(numericalFlux a (u j) (u (j + 1)) - numericalFlux a (u (j - 1)) (u j)) / dx := rfl
example {G : PeriodicGrid} (a dt dx : ℝ) (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G) : update a dt dx u j = u j + dt * spatialOperator a dx u j := rfl
example (G : PeriodicGrid) : (nonnegativeVelocityShifts G).offset .center = 0 := rfl
example (G : PeriodicGrid) : (nonnegativeVelocityShifts G).offset .upwind = -1 := rfl
example (G : PeriodicGrid) : (negativeVelocityShifts G).offset .center = 0 := rfl
example (G : PeriodicGrid) : (negativeVelocityShifts G).offset .upwind = 1 := rfl
example {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    (nonnegativeVelocityStencil (G := G) a dt dx hCFL).weight .center =
      1 - courant a dt dx := rfl
example {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    (negativeVelocityStencil (G := G) a dt dx hCFL).weight .upwind =
      courant a dt dx := rfl

-- Exact theorem-type pins for all signed R2 targets.
example : ∀ (a dt dx : ℝ), StepAdmissible dt dx → 0 ≤ courant a dt dx :=
  @courant_nonnegative
example : ∀ {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : CFL a dt dx), ∀ k,
    (nonnegativeVelocityStencil (G := G) a dt dx hCFL).weight k =
      match k with | .center => 1 - courant a dt dx | .upwind => courant a dt dx :=
  @nonnegativeVelocityStencil_weight
example : ∀ {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : CFL a dt dx), ∀ k,
    (negativeVelocityStencil (G := G) a dt dx hCFL).weight k =
      match k with | .center => 1 - courant a dt dx | .upwind => courant a dt dx :=
  @negativeVelocityStencil_weight
example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), 0 ≤ a → StepAdmissible dt dx →
    ∀ (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G),
      update a dt dx u j = (1 - courant a dt dx) * u j + courant a dt dx * u (j - 1) :=
  @update_of_nonnegativeVelocity
example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), a < 0 → StepAdmissible dt dx →
    ∀ (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G),
      update a dt dx u j = (1 - courant a dt dx) * u j + courant a dt dx * u (j + 1) :=
  @update_of_negativeVelocity
example : ∀ {G : PeriodicGrid} (dt dx : ℝ), StepAdmissible dt dx →
    update (G := G) 0 dt dx = id := @update_zeroVelocity
example : ∀ {G : PeriodicGrid} (a dx : ℝ), 0 < dx →
    update (G := G) a 0 dx = id := @update_zeroTime
example : ∀ {G : PeriodicGrid} (a dt dx : ℝ) (_ha : 0 ≤ a)
    (hCFL : CFL a dt dx),
    update (G := G) a dt dx =
      (nonnegativeVelocityStencil (G := G) a dt dx hCFL).update :=
  @update_eq_nonnegativeVelocityStencil
example : ∀ {G : PeriodicGrid} (a dt dx : ℝ) (_ha : a < 0)
    (hCFL : CFL a dt dx),
    update (G := G) a dt dx =
      (negativeVelocityStencil (G := G) a dt dx hCFL).update :=
  @update_eq_negativeVelocityStencil
example : ∀ {G : PeriodicGrid} (a dt dx : ℝ) (_hCFL : CFL a dt dx),
    GridOperator.OrderPreserving (update (G := G) a dt dx) := @update_orderPreserving
example : ∀ {G : PeriodicGrid} (a dt dx : ℝ) (_hCFL : CFL a dt dx)
    (u : PeriodicGrid.State G) (lower upper : ℝ), (∀ i, lower ≤ u i) →
    (∀ i, u i ≤ upper) → ∀ j, lower ≤ update a dt dx u j ∧ update a dt dx u j ≤ upper :=
  @update_global_range
example : ∀ {G : PeriodicGrid} (a dt dx : ℝ) (_hCFL : CFL a dt dx)
    (u : PeriodicGrid.State G), (∀ i, 0 ≤ u i) → ∀ j, 0 ≤ update a dt dx u j :=
  @update_nonnegative
example : ∀ {G : PeriodicGrid} (a dt dx : ℝ) (_hCFL : CFL a dt dx),
    GridOperator.SupNormNonexpansive (update (G := G) a dt dx) := @update_supNormNonexpansive
example : ∀ {G : PeriodicGrid} (a dt dx : ℝ) (_hstep : StepAdmissible dt dx),
    GridOperator.MassPreserving (update (G := G) a dt dx) := @update_massPreserving
example : ∀ (a uL uR : ℝ), rusanovFlux a uL uR = numericalFlux a uL uR :=
  @rusanovFlux_eq_numericalFlux
example : ∀ (a uL uR : ℝ) (_ha : a ≠ 0),
    rusanovFlux a uL uR =
        Lanyon.LinearAdvection1D.physicalFlux a uL +
          Lanyon.LinearAdvection1D.leftFluctuation a uL uR ∧
      rusanovFlux a uL uR =
        Lanyon.LinearAdvection1D.physicalFlux a uR -
          Lanyon.LinearAdvection1D.rightFluctuation a uL uR :=
  @rusanovFlux_eq_fluctuationFluxes
example : (-1 : ℝ) < 0 ∧
      (∀ i, 0 ≤ Counterexample.state01 i) ∧
      Counterexample.affineLeftUpdate (-1) Counterexample.state01 0 = -1 :=
  Counterexample.negativeCourant_breaks_positivity
example : StepAdmissible 1 1 ∧ courant 2 1 1 = 2 ∧
      (∀ i, 0 ≤ Counterexample.state01 i ∧ Counterexample.state01 i ≤ 1) ∧
      update (G := Counterexample.grid) 2 1 1 Counterexample.state01 0 = 2 ∧
      (∀ i, 0 ≤ Counterexample.state10 i) ∧
      update (G := Counterexample.grid) 2 1 1 Counterexample.state10 0 = -1 :=
  Counterexample.courantAboveOne_breaks_range_and_positivity
