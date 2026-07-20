import CertifiedNumerics.AdvectionDiffusion

open CertifiedNumerics
open CertifiedNumerics.AdvectionDiffusion

noncomputable section

-- Exact public definition types from the Operator-approved R3 v1 bundle.
example : ℝ → ℝ → ℝ → ℝ := diffusionNumber
example : ℝ → ℝ → ℝ → Prop := DiffusionCFL
example : ℝ → ℝ → ℝ → ℝ → Prop := CombinedCFL
example : ∀ {G : PeriodicGrid}, ℝ → ℝ → GridOperator G := @diffusionSpatialOperator
example : ∀ {G : PeriodicGrid}, ℝ → ℝ → ℝ → GridOperator G := @diffusionUpdate
example : ∀ {G : PeriodicGrid}, ℝ → ℝ → ℝ → GridOperator G := @combinedSpatialOperator
example : ∀ {G : PeriodicGrid}, ℝ → ℝ → ℝ → ℝ → GridOperator G := @combinedUpdate
example : ∀ G : PeriodicGrid, ShiftFamily G StencilPoint := shifts
example : ∀ {G : PeriodicGrid} (D dt dx : ℝ), DiffusionCFL D dt dx →
    FixedStencil G StencilPoint (shifts G) := @diffusionStencil
example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ), CombinedCFL a D dt dx →
    FixedStencil G StencilPoint (shifts G) := @nonnegativeVelocityStencil
example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ), CombinedCFL a D dt dx →
    FixedStencil G StencilPoint (shifts G) := @negativeVelocityStencil

-- Exact public definition bodies. These checks prevent a coordinated strengthening of the CFL
-- predicates or an out-of-domain change to either update from evading the theorem-only oracle.
example (D dt dx : ℝ) :
    diffusionNumber D dt dx = D * dt / dx ^ 2 := rfl

example (D dt dx : ℝ) :
    DiffusionCFL D dt dx ↔
      SignedUpwind.StepAdmissible dt dx ∧
        0 ≤ diffusionNumber D dt dx ∧
        2 * diffusionNumber D dt dx ≤ 1 := Iff.rfl

example (a D dt dx : ℝ) :
    CombinedCFL a D dt dx ↔
      SignedUpwind.StepAdmissible dt dx ∧
        0 ≤ diffusionNumber D dt dx ∧
        SignedUpwind.courant a dt dx + 2 * diffusionNumber D dt dx ≤ 1 := Iff.rfl

example {G : PeriodicGrid} (D dx : ℝ)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    diffusionSpatialOperator D dx u j =
      D * (u (j + 1) - 2 * u j + u (j - 1)) / dx ^ 2 := rfl

example {G : PeriodicGrid} (D dt dx : ℝ)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    diffusionUpdate D dt dx u j =
      u j + dt * diffusionSpatialOperator D dx u j := rfl

example {G : PeriodicGrid} (a D dx : ℝ)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    combinedSpatialOperator a D dx u j =
      SignedUpwind.spatialOperator a dx u j + diffusionSpatialOperator D dx u j := rfl

example {G : PeriodicGrid} (a D dt dx : ℝ)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    combinedUpdate a D dt dx u j =
      u j + dt * combinedSpatialOperator a D dx u j := rfl

example (G : PeriodicGrid) : (shifts G).offset .left = -1 := rfl
example (G : PeriodicGrid) : (shifts G).offset .center = 0 := rfl
example (G : PeriodicGrid) : (shifts G).offset .right = 1 := rfl

-- Non-unit spatial steps keep both sufficient CFL predicates demonstrably inhabited.
example : DiffusionCFL 1 1 2 := by
  norm_num [DiffusionCFL, SignedUpwind.StepAdmissible, diffusionNumber]

example : CombinedCFL 1 1 1 2 := by
  norm_num [CombinedCFL, SignedUpwind.StepAdmissible, SignedUpwind.courant, diffusionNumber]

example : CombinedCFL (-1) 1 1 2 := by
  norm_num [CombinedCFL, SignedUpwind.StepAdmissible, SignedUpwind.courant, diffusionNumber]

-- Exact theorem types from the Operator-approved R3 v1 bundle.
example : ∀ {G : PeriodicGrid} (D dt dx : ℝ) (hCFL : DiffusionCFL D dt dx),
    ∀ k, (diffusionStencil (G := G) D dt dx hCFL).weight k =
      match k with
      | .left => diffusionNumber D dt dx
      | .center => 1 - 2 * diffusionNumber D dt dx
      | .right => diffusionNumber D dt dx :=
  @diffusionStencil_weight

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ)
    (hCFL : CombinedCFL a D dt dx),
    ∀ k, (nonnegativeVelocityStencil (G := G) a D dt dx hCFL).weight k =
      match k with
      | .left => SignedUpwind.courant a dt dx + diffusionNumber D dt dx
      | .center => 1 - SignedUpwind.courant a dt dx - 2 * diffusionNumber D dt dx
      | .right => diffusionNumber D dt dx :=
  @nonnegativeVelocityStencil_weight

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ)
    (hCFL : CombinedCFL a D dt dx),
    ∀ k, (negativeVelocityStencil (G := G) a D dt dx hCFL).weight k =
      match k with
      | .left => diffusionNumber D dt dx
      | .center => 1 - SignedUpwind.courant a dt dx - 2 * diffusionNumber D dt dx
      | .right => SignedUpwind.courant a dt dx + diffusionNumber D dt dx :=
  @negativeVelocityStencil_weight

example : ∀ {G : PeriodicGrid} (D dt dx : ℝ),
    SignedUpwind.StepAdmissible dt dx →
    ∀ (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G),
      diffusionUpdate D dt dx u j =
        diffusionNumber D dt dx * u (j - 1) +
          (1 - 2 * diffusionNumber D dt dx) * u j +
          diffusionNumber D dt dx * u (j + 1) :=
  @diffusionUpdate_eq_affine

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ),
    0 ≤ a → SignedUpwind.StepAdmissible dt dx →
    ∀ (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G),
      combinedUpdate a D dt dx u j =
        (SignedUpwind.courant a dt dx + diffusionNumber D dt dx) * u (j - 1) +
          (1 - SignedUpwind.courant a dt dx - 2 * diffusionNumber D dt dx) * u j +
          diffusionNumber D dt dx * u (j + 1) :=
  @combinedUpdate_of_nonnegativeVelocity

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ),
    a < 0 → SignedUpwind.StepAdmissible dt dx →
    ∀ (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G),
      combinedUpdate a D dt dx u j =
        diffusionNumber D dt dx * u (j - 1) +
          (1 - SignedUpwind.courant a dt dx - 2 * diffusionNumber D dt dx) * u j +
          (SignedUpwind.courant a dt dx + diffusionNumber D dt dx) * u (j + 1) :=
  @combinedUpdate_of_negativeVelocity

example : ∀ {G : PeriodicGrid} (D dt dx : ℝ) (hCFL : DiffusionCFL D dt dx),
    diffusionUpdate (G := G) D dt dx =
      (diffusionStencil (G := G) D dt dx hCFL).update :=
  @diffusionUpdate_eq_stencil

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ),
    0 ≤ a → ∀ hCFL : CombinedCFL a D dt dx,
      combinedUpdate (G := G) a D dt dx =
        (nonnegativeVelocityStencil (G := G) a D dt dx hCFL).update :=
  @combinedUpdate_eq_nonnegativeVelocityStencil

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ),
    a < 0 → ∀ hCFL : CombinedCFL a D dt dx,
      combinedUpdate (G := G) a D dt dx =
        (negativeVelocityStencil (G := G) a D dt dx hCFL).update :=
  @combinedUpdate_eq_negativeVelocityStencil

example : ∀ {G : PeriodicGrid} (dt dx : ℝ),
    diffusionUpdate (G := G) 0 dt dx = id :=
  @diffusionUpdate_zeroDiffusivity

example : ∀ {G : PeriodicGrid} (D dx : ℝ),
    diffusionUpdate (G := G) D 0 dx = id :=
  @diffusionUpdate_zeroTime

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ),
    combinedUpdate (G := G) a 0 dt dx = SignedUpwind.update a dt dx :=
  @combinedUpdate_zeroDiffusivity

example : ∀ {G : PeriodicGrid} (D dt dx : ℝ),
    combinedUpdate (G := G) 0 D dt dx = diffusionUpdate D dt dx :=
  @combinedUpdate_zeroVelocity

example : ∀ {G : PeriodicGrid} (a D dx : ℝ),
    combinedUpdate (G := G) a D 0 dx = id :=
  @combinedUpdate_zeroTime

example : ∀ a dt dx : ℝ,
    CombinedCFL a 0 dt dx ↔ SignedUpwind.CFL a dt dx :=
  combinedCFL_zeroDiffusivity_iff

example : ∀ D dt dx : ℝ,
    CombinedCFL 0 D dt dx ↔ DiffusionCFL D dt dx :=
  combinedCFL_zeroVelocity_iff

example : ∀ {G : PeriodicGrid} (D dt dx : ℝ), DiffusionCFL D dt dx →
    GridOperator.OrderPreserving (diffusionUpdate (G := G) D dt dx) :=
  @diffusionUpdate_orderPreserving

example : ∀ {G : PeriodicGrid} (D dt dx : ℝ), DiffusionCFL D dt dx →
    ∀ (u : PeriodicGrid.State G) (lower upper : ℝ),
      (∀ i, lower ≤ u i) → (∀ i, u i ≤ upper) →
      ∀ j, lower ≤ diffusionUpdate D dt dx u j ∧
        diffusionUpdate D dt dx u j ≤ upper :=
  @diffusionUpdate_global_range

example : ∀ {G : PeriodicGrid} (D dt dx : ℝ), DiffusionCFL D dt dx →
    ∀ (u : PeriodicGrid.State G), (∀ i, 0 ≤ u i) →
      ∀ j, 0 ≤ diffusionUpdate D dt dx u j :=
  @diffusionUpdate_nonnegative

example : ∀ {G : PeriodicGrid} (D dt dx : ℝ), DiffusionCFL D dt dx →
    GridOperator.SupNormNonexpansive (diffusionUpdate (G := G) D dt dx) :=
  @diffusionUpdate_supNormNonexpansive

example : ∀ {G : PeriodicGrid} (D dt dx : ℝ),
    SignedUpwind.StepAdmissible dt dx →
    GridOperator.MassPreserving (diffusionUpdate (G := G) D dt dx) :=
  @diffusionUpdate_massPreserving

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ), CombinedCFL a D dt dx →
    GridOperator.OrderPreserving (combinedUpdate (G := G) a D dt dx) :=
  @combinedUpdate_orderPreserving

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ), CombinedCFL a D dt dx →
    ∀ (u : PeriodicGrid.State G) (lower upper : ℝ),
      (∀ i, lower ≤ u i) → (∀ i, u i ≤ upper) →
      ∀ j, lower ≤ combinedUpdate a D dt dx u j ∧
        combinedUpdate a D dt dx u j ≤ upper :=
  @combinedUpdate_global_range

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ), CombinedCFL a D dt dx →
    ∀ (u : PeriodicGrid.State G), (∀ i, 0 ≤ u i) →
      ∀ j, 0 ≤ combinedUpdate a D dt dx u j :=
  @combinedUpdate_nonnegative

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ), CombinedCFL a D dt dx →
    GridOperator.SupNormNonexpansive (combinedUpdate (G := G) a D dt dx) :=
  @combinedUpdate_supNormNonexpansive

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ),
    SignedUpwind.StepAdmissible dt dx →
    GridOperator.MassPreserving (combinedUpdate (G := G) a D dt dx) :=
  @combinedUpdate_massPreserving

example :
    SignedUpwind.StepAdmissible 1 1 ∧
      diffusionNumber 1 1 1 = 1 ∧
      (∀ i, 0 ≤ Counterexample.state10 i ∧ Counterexample.state10 i ≤ 1) ∧
      diffusionUpdate (G := Counterexample.grid) 1 1 1 Counterexample.state10 0 = -1 :=
  Counterexample.diffusionNumberOne_breaks_range_and_positivity

example :
    SignedUpwind.StepAdmissible 1 1 ∧
      SignedUpwind.courant 1 1 1 + 2 * diffusionNumber 1 1 1 = 3 ∧
      (∀ i, 0 ≤ Counterexample.state10 i ∧ Counterexample.state10 i ≤ 1) ∧
      combinedUpdate (G := Counterexample.grid) 1 1 1 1 Counterexample.state10 0 = -2 :=
  Counterexample.combinedNumberThree_breaks_range_and_positivity
