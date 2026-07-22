import CourantKernel.Upwind

/-!
# Advection–diffusion — combined stability

This module certifies stability for the forward-Euler advection–diffusion update under the
CFL condition `|ν| + 2μ ≤ 1`, where `ν = a * Δt / Δx` and `μ = D * Δt / Δx²`
(`AdvectionDiffusion.diffusionNumber`).

The update is realized as a `ConvexUpdate.FixedStencil` built on `CourantKernel/Upwind.lean`
and, transitively, `CourantKernel/Grid.lean`.
-/

namespace CourantKernel

noncomputable section

namespace AdvectionDiffusion

/-- Dimensionless diffusion number for the reconstructed centered-diffusion step. -/
def diffusionNumber (D dt dx : ℝ) : ℝ :=
  D * dt / dx ^ 2

/-- Sufficient centered-diffusion CFL condition. -/
def DiffusionCFL (D dt dx : ℝ) : Prop :=
  SignedUpwind.StepAdmissible dt dx ∧
    0 ≤ diffusionNumber D dt dx ∧
    2 * diffusionNumber D dt dx ≤ 1

/-- Sufficient signed-upwind-plus-centered-diffusion CFL condition. -/
def CombinedCFL (a D dt dx : ℝ) : Prop :=
  SignedUpwind.StepAdmissible dt dx ∧
    0 ≤ diffusionNumber D dt dx ∧
    SignedUpwind.courant a dt dx + 2 * diffusionNumber D dt dx ≤ 1

/-- Reconstructed centered second-difference spatial operator. -/
def diffusionSpatialOperator {G : PeriodicGrid} (D dx : ℝ) : GridOperator G :=
  fun u j =>
    D * (u (j + 1) - 2 * u j + u (j - 1)) / dx ^ 2

/-- Project-selected forward-Euler centered-diffusion update. -/
def diffusionUpdate {G : PeriodicGrid} (D dt dx : ℝ) : GridOperator G :=
  fun u j => u j + dt * diffusionSpatialOperator D dx u j

/-- Sum of the signed-upwind and centered-diffusion spatial operators. -/
def combinedSpatialOperator {G : PeriodicGrid}
    (a D dx : ℝ) : GridOperator G :=
  fun u j =>
    SignedUpwind.spatialOperator a dx u j +
      diffusionSpatialOperator D dx u j

/-- Project-selected forward-Euler signed-upwind-plus-centered-diffusion update. -/
def combinedUpdate {G : PeriodicGrid}
    (a D dt dx : ℝ) : GridOperator G :=
  fun u j => u j + dt * combinedSpatialOperator a D dx u j

inductive StencilPoint where
  | left
  | center
  | right
  deriving DecidableEq, Fintype, Nonempty

/-- Left, center, and right cyclic shifts shared by all R3 stencils. -/
def shifts (G : PeriodicGrid) : ShiftFamily G StencilPoint :=
  ⟨fun
    | .left => -1
    | .center => 0
    | .right => 1⟩

def diffusionStencil {G : PeriodicGrid}
    (D dt dx : ℝ) (hCFL : DiffusionCFL D dt dx) :
    FixedStencil G StencilPoint (shifts G) :=
  { weight := fun
      | .left => diffusionNumber D dt dx
      | .center => 1 - 2 * diffusionNumber D dt dx
      | .right => diffusionNumber D dt dx
    weight_nonnegative := by
      intro k
      cases k with
      | left => exact hCFL.2.1
      | center => linarith [hCFL.2.2]
      | right => exact hCFL.2.1
    weight_sum := by
      have huniv : (Finset.univ : Finset StencilPoint) =
          {StencilPoint.left, StencilPoint.center, StencilPoint.right} := by
        ext k
        cases k <;> simp
      rw [huniv]
      simp
      ring }

def nonnegativeVelocityStencil {G : PeriodicGrid}
    (a D dt dx : ℝ) (hCFL : CombinedCFL a D dt dx) :
    FixedStencil G StencilPoint (shifts G) :=
  { weight := fun
      | .left => SignedUpwind.courant a dt dx + diffusionNumber D dt dx
      | .center => 1 - SignedUpwind.courant a dt dx - 2 * diffusionNumber D dt dx
      | .right => diffusionNumber D dt dx
    weight_nonnegative := by
      intro k
      have hν : 0 ≤ SignedUpwind.courant a dt dx :=
        SignedUpwind.courant_nonnegative a dt dx hCFL.1
      cases k with
      | left => exact add_nonneg hν hCFL.2.1
      | center => linarith [hCFL.2.2]
      | right => exact hCFL.2.1
    weight_sum := by
      have huniv : (Finset.univ : Finset StencilPoint) =
          {StencilPoint.left, StencilPoint.center, StencilPoint.right} := by
        ext k
        cases k <;> simp
      rw [huniv]
      simp
      ring }

def negativeVelocityStencil {G : PeriodicGrid}
    (a D dt dx : ℝ) (hCFL : CombinedCFL a D dt dx) :
    FixedStencil G StencilPoint (shifts G) :=
  { weight := fun
      | .left => diffusionNumber D dt dx
      | .center => 1 - SignedUpwind.courant a dt dx - 2 * diffusionNumber D dt dx
      | .right => SignedUpwind.courant a dt dx + diffusionNumber D dt dx
    weight_nonnegative := by
      intro k
      have hν : 0 ≤ SignedUpwind.courant a dt dx :=
        SignedUpwind.courant_nonnegative a dt dx hCFL.1
      cases k with
      | left => exact hCFL.2.1
      | center => linarith [hCFL.2.2]
      | right => exact add_nonneg hν hCFL.2.1
    weight_sum := by
      have huniv : (Finset.univ : Finset StencilPoint) =
          {StencilPoint.left, StencilPoint.center, StencilPoint.right} := by
        ext k
        cases k <;> simp
      rw [huniv]
      simp
      ring }

theorem diffusionStencil_weight
    {G : PeriodicGrid} (D dt dx : ℝ) (hCFL : DiffusionCFL D dt dx) :
    ∀ k, (diffusionStencil (G := G) D dt dx hCFL).weight k =
      match k with
      | .left => diffusionNumber D dt dx
      | .center => 1 - 2 * diffusionNumber D dt dx
      | .right => diffusionNumber D dt dx := by
  intro k
  cases k <;> rfl

theorem nonnegativeVelocityStencil_weight
    {G : PeriodicGrid} (a D dt dx : ℝ)
    (hCFL : CombinedCFL a D dt dx) :
    ∀ k, (nonnegativeVelocityStencil (G := G) a D dt dx hCFL).weight k =
      match k with
      | .left => SignedUpwind.courant a dt dx + diffusionNumber D dt dx
      | .center =>
          1 - SignedUpwind.courant a dt dx - 2 * diffusionNumber D dt dx
      | .right => diffusionNumber D dt dx := by
  intro k
  cases k <;> rfl

theorem negativeVelocityStencil_weight
    {G : PeriodicGrid} (a D dt dx : ℝ)
    (hCFL : CombinedCFL a D dt dx) :
    ∀ k, (negativeVelocityStencil (G := G) a D dt dx hCFL).weight k =
      match k with
      | .left => diffusionNumber D dt dx
      | .center =>
          1 - SignedUpwind.courant a dt dx - 2 * diffusionNumber D dt dx
      | .right => SignedUpwind.courant a dt dx + diffusionNumber D dt dx := by
  intro k
  cases k <;> rfl

theorem diffusionUpdate_eq_affine
    {G : PeriodicGrid} (D dt dx : ℝ)
    (hstep : SignedUpwind.StepAdmissible dt dx)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    diffusionUpdate D dt dx u j =
      diffusionNumber D dt dx * u (j - 1) +
        (1 - 2 * diffusionNumber D dt dx) * u j +
        diffusionNumber D dt dx * u (j + 1) := by
  simp [diffusionUpdate, diffusionSpatialOperator, diffusionNumber]
  field_simp [ne_of_gt hstep.2]
  ring

theorem combinedUpdate_of_nonnegativeVelocity
    {G : PeriodicGrid} (a D dt dx : ℝ)
    (ha : 0 ≤ a) (hstep : SignedUpwind.StepAdmissible dt dx)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    combinedUpdate a D dt dx u j =
      (SignedUpwind.courant a dt dx + diffusionNumber D dt dx) * u (j - 1) +
        (1 - SignedUpwind.courant a dt dx - 2 * diffusionNumber D dt dx) * u j +
        diffusionNumber D dt dx * u (j + 1) := by
  simp [combinedUpdate, combinedSpatialOperator, SignedUpwind.spatialOperator,
    SignedUpwind.numericalFlux, diffusionSpatialOperator, SignedUpwind.courant,
    diffusionNumber, ha, abs_of_nonneg ha]
  field_simp [ne_of_gt hstep.2]
  ring

theorem combinedUpdate_of_negativeVelocity
    {G : PeriodicGrid} (a D dt dx : ℝ)
    (ha : a < 0) (hstep : SignedUpwind.StepAdmissible dt dx)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    combinedUpdate a D dt dx u j =
      diffusionNumber D dt dx * u (j - 1) +
        (1 - SignedUpwind.courant a dt dx - 2 * diffusionNumber D dt dx) * u j +
        (SignedUpwind.courant a dt dx + diffusionNumber D dt dx) * u (j + 1) := by
  have hna : ¬ 0 ≤ a := not_le_of_gt ha
  simp [combinedUpdate, combinedSpatialOperator, SignedUpwind.spatialOperator,
    SignedUpwind.numericalFlux, diffusionSpatialOperator, SignedUpwind.courant,
    diffusionNumber, hna, abs_of_neg ha]
  field_simp [ne_of_gt hstep.2]
  ring

theorem diffusionUpdate_eq_stencil
    {G : PeriodicGrid} (D dt dx : ℝ) (hCFL : DiffusionCFL D dt dx) :
    diffusionUpdate (G := G) D dt dx =
      (diffusionStencil (G := G) D dt dx hCFL).update := by
  funext u
  funext j
  rw [diffusionUpdate_eq_affine D dt dx hCFL.1 u j]
  simp only [FixedStencil.update, diffusionStencil, shifts]
  have huniv : (Finset.univ : Finset StencilPoint) =
      {StencilPoint.left, StencilPoint.center, StencilPoint.right} := by
    ext k
    cases k <;> simp
  rw [huniv]
  simp [sub_eq_add_neg]
  ring

theorem combinedUpdate_eq_nonnegativeVelocityStencil
    {G : PeriodicGrid} (a D dt dx : ℝ)
    (ha : 0 ≤ a) (hCFL : CombinedCFL a D dt dx) :
    combinedUpdate (G := G) a D dt dx =
      (nonnegativeVelocityStencil (G := G) a D dt dx hCFL).update := by
  funext u
  funext j
  rw [combinedUpdate_of_nonnegativeVelocity a D dt dx ha hCFL.1 u j]
  simp only [FixedStencil.update, nonnegativeVelocityStencil, shifts]
  have huniv : (Finset.univ : Finset StencilPoint) =
      {StencilPoint.left, StencilPoint.center, StencilPoint.right} := by
    ext k
    cases k <;> simp
  rw [huniv]
  simp [sub_eq_add_neg]
  ring

theorem combinedUpdate_eq_negativeVelocityStencil
    {G : PeriodicGrid} (a D dt dx : ℝ)
    (ha : a < 0) (hCFL : CombinedCFL a D dt dx) :
    combinedUpdate (G := G) a D dt dx =
      (negativeVelocityStencil (G := G) a D dt dx hCFL).update := by
  funext u
  funext j
  rw [combinedUpdate_of_negativeVelocity a D dt dx ha hCFL.1 u j]
  simp only [FixedStencil.update, negativeVelocityStencil, shifts]
  have huniv : (Finset.univ : Finset StencilPoint) =
      {StencilPoint.left, StencilPoint.center, StencilPoint.right} := by
    ext k
    cases k <;> simp
  rw [huniv]
  simp [sub_eq_add_neg]
  ring

set_option linter.unusedVariables false in
theorem diffusionUpdate_zeroDiffusivity
    {G : PeriodicGrid} (dt dx : ℝ) :
    diffusionUpdate (G := G) 0 dt dx = id := by
  funext u
  funext j
  simp [diffusionUpdate, diffusionSpatialOperator]

set_option linter.unusedVariables false in
theorem diffusionUpdate_zeroTime
    {G : PeriodicGrid} (D dx : ℝ) :
    diffusionUpdate (G := G) D 0 dx = id := by
  funext u
  funext j
  simp [diffusionUpdate]

set_option linter.unusedVariables false in
theorem combinedUpdate_zeroDiffusivity
    {G : PeriodicGrid} (a dt dx : ℝ) :
    combinedUpdate (G := G) a 0 dt dx =
      SignedUpwind.update a dt dx := by
  funext u
  funext j
  simp [combinedUpdate, combinedSpatialOperator, diffusionSpatialOperator,
    SignedUpwind.update]

set_option linter.unusedVariables false in
theorem combinedUpdate_zeroVelocity
    {G : PeriodicGrid} (D dt dx : ℝ) :
    combinedUpdate (G := G) 0 D dt dx =
      diffusionUpdate D dt dx := by
  funext u
  funext j
  simp [combinedUpdate, combinedSpatialOperator, SignedUpwind.spatialOperator,
    SignedUpwind.numericalFlux, diffusionUpdate]

set_option linter.unusedVariables false in
theorem combinedUpdate_zeroTime
    {G : PeriodicGrid} (a D dx : ℝ) :
    combinedUpdate (G := G) a D 0 dx = id := by
  funext u
  funext j
  simp [combinedUpdate]

theorem combinedCFL_zeroDiffusivity_iff (a dt dx : ℝ) :
    CombinedCFL a 0 dt dx ↔ SignedUpwind.CFL a dt dx := by
  simp [CombinedCFL, diffusionNumber, SignedUpwind.CFL]

theorem combinedCFL_zeroVelocity_iff (D dt dx : ℝ) :
    CombinedCFL 0 D dt dx ↔ DiffusionCFL D dt dx := by
  simp [CombinedCFL, DiffusionCFL, SignedUpwind.courant]

theorem diffusionUpdate_orderPreserving
    {G : PeriodicGrid} (D dt dx : ℝ) (hCFL : DiffusionCFL D dt dx) :
    GridOperator.OrderPreserving (diffusionUpdate (G := G) D dt dx) := by
  rw [diffusionUpdate_eq_stencil D dt dx hCFL]
  exact FixedStencil.update_orderPreserving _

theorem diffusionUpdate_global_range
    {G : PeriodicGrid} (D dt dx : ℝ) (hCFL : DiffusionCFL D dt dx)
    (u : PeriodicGrid.State G) (lower upper : ℝ)
    (hlower : ∀ i, lower ≤ u i)
    (hupper : ∀ i, u i ≤ upper) :
    ∀ j,
      lower ≤ diffusionUpdate D dt dx u j ∧
        diffusionUpdate D dt dx u j ≤ upper := by
  rw [diffusionUpdate_eq_stencil D dt dx hCFL]
  simpa only [FixedStencil.update, FixedStencil.toStateDependent,
    StateDependentStencil.update] using
    (diffusionStencil (G := G) D dt dx hCFL).toStateDependent.update_global_range
      u lower upper hlower hupper

theorem diffusionUpdate_nonnegative
    {G : PeriodicGrid} (D dt dx : ℝ) (hCFL : DiffusionCFL D dt dx)
    (u : PeriodicGrid.State G) (hu : ∀ i, 0 ≤ u i) :
    ∀ j, 0 ≤ diffusionUpdate D dt dx u j := by
  rw [diffusionUpdate_eq_stencil D dt dx hCFL]
  simpa only [FixedStencil.update, FixedStencil.toStateDependent,
    StateDependentStencil.update] using
    (diffusionStencil (G := G) D dt dx hCFL).toStateDependent.update_nonnegative u hu

theorem diffusionUpdate_supNormNonexpansive
    {G : PeriodicGrid} (D dt dx : ℝ) (hCFL : DiffusionCFL D dt dx) :
    GridOperator.SupNormNonexpansive (diffusionUpdate (G := G) D dt dx) := by
  rw [diffusionUpdate_eq_stencil D dt dx hCFL]
  exact FixedStencil.update_supNormNonexpansive _

/-- Conservation uses the physical step domain but no diffusion CFL upper bound. -/
theorem diffusionUpdate_massPreserving
    {G : PeriodicGrid} (D dt dx : ℝ)
    (hstep : SignedUpwind.StepAdmissible dt dx) :
    GridOperator.MassPreserving (diffusionUpdate (G := G) D dt dx) := by
  intro u
  simp only [GridOperator.mass]
  calc
    ∑ j, diffusionUpdate D dt dx u j =
        ∑ j, (diffusionNumber D dt dx * u (j - 1) +
          (1 - 2 * diffusionNumber D dt dx) * u j +
          diffusionNumber D dt dx * u (j + 1)) := by
      apply Finset.sum_congr rfl
      intro j _
      exact diffusionUpdate_eq_affine D dt dx hstep u j
    _ = diffusionNumber D dt dx * ∑ j, u (j - 1) +
        (1 - 2 * diffusionNumber D dt dx) * ∑ j, u j +
        diffusionNumber D dt dx * ∑ j, u (j + 1) := by
      rw [Finset.sum_add_distrib, Finset.sum_add_distrib,
        ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum]
    _ = diffusionNumber D dt dx * ∑ j, u j +
        (1 - 2 * diffusionNumber D dt dx) * ∑ j, u j +
        diffusionNumber D dt dx * ∑ j, u j := by
      have hleft : (∑ j, u (j - 1)) = ∑ j, u j := by
        simpa [sub_eq_add_neg, shifts, ShiftFamily.shiftEquiv] using
          ((shifts G).shiftEquiv StencilPoint.left).sum_comp u
      have hright : (∑ j, u (j + 1)) = ∑ j, u j := by
        exact ((shifts G).shiftEquiv StencilPoint.right).sum_comp u
      rw [hleft, hright]
    _ = ∑ j, u j := by ring

theorem combinedUpdate_orderPreserving
    {G : PeriodicGrid} (a D dt dx : ℝ)
    (hCFL : CombinedCFL a D dt dx) :
    GridOperator.OrderPreserving (combinedUpdate (G := G) a D dt dx) := by
  by_cases ha : 0 ≤ a
  · rw [combinedUpdate_eq_nonnegativeVelocityStencil a D dt dx ha hCFL]
    exact FixedStencil.update_orderPreserving _
  · have ha' : a < 0 := lt_of_not_ge ha
    rw [combinedUpdate_eq_negativeVelocityStencil a D dt dx ha' hCFL]
    exact FixedStencil.update_orderPreserving _

theorem combinedUpdate_global_range
    {G : PeriodicGrid} (a D dt dx : ℝ)
    (hCFL : CombinedCFL a D dt dx)
    (u : PeriodicGrid.State G) (lower upper : ℝ)
    (hlower : ∀ i, lower ≤ u i)
    (hupper : ∀ i, u i ≤ upper) :
    ∀ j,
      lower ≤ combinedUpdate a D dt dx u j ∧
        combinedUpdate a D dt dx u j ≤ upper := by
  by_cases ha : 0 ≤ a
  · rw [combinedUpdate_eq_nonnegativeVelocityStencil a D dt dx ha hCFL]
    simpa only [FixedStencil.update, FixedStencil.toStateDependent,
      StateDependentStencil.update] using
      (nonnegativeVelocityStencil (G := G) a D dt dx hCFL).toStateDependent.update_global_range
        u lower upper hlower hupper
  · have ha' : a < 0 := lt_of_not_ge ha
    rw [combinedUpdate_eq_negativeVelocityStencil a D dt dx ha' hCFL]
    simpa only [FixedStencil.update, FixedStencil.toStateDependent,
      StateDependentStencil.update] using
      (negativeVelocityStencil (G := G) a D dt dx hCFL).toStateDependent.update_global_range
        u lower upper hlower hupper

theorem combinedUpdate_nonnegative
    {G : PeriodicGrid} (a D dt dx : ℝ)
    (hCFL : CombinedCFL a D dt dx)
    (u : PeriodicGrid.State G) (hu : ∀ i, 0 ≤ u i) :
    ∀ j, 0 ≤ combinedUpdate a D dt dx u j := by
  by_cases ha : 0 ≤ a
  · rw [combinedUpdate_eq_nonnegativeVelocityStencil a D dt dx ha hCFL]
    simpa only [FixedStencil.update, FixedStencil.toStateDependent,
      StateDependentStencil.update] using
      (nonnegativeVelocityStencil (G := G) a D dt dx hCFL).toStateDependent.update_nonnegative
        u hu
  · have ha' : a < 0 := lt_of_not_ge ha
    rw [combinedUpdate_eq_negativeVelocityStencil a D dt dx ha' hCFL]
    simpa only [FixedStencil.update, FixedStencil.toStateDependent,
      StateDependentStencil.update] using
      (negativeVelocityStencil (G := G) a D dt dx hCFL).toStateDependent.update_nonnegative u hu

theorem combinedUpdate_supNormNonexpansive
    {G : PeriodicGrid} (a D dt dx : ℝ)
    (hCFL : CombinedCFL a D dt dx) :
    GridOperator.SupNormNonexpansive (combinedUpdate (G := G) a D dt dx) := by
  by_cases ha : 0 ≤ a
  · rw [combinedUpdate_eq_nonnegativeVelocityStencil a D dt dx ha hCFL]
    exact FixedStencil.update_supNormNonexpansive _
  · have ha' : a < 0 := lt_of_not_ge ha
    rw [combinedUpdate_eq_negativeVelocityStencil a D dt dx ha' hCFL]
    exact FixedStencil.update_supNormNonexpansive _

/-- Conservation uses the physical step domain but no combined CFL upper bound. -/
theorem combinedUpdate_massPreserving
    {G : PeriodicGrid} (a D dt dx : ℝ)
    (hstep : SignedUpwind.StepAdmissible dt dx) :
    GridOperator.MassPreserving (combinedUpdate (G := G) a D dt dx) := by
  intro u
  have hup := SignedUpwind.update_massPreserving (G := G) a dt dx hstep u
  have hdiff := diffusionUpdate_massPreserving (G := G) D dt dx hstep u
  simp only [GridOperator.mass] at hup hdiff ⊢
  calc
    ∑ j, combinedUpdate a D dt dx u j =
        ∑ j, (SignedUpwind.update a dt dx u j +
          diffusionUpdate D dt dx u j - u j) := by
      apply Finset.sum_congr rfl
      intro j _
      simp [combinedUpdate, combinedSpatialOperator, SignedUpwind.update,
        diffusionUpdate]
      ring
    _ = ∑ j, SignedUpwind.update a dt dx u j +
        ∑ j, diffusionUpdate D dt dx u j - ∑ j, u j := by
      rw [Finset.sum_sub_distrib, Finset.sum_add_distrib]
    _ = ∑ j, u j := by rw [hup, hdiff]; ring

namespace Counterexample

def grid : PeriodicGrid :=
  ⟨2, by decide⟩

def state10 : PeriodicGrid.State grid :=
  fun j => if j = 0 then 1 else 0

/-- At `mu = 1`, the physical two-cell diffusion step leaves the unit range. -/
theorem diffusionNumberOne_breaks_range_and_positivity :
    SignedUpwind.StepAdmissible 1 1 ∧
      diffusionNumber 1 1 1 = 1 ∧
      (∀ i, 0 ≤ state10 i ∧ state10 i ≤ 1) ∧
      diffusionUpdate (G := grid) 1 1 1 state10 0 = -1 := by
  refine ⟨by norm_num [SignedUpwind.StepAdmissible], by norm_num [diffusionNumber], ?_, ?_⟩
  · intro i
    by_cases hi : i = 0 <;> simp [state10, hi]
  · have h10 : (1 : PeriodicGrid.Cell grid) ≠ 0 := by
      change (1 : ZMod 2) ≠ 0
      decide
    norm_num [diffusionUpdate, diffusionSpatialOperator, state10, grid, h10]

/-- At `|nu| + 2*mu = 3`, a mixed physical two-cell step leaves the unit range. -/
theorem combinedNumberThree_breaks_range_and_positivity :
    SignedUpwind.StepAdmissible 1 1 ∧
      SignedUpwind.courant 1 1 1 + 2 * diffusionNumber 1 1 1 = 3 ∧
      (∀ i, 0 ≤ state10 i ∧ state10 i ≤ 1) ∧
      combinedUpdate (G := grid) 1 1 1 1 state10 0 = -2 := by
  refine ⟨by norm_num [SignedUpwind.StepAdmissible],
    by norm_num [SignedUpwind.courant, diffusionNumber], ?_, ?_⟩
  · intro i
    by_cases hi : i = 0 <;> simp [state10, hi]
  · have h10 : (1 : PeriodicGrid.Cell grid) ≠ 0 := by
      change (1 : ZMod 2) ≠ 0
      decide
    norm_num [combinedUpdate, combinedSpatialOperator, SignedUpwind.spatialOperator,
      SignedUpwind.numericalFlux, diffusionSpatialOperator, state10, grid, h10]

end Counterexample

end AdvectionDiffusion

end

end CourantKernel
