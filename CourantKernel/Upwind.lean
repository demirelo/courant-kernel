import Mathlib.Tactic.DeriveFintype
import CourantKernel.ConvexUpdate
import CourantKernel.Lanyon.LinearAdvection1D

/-!
# Signed upwind scheme — stability and mass preservation

This module certifies stability and mass preservation for the signed upwind scheme under the
CFL condition `|ν| ≤ 1` (the usual CFL condition), where `ν = a * Δt / Δx` is
`SignedUpwind.courant`.

The update is realized as a `ConvexUpdate.FixedStencil`, so it inherits its contracts, which
build on `CourantKernel/Grid.lean`.
-/

namespace CourantKernel

noncomputable section

namespace SignedUpwind

def courant (a dt dx : ℝ) : ℝ := |a| * dt / dx
def StepAdmissible (dt dx : ℝ) : Prop := 0 ≤ dt ∧ 0 < dx
def CFL (a dt dx : ℝ) : Prop :=
  StepAdmissible dt dx ∧ courant a dt dx ≤ 1
def numericalFlux (a uL uR : ℝ) : ℝ :=
  if 0 ≤ a then a * uL else a * uR
def rusanovFlux (a uL uR : ℝ) : ℝ :=
  ((1 : ℝ) / 2) * a * (uL + uR) -
    ((1 : ℝ) / 2) * |a| * (uR - uL)
def spatialOperator {G : PeriodicGrid} (a dx : ℝ) : GridOperator G :=
  fun u j =>
    -(numericalFlux a (u j) (u (j + 1)) -
        numericalFlux a (u (j - 1)) (u j)) / dx
def update {G : PeriodicGrid} (a dt dx : ℝ) : GridOperator G :=
  fun u j => u j + dt * spatialOperator a dx u j
inductive StencilPoint where
  | center
  | upwind
  deriving DecidableEq, Fintype, Nonempty
def nonnegativeVelocityShifts (G : PeriodicGrid) :
    ShiftFamily G StencilPoint :=
  ⟨fun | .center => 0 | .upwind => -1⟩
def negativeVelocityShifts (G : PeriodicGrid) :
    ShiftFamily G StencilPoint :=
  ⟨fun | .center => 0 | .upwind => 1⟩

def nonnegativeVelocityStencil {G : PeriodicGrid}
    (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    FixedStencil G StencilPoint (nonnegativeVelocityShifts G) :=
  { weight := fun
      | .center => 1 - courant a dt dx
      | .upwind => courant a dt dx
    weight_nonnegative := by
      intro k
      have hν : 0 ≤ courant a dt dx := by
        unfold courant
        exact div_nonneg
          (mul_nonneg (abs_nonneg a) hCFL.1.1)
          (le_of_lt hCFL.1.2)
      cases k with
      | center => linarith [hCFL.2]
      | upwind => exact hν
    weight_sum := by
      have huniv : (Finset.univ : Finset StencilPoint) =
          {StencilPoint.center, StencilPoint.upwind} := by
        ext k
        cases k <;> simp
      rw [huniv, Finset.sum_insert]
      · simp
      · simp }

def negativeVelocityStencil {G : PeriodicGrid}
    (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    FixedStencil G StencilPoint (negativeVelocityShifts G) :=
  { weight := fun
      | .center => 1 - courant a dt dx
      | .upwind => courant a dt dx
    weight_nonnegative := by
      intro k
      have hν : 0 ≤ courant a dt dx := by
        unfold courant
        exact div_nonneg
          (mul_nonneg (abs_nonneg a) hCFL.1.1)
          (le_of_lt hCFL.1.2)
      cases k with
      | center => linarith [hCFL.2]
      | upwind => exact hν
    weight_sum := by
      have huniv : (Finset.univ : Finset StencilPoint) =
          {StencilPoint.center, StencilPoint.upwind} := by
        ext k
        cases k <;> simp
      rw [huniv, Finset.sum_insert]
      · simp
      · simp }

theorem courant_nonnegative
    (a dt dx : ℝ) (hstep : StepAdmissible dt dx) :
    0 ≤ courant a dt dx := by
  unfold courant
  exact div_nonneg
    (mul_nonneg (abs_nonneg a) hstep.1)
    (le_of_lt hstep.2)

theorem nonnegativeVelocityStencil_weight
    {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    ∀ k, (nonnegativeVelocityStencil (G := G) a dt dx hCFL).weight k =
      match k with
      | .center => 1 - courant a dt dx
      | .upwind => courant a dt dx := by
  intro k
  cases k <;> rfl

theorem negativeVelocityStencil_weight
    {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    ∀ k, (negativeVelocityStencil (G := G) a dt dx hCFL).weight k =
      match k with
      | .center => 1 - courant a dt dx
      | .upwind => courant a dt dx := by
  intro k
  cases k <;> rfl

theorem update_of_nonnegativeVelocity
    {G : PeriodicGrid} (a dt dx : ℝ)
    (ha : 0 ≤ a) (hstep : StepAdmissible dt dx)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    update a dt dx u j =
      (1 - courant a dt dx) * u j +
        courant a dt dx * u (j - 1) := by
  simp [update, spatialOperator, numericalFlux, ha, abs_of_nonneg ha, courant]
  field_simp [ne_of_gt hstep.2]
  ring

theorem update_of_negativeVelocity
    {G : PeriodicGrid} (a dt dx : ℝ)
    (ha : a < 0) (hstep : StepAdmissible dt dx)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    update a dt dx u j =
      (1 - courant a dt dx) * u j +
        courant a dt dx * u (j + 1) := by
  have hna : ¬ 0 ≤ a := not_le_of_gt ha
  simp [update, spatialOperator, numericalFlux, hna, abs_of_neg ha, courant]
  field_simp [ne_of_gt hstep.2]
  ring

set_option linter.unusedVariables false in
theorem update_zeroVelocity
    {G : PeriodicGrid} (dt dx : ℝ) (hstep : StepAdmissible dt dx) :
    update (G := G) 0 dt dx = id := by
  funext u
  funext j
  simp [update, spatialOperator, numericalFlux]

set_option linter.unusedVariables false in
theorem update_zeroTime
    {G : PeriodicGrid} (a dx : ℝ) (hdx : 0 < dx) :
    update (G := G) a 0 dx = id := by
  funext u
  funext j
  simp [update, spatialOperator, numericalFlux]

theorem update_eq_nonnegativeVelocityStencil
    {G : PeriodicGrid} (a dt dx : ℝ)
    (ha : 0 ≤ a) (hCFL : CFL a dt dx) :
    update (G := G) a dt dx =
      (nonnegativeVelocityStencil (G := G) a dt dx hCFL).update := by
  funext u
  funext j
  rw [update_of_nonnegativeVelocity a dt dx ha hCFL.1 u j]
  simp only [FixedStencil.update, nonnegativeVelocityStencil,
    nonnegativeVelocityShifts]
  have huniv : (Finset.univ : Finset StencilPoint) =
      {StencilPoint.center, StencilPoint.upwind} := by
    ext k
    cases k <;> simp
  rw [huniv, Finset.sum_insert]
  · simp [sub_eq_add_neg]
  · simp

theorem update_eq_negativeVelocityStencil
    {G : PeriodicGrid} (a dt dx : ℝ)
    (ha : a < 0) (hCFL : CFL a dt dx) :
    update (G := G) a dt dx =
      (negativeVelocityStencil (G := G) a dt dx hCFL).update := by
  funext u
  funext j
  rw [update_of_negativeVelocity a dt dx ha hCFL.1 u j]
  simp only [FixedStencil.update, negativeVelocityStencil,
    negativeVelocityShifts]
  have huniv : (Finset.univ : Finset StencilPoint) =
      {StencilPoint.center, StencilPoint.upwind} := by
    ext k
    cases k <;> simp
  rw [huniv, Finset.sum_insert]
  · simp [sub_eq_add_neg]
  · simp

theorem update_orderPreserving
    {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    GridOperator.OrderPreserving (update (G := G) a dt dx) := by
  by_cases ha : 0 ≤ a
  · rw [update_eq_nonnegativeVelocityStencil a dt dx ha hCFL]
    exact FixedStencil.update_orderPreserving _
  · have ha' : a < 0 := lt_of_not_ge ha
    rw [update_eq_negativeVelocityStencil a dt dx ha' hCFL]
    exact FixedStencil.update_orderPreserving _

theorem update_global_range
    {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : CFL a dt dx)
    (u : PeriodicGrid.State G) (lower upper : ℝ)
    (hlower : ∀ i, lower ≤ u i)
    (hupper : ∀ i, u i ≤ upper) :
    ∀ j, lower ≤ update a dt dx u j ∧ update a dt dx u j ≤ upper := by
  by_cases ha : 0 ≤ a
  · rw [update_eq_nonnegativeVelocityStencil a dt dx ha hCFL]
    simpa only [FixedStencil.update, FixedStencil.toStateDependent,
      StateDependentStencil.update] using
      (nonnegativeVelocityStencil (G := G) a dt dx hCFL).toStateDependent.update_global_range
        u lower upper hlower hupper
  · have ha' : a < 0 := lt_of_not_ge ha
    rw [update_eq_negativeVelocityStencil a dt dx ha' hCFL]
    simpa only [FixedStencil.update, FixedStencil.toStateDependent,
      StateDependentStencil.update] using
      (negativeVelocityStencil (G := G) a dt dx hCFL).toStateDependent.update_global_range
        u lower upper hlower hupper

theorem update_nonnegative
    {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : CFL a dt dx)
    (u : PeriodicGrid.State G) (hu : ∀ i, 0 ≤ u i) :
    ∀ j, 0 ≤ update a dt dx u j := by
  by_cases ha : 0 ≤ a
  · rw [update_eq_nonnegativeVelocityStencil a dt dx ha hCFL]
    simpa only [FixedStencil.update, FixedStencil.toStateDependent,
      StateDependentStencil.update] using
      (nonnegativeVelocityStencil (G := G) a dt dx hCFL).toStateDependent.update_nonnegative u hu
  · have ha' : a < 0 := lt_of_not_ge ha
    rw [update_eq_negativeVelocityStencil a dt dx ha' hCFL]
    simpa only [FixedStencil.update, FixedStencil.toStateDependent,
      StateDependentStencil.update] using
      (negativeVelocityStencil (G := G) a dt dx hCFL).toStateDependent.update_nonnegative u hu

theorem update_supNormNonexpansive
    {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : CFL a dt dx) :
    GridOperator.SupNormNonexpansive (update (G := G) a dt dx) := by
  by_cases ha : 0 ≤ a
  · rw [update_eq_nonnegativeVelocityStencil a dt dx ha hCFL]
    exact FixedStencil.update_supNormNonexpansive _
  · have ha' : a < 0 := lt_of_not_ge ha
    rw [update_eq_negativeVelocityStencil a dt dx ha' hCFL]
    exact FixedStencil.update_supNormNonexpansive _

/-- Conservation uses the physical step domain but no CFL upper bound. -/
theorem update_massPreserving
    {G : PeriodicGrid} (a dt dx : ℝ)
    (hstep : StepAdmissible dt dx) :
    GridOperator.MassPreserving (update (G := G) a dt dx) := by
  intro u
  simp only [GridOperator.mass]
  by_cases ha : 0 ≤ a
  · calc
      ∑ j, update a dt dx u j =
          ∑ j, ((1 - courant a dt dx) * u j +
            courant a dt dx * u (j - 1)) := by
            apply Finset.sum_congr rfl
            intro j _
            exact update_of_nonnegativeVelocity a dt dx ha hstep u j
      _ = (1 - courant a dt dx) * ∑ j, u j +
          courant a dt dx * ∑ j, u (j - 1) := by
            rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
      _ = (1 - courant a dt dx) * ∑ j, u j +
          courant a dt dx * ∑ j, u j := by
            have hshift : (∑ j, u (j - 1)) = ∑ j, u j := by
              simpa [sub_eq_add_neg, nonnegativeVelocityShifts,
                ShiftFamily.shiftEquiv] using
                ((nonnegativeVelocityShifts G).shiftEquiv StencilPoint.upwind).sum_comp u
            rw [hshift]
      _ = ∑ j, u j := by ring
  · have ha' : a < 0 := lt_of_not_ge ha
    calc
      ∑ j, update a dt dx u j =
          ∑ j, ((1 - courant a dt dx) * u j +
            courant a dt dx * u (j + 1)) := by
            apply Finset.sum_congr rfl
            intro j _
            exact update_of_negativeVelocity a dt dx ha' hstep u j
      _ = (1 - courant a dt dx) * ∑ j, u j +
          courant a dt dx * ∑ j, u (j + 1) := by
            rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
      _ = (1 - courant a dt dx) * ∑ j, u j +
          courant a dt dx * ∑ j, u j := by
            have hshift : (∑ j, u (j + 1)) = ∑ j, u j := by
              exact ((negativeVelocityShifts G).shiftEquiv StencilPoint.upwind).sum_comp u
            rw [hshift]
      _ = ∑ j, u j := by ring

/-- All-velocity algebraic bridge, including `a = 0`. -/
theorem rusanovFlux_eq_numericalFlux (a uL uR : ℝ) :
    rusanovFlux a uL uR = numericalFlux a uL uR := by
  by_cases ha : 0 ≤ a
  · simp [rusanovFlux, numericalFlux, ha, abs_of_nonneg ha]
    ring
  · have ha' : a < 0 := lt_of_not_ge ha
    simp [rusanovFlux, numericalFlux, ha, abs_of_neg ha']
    ring

/-- Source-domain bridge from Lanyon's divided-by-`|a|` wave family to the Rusanov flux. -/
theorem rusanovFlux_eq_fluctuationFluxes
    (a uL uR : ℝ) (ha : a ≠ 0) :
    rusanovFlux a uL uR =
        Lanyon.LinearAdvection1D.physicalFlux a uL +
          Lanyon.LinearAdvection1D.leftFluctuation a uL uR ∧
      rusanovFlux a uL uR =
        Lanyon.LinearAdvection1D.physicalFlux a uR -
          Lanyon.LinearAdvection1D.rightFluctuation a uL uR := by
  have h_abs : 0 < |a| := abs_pos.mpr ha
  simp only [rusanovFlux, Lanyon.LinearAdvection1D.physicalFlux,
    Lanyon.LinearAdvection1D.leftFluctuation,
    Lanyon.LinearAdvection1D.rightFluctuation,
    Lanyon.LinearAdvection1D.wave1, Lanyon.LinearAdvection1D.wave2,
    Lanyon.LinearAdvection1D.speed1, Lanyon.LinearAdvection1D.speed2]
  rw [min_eq_left (le_of_lt (neg_lt_zero.mpr h_abs)),
    min_eq_right (le_of_lt h_abs),
    max_eq_right (le_of_lt (neg_lt_zero.mpr h_abs)),
    max_eq_left (le_of_lt h_abs)]
  constructor <;> field_simp <;> ring

namespace Counterexample

def grid : PeriodicGrid :=
  ⟨2, by decide⟩

def state01 : PeriodicGrid.State grid :=
  fun j => if j = 0 then 0 else 1

def state10 : PeriodicGrid.State grid :=
  fun j => if j = 0 then 1 else 0

/-- Coefficient-level extension used only to audit the lower Courant boundary. -/
def affineLeftUpdate (nu : ℝ) : GridOperator grid :=
  fun u j => (1 - nu) * u j + nu * u (j - 1)

/-- `nu < 0` is outside the physical step domain; the affine extension loses positivity there. -/
theorem negativeCourant_breaks_positivity :
    (-1 : ℝ) < 0 ∧
      (∀ i, 0 ≤ state01 i) ∧
      affineLeftUpdate (-1) state01 0 = -1 := by
  refine ⟨by norm_num, ?_, ?_⟩
  · intro i
    by_cases hi : i = 0 <;> simp [state01, hi]
  · have h10 : (1 : PeriodicGrid.Cell grid) ≠ 0 := by
      change (1 : ZMod 2) ≠ 0
      decide
    norm_num [affineLeftUpdate, state01, grid, h10]

/-- A physical two-cell step with `nu = 2` exceeds the range and can create a negative value. -/
theorem courantAboveOne_breaks_range_and_positivity :
    StepAdmissible 1 1 ∧
      courant 2 1 1 = 2 ∧
      (∀ i, 0 ≤ state01 i ∧ state01 i ≤ 1) ∧
      update (G := grid) 2 1 1 state01 0 = 2 ∧
      (∀ i, 0 ≤ state10 i) ∧
      update (G := grid) 2 1 1 state10 0 = -1 := by
  refine ⟨by norm_num [StepAdmissible], by norm_num [courant], ?_, ?_, ?_, ?_⟩
  · intro i
    by_cases hi : i = 0 <;> simp [state01, hi]
  · have h10 : (1 : PeriodicGrid.Cell grid) ≠ 0 := by
      change (1 : ZMod 2) ≠ 0
      decide
    norm_num [update, spatialOperator, numericalFlux, state01, grid, h10]
  · intro i
    by_cases hi : i = 0 <;> simp [state10, hi]
  · have h10 : (1 : PeriodicGrid.Cell grid) ≠ 0 := by
      change (1 : ZMod 2) ≠ 0
      decide
    norm_num [update, spatialOperator, numericalFlux, state10, grid, h10]

end Counterexample

end SignedUpwind

end

end CourantKernel
