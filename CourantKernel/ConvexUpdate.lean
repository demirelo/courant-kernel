import Mathlib.LinearAlgebra.Matrix.Defs
import CourantKernel.Grid

/-!
# Convex updates — range, positivity, monotonicity, sup-norm, and conservation

This module certifies range, positivity, monotonicity, sup-norm, and conservation contracts
for convex updates: row-stochastic shifted stencils on a `PeriodicGrid`. The governing
hypothesis is convexity itself — nonnegative weights summing to one — rather than a numeric
CFL bound.

It builds on `CourantKernel/Grid.lean`.
-/

namespace CourantKernel

noncomputable section

/-- A finite family of cyclic shifts, represented by their offsets. -/
structure ShiftFamily (G : PeriodicGrid) (K : Type*) where
  offset : K → PeriodicGrid.Cell G

namespace ShiftFamily

/-- Addition by an offset is a permutation of the periodic cells. -/
def shiftEquiv {G : PeriodicGrid} {K : Type*}
    (S : ShiftFamily G K) (k : K) :
    PeriodicGrid.Cell G ≃ PeriodicGrid.Cell G :=
  Equiv.addRight (S.offset k)

end ShiftFamily

/--
A row-stochastic shifted update whose weights may depend on the complete input state and output
cell.
-/
structure StateDependentStencil
    (G : PeriodicGrid) (K : Type*) [Fintype K] [Nonempty K]
    (S : ShiftFamily G K) where
  weight : PeriodicGrid.State G → PeriodicGrid.Cell G → K → ℝ
  weight_nonnegative : ∀ u j k, 0 ≤ weight u j k
  weight_sum : ∀ u j, ∑ k, weight u j k = 1

namespace StateDependentStencil

variable {G : PeriodicGrid} {K : Type*}
variable [Fintype K] [Nonempty K]
variable {S : ShiftFamily G K}

/-- Apply a state-dependent row-stochastic shifted stencil. -/
def update (W : StateDependentStencil G K S) : GridOperator G :=
  fun u j => ∑ k, W.weight u j k * u (j + S.offset k)

/-- The coefficient matrix induced by a shifted state-dependent stencil at one input state. -/
def coefficientMatrix (W : StateDependentStencil G K S)
    (u : PeriodicGrid.State G) :
    Matrix (PeriodicGrid.Cell G) (PeriodicGrid.Cell G) ℝ :=
  fun j i => ∑ k, if j + S.offset k = i then W.weight u j k else 0

/-- Column stochasticity of the induced matrix, uniformly over input states. -/
def InducedColumnStochastic (W : StateDependentStencil G K S) : Prop :=
  ∀ u i, ∑ j, W.coefficientMatrix u j i = 1

/-- A convex update lies between any common lower and upper bounds on its sampled values. -/
theorem update_local_range
    (W : StateDependentStencil G K S)
    (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G)
    (lower upper : ℝ)
    (hlower : ∀ k, lower ≤ u (j + S.offset k))
    (hupper : ∀ k, u (j + S.offset k) ≤ upper) :
    lower ≤ W.update u j ∧ W.update u j ≤ upper := by
  constructor
  · calc
      lower = (∑ k, W.weight u j k) * lower := by rw [W.weight_sum]; simp
      _ = ∑ k, W.weight u j k * lower := by rw [Finset.sum_mul]
      _ ≤ ∑ k, W.weight u j k * u (j + S.offset k) := by
        exact Finset.sum_le_sum fun k _ =>
          mul_le_mul_of_nonneg_left (hlower k) (W.weight_nonnegative u j k)
      _ = W.update u j := rfl
  · calc
      W.update u j = ∑ k, W.weight u j k * u (j + S.offset k) := rfl
      _ ≤ ∑ k, W.weight u j k * upper := by
        exact Finset.sum_le_sum fun k _ =>
          mul_le_mul_of_nonneg_left (hupper k) (W.weight_nonnegative u j k)
      _ = (∑ k, W.weight u j k) * upper := by rw [Finset.sum_mul]
      _ = upper := by rw [W.weight_sum]; simp

/-- Global same-state lower and upper bounds are preserved pointwise. -/
theorem update_global_range
    (W : StateDependentStencil G K S)
    (u : PeriodicGrid.State G)
    (lower upper : ℝ)
    (hlower : ∀ i, lower ≤ u i)
    (hupper : ∀ i, u i ≤ upper) :
    ∀ j, lower ≤ W.update u j ∧ W.update u j ≤ upper := by
  intro j
  exact W.update_local_range u j lower upper
    (fun k => hlower (j + S.offset k))
    (fun k => hupper (j + S.offset k))

/-- Nonnegative input values give a nonnegative output. -/
theorem update_nonnegative
    (W : StateDependentStencil G K S)
    (u : PeriodicGrid.State G)
    (hu : ∀ i, 0 ≤ u i) :
    ∀ j, 0 ≤ W.update u j := by
  intro j
  apply Finset.sum_nonneg
  intro k _
  exact mul_nonneg (W.weight_nonnegative u j k) (hu (j + S.offset k))

/-- The shifted-stencil update is multiplication by its induced coefficient matrix. -/
theorem update_eq_coefficientMatrix
    (W : StateDependentStencil G K S)
    (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G) :
    W.update u j = ∑ i, W.coefficientMatrix u j i * u i := by
  simp [update, coefficientMatrix, Finset.sum_mul, Finset.sum_comm]

/-- Every induced coefficient-matrix row sums to one. -/
theorem coefficientMatrix_rowStochastic
    (W : StateDependentStencil G K S)
    (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G) :
    ∑ i, W.coefficientMatrix u j i = 1 := by
  simpa [coefficientMatrix, Finset.sum_comm] using W.weight_sum u j

/-- Induced column stochasticity is sufficient for periodic mass preservation. -/
theorem update_massPreserving_of_inducedColumnStochastic
    (W : StateDependentStencil G K S)
    (hcolumn : W.InducedColumnStochastic) :
    GridOperator.MassPreserving W.update := by
  intro u
  simp only [GridOperator.mass]
  calc
    ∑ j, W.update u j = ∑ j, ∑ i, W.coefficientMatrix u j i * u i := by
      apply Finset.sum_congr rfl
      intro j _
      exact W.update_eq_coefficientMatrix u j
    _ = ∑ i, ∑ j, W.coefficientMatrix u j i * u i := Finset.sum_comm
    _ = ∑ i, (∑ j, W.coefficientMatrix u j i) * u i := by
      apply Finset.sum_congr rfl
      intro i _
      rw [Finset.sum_mul]
    _ = ∑ i, u i := by
      apply Finset.sum_congr rfl
      intro i _
      rw [hcolumn u i]
      simp

end StateDependentStencil

/-- A row-stochastic shifted update with weights fixed independently of the state and cell. -/
structure FixedStencil
    (G : PeriodicGrid) (K : Type*) [Fintype K] [Nonempty K]
    (S : ShiftFamily G K) where
  weight : K → ℝ
  weight_nonnegative : ∀ k, 0 ≤ weight k
  weight_sum : ∑ k, weight k = 1

namespace FixedStencil

variable {G : PeriodicGrid} {K : Type*}
variable [Fintype K] [Nonempty K]
variable {S : ShiftFamily G K}

/-- Apply a fixed row-stochastic shifted stencil. -/
def update (A : FixedStencil G K S) : GridOperator G :=
  fun u j => ∑ k, A.weight k * u (j + S.offset k)

/-- Regard fixed weights as a state-dependent stencil that ignores its state and cell inputs. -/
def toStateDependent (A : FixedStencil G K S) :
    StateDependentStencil G K S where
  weight := fun _ _ k => A.weight k
  weight_nonnegative := fun _ _ k => A.weight_nonnegative k
  weight_sum := fun _ _ => A.weight_sum

/-- Fixed nonnegative stencil weights make the update order preserving. -/
theorem update_orderPreserving (A : FixedStencil G K S) :
    GridOperator.OrderPreserving A.update := by
  intro u v huv j
  apply Finset.sum_le_sum
  intro k _
  exact mul_le_mul_of_nonneg_left (huv (j + S.offset k)) (A.weight_nonnegative k)

/-- A fixed row-stochastic stencil commutes with addition of a constant state. -/
theorem update_translationEquivariant (A : FixedStencil G K S) :
    GridOperator.TranslationEquivariant A.update := by
  intro u c
  funext j
  simp only [update, GridOperator.translate, mul_add, Finset.sum_add_distrib]
  rw [← Finset.sum_mul, A.weight_sum, one_mul]

/-- Every fixed row-stochastic shifted stencil is sup-norm nonexpansive. -/
theorem update_supNormNonexpansive (A : FixedStencil G K S) :
    GridOperator.SupNormNonexpansive A.update :=
  GridOperator.supNormNonexpansive_of_orderPreserving_of_translationEquivariant
    A.update A.update_orderPreserving A.update_translationEquivariant

/-- Cyclic shifts and fixed row-stochastic weights preserve periodic discrete mass. -/
theorem update_massPreserving (A : FixedStencil G K S) :
    GridOperator.MassPreserving A.update := by
  intro u
  simp only [GridOperator.mass, update]
  calc
    ∑ j, ∑ k, A.weight k * u (j + S.offset k) =
        ∑ k, ∑ j, A.weight k * u (j + S.offset k) := Finset.sum_comm
    _ = ∑ k, A.weight k * ∑ j, u j := by
      apply Finset.sum_congr rfl
      intro k _
      calc
        ∑ j, A.weight k * u (j + S.offset k) =
            A.weight k * ∑ j, u (j + S.offset k) := by rw [Finset.mul_sum]
        _ = A.weight k * ∑ j, u j := by
          have hshift : (∑ j, u (j + S.offset k)) = ∑ j, u j := by
            change (∑ j, u ((S.shiftEquiv k) j)) = ∑ j, u j
            exact (S.shiftEquiv k).sum_comp u
          rw [hshift]
    _ = (∑ k, A.weight k) * ∑ j, u j := by rw [Finset.sum_mul]
    _ = ∑ j, u j := by rw [A.weight_sum]; simp

end FixedStencil

namespace StateDependentNegativeControl

/-- The smallest nontrivial periodic grid used by the state-dependence counterexample. -/
def grid : PeriodicGrid :=
  ⟨2, Nat.zero_lt_succ 1⟩

/-- The identity and one-cell cyclic shifts on the two-cell grid. -/
def shifts : ShiftFamily grid Bool :=
  ⟨fun k => if k then 1 else 0⟩

/-- Select the current cell when it is positive and the neighboring cell otherwise. -/
def switchingWeight
    (u : PeriodicGrid.State grid)
    (j : PeriodicGrid.Cell grid)
    (k : Bool) : ℝ :=
  if 0 < u j then (if k then 0 else 1) else (if k then 1 else 0)

/-- The extensional contract identifying the concrete switching stencil. -/
def IsSwitchingStencil
    (W : StateDependentStencil grid Bool shifts) : Prop :=
  ∀ u j k, W.weight u j k = switchingWeight u j k

private def switchingStencil : StateDependentStencil grid Bool shifts where
  weight := switchingWeight
  weight_nonnegative := by
    intro u j k
    simp only [switchingWeight]
    split <;> split <;> norm_num
  weight_sum := by
    intro u j
    simp [switchingWeight]

/--
State-dependent convex weights preserve same-state ranges but need not preserve the stronger fixed
stencil contracts.  One two-cell switching stencil violates all four contracts.
-/
theorem exists_switchingStencil_with_contract_failures :
    ∃ W : StateDependentStencil grid Bool shifts,
      IsSwitchingStencil W ∧
      ¬ GridOperator.OrderPreserving W.update ∧
      ¬ GridOperator.TranslationEquivariant W.update ∧
      ¬ GridOperator.SupNormNonexpansive W.update ∧
      ¬ GridOperator.MassPreserving W.update := by
  let u : PeriodicGrid.State grid := fun j => if j = 0 then 0 else 2
  let v : PeriodicGrid.State grid := fun j => if j = 0 then (1 / 2 : ℝ) else 2
  have h10 : (1 : PeriodicGrid.Cell grid) ≠ 0 := by decide
  have h11 : (1 + 1 : PeriodicGrid.Cell grid) = 0 := by decide
  refine ⟨switchingStencil, ?_, ?_, ?_, ?_, ?_⟩
  · intro u' j k
    rfl
  · intro horder
    have huv : ∀ i, u i ≤ v i := by
      intro i
      by_cases hi : i = 0 <;> simp [u, v, hi]
    have h := horder huv (0 : PeriodicGrid.Cell grid)
    simp [StateDependentStencil.update, switchingStencil, switchingWeight,
      shifts, u, v, h10] at h
    norm_num at h
  · intro htranslation
    have h := congrFun (htranslation u 1) (0 : PeriodicGrid.Cell grid)
    simp [StateDependentStencil.update, switchingStencil, switchingWeight,
      shifts, u, GridOperator.translate, h10] at h
  · intro hnonexpansive
    have hcontract := hnonexpansive u v
    change ‖switchingStencil.update u - switchingStencil.update v‖ ≤ ‖u - v‖ at hcontract
    have houtput : (3 / 2 : ℝ) ≤
        ‖switchingStencil.update u - switchingStencil.update v‖ := by
      have hcoord := norm_le_pi_norm
        (f := switchingStencil.update u - switchingStencil.update v)
        (0 : PeriodicGrid.Cell grid)
      norm_num [StateDependentStencil.update, switchingStencil, switchingWeight,
        shifts, u, v, h10, Real.norm_eq_abs] at hcoord ⊢
      exact hcoord
    have hinput : ‖u - v‖ ≤ (1 / 2 : ℝ) := by
      apply (pi_norm_le_iff_of_nonneg (by norm_num)).2
      intro i
      rw [Real.norm_eq_abs]
      simp only [Pi.sub_apply]
      by_cases hi : i = 0 <;> simp [u, v, hi]
    linarith
  · intro hmass
    have h := hmass u
    simp only [GridOperator.mass] at h
    have huniv : (Finset.univ : Finset (PeriodicGrid.Cell grid)) = {0, 1} := by
      decide
    rw [huniv] at h
    have h01 : (0 : PeriodicGrid.Cell grid) ≠ 1 := Ne.symm h10
    simp [Finset.sum_insert, h01] at h
    have hupdate0 : switchingStencil.update u (0 : PeriodicGrid.Cell grid) = 2 := by
      simp [StateDependentStencil.update, switchingStencil, switchingWeight,
        shifts, u, h10]
    have hupdate1 : switchingStencil.update u (1 : PeriodicGrid.Cell grid) = 2 := by
      simp [StateDependentStencil.update, switchingStencil, switchingWeight,
        shifts, u, h10, h11]
    have hu0 : u (0 : PeriodicGrid.Cell grid) = 0 := by simp [u]
    have hu1 : u (1 : PeriodicGrid.Cell grid) = 2 := by simp [u, h10]
    rw [hupdate0, hupdate1, hu0, hu1] at h
    norm_num at h

end StateDependentNegativeControl

end


end CourantKernel
