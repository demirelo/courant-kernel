import CertifiedNumerics.ConvexUpdate

open CertifiedNumerics
open scoped BigOperators

noncomputable section

#check @GridOperator.supNormNonexpansive_of_orderPreserving_of_translationEquivariant
#check @StateDependentStencil.update_eq_coefficientMatrix
#check @StateDependentStencil.coefficientMatrix_rowStochastic
#check @StateDependentStencil.update_massPreserving_of_inducedColumnStochastic
#check @FixedStencil.update_orderPreserving
#check @FixedStencil.update_translationEquivariant
#check @FixedStencil.update_supNormNonexpansive
#check @FixedStencil.update_massPreserving
#check StateDependentNegativeControl.exists_switchingStencil_with_contract_failures

private def gridTwo : PeriodicGrid := ⟨2, by norm_num⟩

private def neighboringShifts : ShiftFamily gridTwo Bool :=
  ⟨fun k => if k then 1 else 0⟩

private def averagingStencil : FixedStencil gridTwo Bool neighboringShifts where
  weight := fun _ => 1 / 2
  weight_nonnegative := by intro; norm_num
  weight_sum := by norm_num

private def sampleState : PeriodicGrid.State gridTwo :=
  fun j => if j = 0 then 2 else 6

example : averagingStencil.update sampleState 0 = 4 := by
  have h10 : (1 : PeriodicGrid.Cell gridTwo) ≠ 0 := by decide
  norm_num [FixedStencil.update, averagingStencil, neighboringShifts, sampleState, h10]

example : averagingStencil.update sampleState 1 = 4 := by
  have h10 : (1 : PeriodicGrid.Cell gridTwo) ≠ 0 := by decide
  have h11 : (1 + 1 : PeriodicGrid.Cell gridTwo) = 0 := by decide
  norm_num [FixedStencil.update, averagingStencil, neighboringShifts, sampleState, h10, h11]

example : GridOperator.OrderPreserving averagingStencil.update :=
  averagingStencil.update_orderPreserving

example : GridOperator.TranslationEquivariant averagingStencil.update :=
  averagingStencil.update_translationEquivariant

example : GridOperator.SupNormNonexpansive averagingStencil.update :=
  averagingStencil.update_supNormNonexpansive

example : GridOperator.MassPreserving averagingStencil.update :=
  averagingStencil.update_massPreserving

private def gridOne : PeriodicGrid := ⟨1, by norm_num⟩
private def identityShift : ShiftFamily gridOne Unit := ⟨fun _ => 0⟩

private def oneCellStencil : StateDependentStencil gridOne Unit identityShift where
  weight := fun _ _ _ => 1
  weight_nonnegative := by simp
  weight_sum := by simp

example : oneCellStencil.InducedColumnStochastic := by
  intro u i
  simp [StateDependentStencil.coefficientMatrix, oneCellStencil, identityShift]

example : GridOperator.MassPreserving oneCellStencil.update :=
  oneCellStencil.update_massPreserving_of_inducedColumnStochastic (by
    intro u i
    simp [StateDependentStencil.coefficientMatrix, oneCellStencil, identityShift])

example :
    ∃ W : StateDependentStencil StateDependentNegativeControl.grid Bool
        StateDependentNegativeControl.shifts,
      StateDependentNegativeControl.IsSwitchingStencil W ∧
      ¬ GridOperator.OrderPreserving W.update ∧
      ¬ GridOperator.TranslationEquivariant W.update ∧
      ¬ GridOperator.SupNormNonexpansive W.update ∧
      ¬ GridOperator.MassPreserving W.update :=
  StateDependentNegativeControl.exists_switchingStencil_with_contract_failures
