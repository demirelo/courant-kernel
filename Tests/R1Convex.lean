import CertifiedNumerics.ConvexUpdate

open CertifiedNumerics
open scoped BigOperators

#check @StateDependentStencil.update_local_range
#check @StateDependentStencil.update_global_range
#check @StateDependentStencil.update_nonnegative

private def oneGrid : PeriodicGrid := ⟨1, by norm_num⟩
private def oneShift : ShiftFamily oneGrid Unit := ⟨fun _ => 0⟩

private def oneStencil : StateDependentStencil oneGrid Unit oneShift where
  weight := fun _ _ _ => 1
  weight_nonnegative := by simp
  weight_sum := by simp

private def oneState : PeriodicGrid.State oneGrid := fun _ => 3

example : oneStencil.update oneState 0 = 3 := by
  simp [StateDependentStencil.update, oneStencil, oneState]

example : 2 ≤ oneStencil.update oneState 0 ∧ oneStencil.update oneState 0 ≤ 4 := by
  exact oneStencil.update_local_range oneState 0 2 4
    (by intro; norm_num [oneState])
    (by intro; norm_num [oneState])

example : ∀ j, 0 ≤ oneStencil.update oneState j := by
  exact oneStencil.update_nonnegative oneState (by simp [oneState])
