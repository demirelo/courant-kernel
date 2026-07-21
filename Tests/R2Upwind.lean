import CertifiedNumerics.Upwind

open CertifiedNumerics
open CertifiedNumerics.SignedUpwind

#check @courant_nonnegative
#check @nonnegativeVelocityStencil_weight
#check @negativeVelocityStencil_weight
#check @update_of_nonnegativeVelocity
#check @update_of_negativeVelocity
#check @update_zeroVelocity
#check @update_zeroTime
#check @update_eq_nonnegativeVelocityStencil
#check @update_eq_negativeVelocityStencil

private def gridTwo : PeriodicGrid := ⟨2, by norm_num⟩

private def sampleState : PeriodicGrid.State gridTwo :=
  fun j => if j = 0 then 2 else 6

example : StepAdmissible 0 1 := by norm_num [StepAdmissible]
example : CFL 3 0 1 := by norm_num [CFL, StepAdmissible, courant]
example : CFL 2 1 2 := by norm_num [CFL, StepAdmissible, courant]

example :
    (nonnegativeVelocityShifts gridTwo).offset StencilPoint.center = 0 := rfl

example :
    (nonnegativeVelocityShifts gridTwo).offset StencilPoint.upwind = -1 := rfl

example :
    (negativeVelocityShifts gridTwo).offset StencilPoint.center = 0 := rfl

example :
    (negativeVelocityShifts gridTwo).offset StencilPoint.upwind = 1 := rfl

example :
    (nonnegativeVelocityStencil (G := gridTwo) 3 0 1
      (by norm_num [CFL, StepAdmissible, courant])).weight StencilPoint.center = 1 := by
  rw [nonnegativeVelocityStencil_weight]
  norm_num [courant]

example :
    (nonnegativeVelocityStencil (G := gridTwo) 2 1 2
      (by norm_num [CFL, StepAdmissible, courant])).weight StencilPoint.upwind = 1 := by
  rw [nonnegativeVelocityStencil_weight]
  norm_num [courant]

example : update (G := gridTwo) 2 1 2 sampleState 0 = 6 := by
  rw [update_of_nonnegativeVelocity 2 1 2 (by norm_num)
    (by norm_num [StepAdmissible])]
  have h10 : (1 : PeriodicGrid.Cell gridTwo) ≠ 0 := by decide
  norm_num [courant, sampleState, gridTwo, h10]

example : update (G := gridTwo) (-2) 1 2 sampleState 0 = 6 := by
  rw [update_of_negativeVelocity (-2) 1 2 (by norm_num)
    (by norm_num [StepAdmissible])]
  have h10 : (1 : PeriodicGrid.Cell gridTwo) ≠ 0 := by decide
  norm_num [courant, sampleState, gridTwo, h10]

example : update (G := gridTwo) 0 4 3 = id :=
  update_zeroVelocity 4 3 (by norm_num [StepAdmissible])

example : update (G := gridTwo) (-7) 0 3 = id :=
  update_zeroTime (-7) 3 (by norm_num)
