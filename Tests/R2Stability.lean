import CertifiedNumerics.Upwind

open CertifiedNumerics
open CertifiedNumerics.SignedUpwind

#check @update_orderPreserving
#check @update_global_range
#check @update_nonnegative
#check @update_supNormNonexpansive
#check @update_massPreserving

private def gridOne : PeriodicGrid := ⟨1, by norm_num⟩
private def gridTwo : PeriodicGrid := ⟨2, by norm_num⟩

private def boundedState : PeriodicGrid.State gridTwo :=
  fun j => if j = 0 then 2 else 6

private def constantState (c : ℝ) : PeriodicGrid.State gridTwo :=
  fun _ => c

private theorem unitCFL : CFL 1 1 1 := by
  norm_num [CFL, StepAdmissible, courant]

example : GridOperator.OrderPreserving (update (G := gridTwo) 1 1 1) :=
  update_orderPreserving 1 1 1 unitCFL

example : GridOperator.SupNormNonexpansive (update (G := gridTwo) 1 1 1) :=
  update_supNormNonexpansive 1 1 1 unitCFL

example : GridOperator.MassPreserving (update (G := gridTwo) 7 3 2) :=
  update_massPreserving 7 3 2 (by norm_num [StepAdmissible])

example : ∀ j, 2 ≤ update 1 1 1 boundedState j ∧ update 1 1 1 boundedState j ≤ 6 :=
  update_global_range 1 1 1 unitCFL boundedState 2 6
    (by intro i; by_cases hi : i = 0 <;> norm_num [boundedState, hi])
    (by intro i; by_cases hi : i = 0 <;> norm_num [boundedState, hi])

example : ∀ j, 0 ≤ update 1 1 1 boundedState j :=
  update_nonnegative 1 1 1 unitCFL boundedState
    (by intro i; by_cases hi : i = 0 <;> simp [boundedState, hi])

example : update (G := gridTwo) 3 1 3 (constantState 7) = constantState 7 := by
  funext j
  rw [update_of_nonnegativeVelocity 3 1 3 (by norm_num)
    (by norm_num [StepAdmissible])]
  norm_num [courant, constantState]

example (u : PeriodicGrid.State gridOne) : update (G := gridOne) (-5) 2 3 u 0 = u 0 := by
  rw [update_of_negativeVelocity (-5) 2 3 (by norm_num)
    (by norm_num [StepAdmissible])]
  have hcycle : (0 + 1 : PeriodicGrid.Cell gridOne) = 0 := by decide
  rw [hcycle]
  ring
