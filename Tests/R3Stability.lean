import CertifiedNumerics.AdvectionDiffusion

open CertifiedNumerics
open CertifiedNumerics.AdvectionDiffusion

#check @diffusionUpdate_orderPreserving
#check @diffusionUpdate_global_range
#check @diffusionUpdate_nonnegative
#check @diffusionUpdate_supNormNonexpansive
#check @diffusionUpdate_massPreserving
#check @combinedUpdate_orderPreserving
#check @combinedUpdate_global_range
#check @combinedUpdate_nonnegative
#check @combinedUpdate_supNormNonexpansive
#check @combinedUpdate_massPreserving

private def gridOne : PeriodicGrid := ⟨1, by norm_num⟩
private def gridTwo : PeriodicGrid := ⟨2, by norm_num⟩

private def boundedState : PeriodicGrid.State gridTwo :=
  fun j => if j = 0 then 2 else 6

private def constantState : PeriodicGrid.State gridTwo :=
  fun _ => 5

private theorem endpointDiffusionCFL : DiffusionCFL 1 (1 / 2) 1 := by
  norm_num [DiffusionCFL, SignedUpwind.StepAdmissible, diffusionNumber]

private theorem endpointCombinedCFL : CombinedCFL (1 / 2) (1 / 4) 1 1 := by
  norm_num [CombinedCFL, SignedUpwind.StepAdmissible, SignedUpwind.courant,
    diffusionNumber]

example : GridOperator.OrderPreserving (diffusionUpdate (G := gridTwo) 1 (1 / 2) 1) :=
  diffusionUpdate_orderPreserving 1 (1 / 2) 1 endpointDiffusionCFL

example : GridOperator.SupNormNonexpansive (diffusionUpdate (G := gridTwo) 1 (1 / 2) 1) :=
  diffusionUpdate_supNormNonexpansive 1 (1 / 2) 1 endpointDiffusionCFL

example : GridOperator.MassPreserving (diffusionUpdate (G := gridTwo) 7 3 2) :=
  diffusionUpdate_massPreserving 7 3 2 (by norm_num [SignedUpwind.StepAdmissible])

example : ∀ j, 2 ≤ diffusionUpdate 1 (1 / 2) 1 boundedState j ∧
    diffusionUpdate 1 (1 / 2) 1 boundedState j ≤ 6 :=
  diffusionUpdate_global_range 1 (1 / 2) 1 endpointDiffusionCFL boundedState 2 6
    (by intro i; by_cases hi : i = 0 <;> norm_num [boundedState, hi])
    (by intro i; by_cases hi : i = 0 <;> norm_num [boundedState, hi])

example : ∀ j, 0 ≤ diffusionUpdate 1 (1 / 2) 1 boundedState j :=
  diffusionUpdate_nonnegative 1 (1 / 2) 1 endpointDiffusionCFL boundedState
    (by intro i; by_cases hi : i = 0 <;> simp [boundedState, hi])

example : GridOperator.OrderPreserving
    (combinedUpdate (G := gridTwo) (1 / 2) (1 / 4) 1 1) :=
  combinedUpdate_orderPreserving (1 / 2) (1 / 4) 1 1 endpointCombinedCFL

example : GridOperator.SupNormNonexpansive
    (combinedUpdate (G := gridTwo) (1 / 2) (1 / 4) 1 1) :=
  combinedUpdate_supNormNonexpansive (1 / 2) (1 / 4) 1 1 endpointCombinedCFL

example : GridOperator.MassPreserving (combinedUpdate (G := gridTwo) 5 7 3 2) :=
  combinedUpdate_massPreserving 5 7 3 2 (by norm_num [SignedUpwind.StepAdmissible])

example : ∀ j, 2 ≤ combinedUpdate (1 / 2) (1 / 4) 1 1 boundedState j ∧
    combinedUpdate (1 / 2) (1 / 4) 1 1 boundedState j ≤ 6 :=
  combinedUpdate_global_range (1 / 2) (1 / 4) 1 1 endpointCombinedCFL
    boundedState 2 6
    (by intro i; by_cases hi : i = 0 <;> norm_num [boundedState, hi])
    (by intro i; by_cases hi : i = 0 <;> norm_num [boundedState, hi])

example : ∀ j, 0 ≤ combinedUpdate (1 / 2) (1 / 4) 1 1 boundedState j :=
  combinedUpdate_nonnegative (1 / 2) (1 / 4) 1 1 endpointCombinedCFL boundedState
    (by intro i; by_cases hi : i = 0 <;> simp [boundedState, hi])

-- Constant-state preservation is exercised separately from one-cell cyclic collapse.
example : diffusionUpdate (G := gridTwo) 1 (1 / 2) 1 constantState = constantState := by
  funext j
  rw [diffusionUpdate_eq_affine 1 (1 / 2) 1
    (by norm_num [SignedUpwind.StepAdmissible])]
  norm_num [diffusionNumber, constantState]

example : combinedUpdate (G := gridTwo) (-1 / 2) (1 / 4) 1 1 constantState =
    constantState := by
  funext j
  rw [combinedUpdate_of_negativeVelocity (-1 / 2) (1 / 4) 1 1
    (by norm_num) (by norm_num [SignedUpwind.StepAdmissible])]
  norm_num [SignedUpwind.courant, diffusionNumber, constantState]

example (u : PeriodicGrid.State gridOne) :
    combinedUpdate (G := gridOne) (-1 / 2) (1 / 4) 1 1 u 0 = u 0 := by
  rw [combinedUpdate_of_negativeVelocity (-1 / 2) (1 / 4) 1 1
    (by norm_num) (by norm_num [SignedUpwind.StepAdmissible])]
  have hcycleLeft : (0 - 1 : PeriodicGrid.Cell gridOne) = 0 := by decide
  have hcycleRight : (0 + 1 : PeriodicGrid.Cell gridOne) = 0 := by decide
  rw [hcycleLeft, hcycleRight]
  ring
