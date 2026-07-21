import CertifiedNumerics.AdvectionDiffusion

open CertifiedNumerics
open CertifiedNumerics.AdvectionDiffusion

#check @CombinedCFL
#check @combinedSpatialOperator
#check @combinedUpdate
#check @nonnegativeVelocityStencil_weight
#check @negativeVelocityStencil_weight
#check @combinedUpdate_of_nonnegativeVelocity
#check @combinedUpdate_of_negativeVelocity
#check @combinedUpdate_eq_nonnegativeVelocityStencil
#check @combinedUpdate_eq_negativeVelocityStencil
#check @combinedUpdate_zeroDiffusivity
#check @combinedUpdate_zeroVelocity
#check @combinedUpdate_zeroTime
#check @combinedCFL_zeroDiffusivity_iff
#check @combinedCFL_zeroVelocity_iff

private def gridTwo : PeriodicGrid := ⟨2, by norm_num⟩
private def gridThree : PeriodicGrid := ⟨3, by norm_num⟩

private def orientationState : PeriodicGrid.State gridThree :=
  fun j => if j = 0 then 10 else if j = 1 then 20 else 30

private theorem endpointCombinedCFL : CombinedCFL (1 / 2) (1 / 4) 1 1 := by
  norm_num [CombinedCFL, SignedUpwind.StepAdmissible, SignedUpwind.courant,
    diffusionNumber]

private theorem negativeEndpointCombinedCFL : CombinedCFL (-1 / 2) (1 / 4) 1 1 := by
  norm_num [CombinedCFL, SignedUpwind.StepAdmissible, SignedUpwind.courant,
    diffusionNumber, abs_of_nonneg, abs_of_nonpos]

example {G : PeriodicGrid} (a D dx : ℝ) (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G) :
    combinedSpatialOperator a D dx u j =
      SignedUpwind.spatialOperator a dx u j + diffusionSpatialOperator D dx u j := rfl

example :
    (nonnegativeVelocityStencil (G := gridTwo) (1 / 2) (1 / 4) 1 1
      endpointCombinedCFL).weight StencilPoint.left = 3 / 4 := by
  rw [nonnegativeVelocityStencil_weight]
  norm_num [SignedUpwind.courant, diffusionNumber]

example : combinedUpdate (G := gridThree) (1 / 2) (1 / 4) 1 1
    orientationState 0 = 55 / 2 := by
  rw [combinedUpdate_of_nonnegativeVelocity (1 / 2) (1 / 4) 1 1
    (by norm_num) (by norm_num [SignedUpwind.StepAdmissible])]
  have hleft : (0 - 1 : PeriodicGrid.Cell gridThree) = 2 := by decide
  have hright : (0 + 1 : PeriodicGrid.Cell gridThree) = 1 := by decide
  have h20 : (2 : PeriodicGrid.Cell gridThree) ≠ 0 := by decide
  have h21 : (2 : PeriodicGrid.Cell gridThree) ≠ 1 := by decide
  have h10 : (1 : PeriodicGrid.Cell gridThree) ≠ 0 := by decide
  rw [hleft, hright]
  norm_num [SignedUpwind.courant, diffusionNumber, orientationState, h20, h21, h10]

example : combinedUpdate (G := gridThree) (-1 / 2) (1 / 4) 1 1
    orientationState 0 = 45 / 2 := by
  rw [combinedUpdate_of_negativeVelocity (-1 / 2) (1 / 4) 1 1
    (by norm_num) (by norm_num [SignedUpwind.StepAdmissible])]
  have hleft : (0 - 1 : PeriodicGrid.Cell gridThree) = 2 := by decide
  have hright : (0 + 1 : PeriodicGrid.Cell gridThree) = 1 := by decide
  have h20 : (2 : PeriodicGrid.Cell gridThree) ≠ 0 := by decide
  have h21 : (2 : PeriodicGrid.Cell gridThree) ≠ 1 := by decide
  have h10 : (1 : PeriodicGrid.Cell gridThree) ≠ 0 := by decide
  rw [hleft, hright]
  norm_num [SignedUpwind.courant, diffusionNumber, orientationState, h20, h21, h10]

example : combinedUpdate (G := gridTwo) (1 / 2) (1 / 4) 1 1 =
    (nonnegativeVelocityStencil (G := gridTwo) (1 / 2) (1 / 4) 1 1
      endpointCombinedCFL).update :=
  combinedUpdate_eq_nonnegativeVelocityStencil (1 / 2) (1 / 4) 1 1
    (by norm_num) endpointCombinedCFL

example : combinedUpdate (G := gridTwo) (-1 / 2) (1 / 4) 1 1 =
    (negativeVelocityStencil (G := gridTwo) (-1 / 2) (1 / 4) 1 1
      negativeEndpointCombinedCFL).update :=
  combinedUpdate_eq_negativeVelocityStencil (-1 / 2) (1 / 4) 1 1
    (by norm_num) negativeEndpointCombinedCFL

example :
    (nonnegativeVelocityStencil (G := gridTwo) (1 / 2) (1 / 4) 1 1
      endpointCombinedCFL).weight StencilPoint.center = 0 := by
  rw [nonnegativeVelocityStencil_weight]
  norm_num [SignedUpwind.courant, diffusionNumber]

example :
    (nonnegativeVelocityStencil (G := gridTwo) (1 / 2) (1 / 4) 1 1
      endpointCombinedCFL).weight StencilPoint.right = 1 / 4 := by
  rw [nonnegativeVelocityStencil_weight]
  norm_num [SignedUpwind.courant, diffusionNumber]

example :
    (negativeVelocityStencil (G := gridTwo) (-1 / 2) (1 / 4) 1 1
      negativeEndpointCombinedCFL).weight StencilPoint.left = 1 / 4 := by
  rw [negativeVelocityStencil_weight]
  norm_num [SignedUpwind.courant, diffusionNumber]

example :
    (negativeVelocityStencil (G := gridTwo) (-1 / 2) (1 / 4) 1 1
      negativeEndpointCombinedCFL).weight StencilPoint.center = 0 := by
  rw [negativeVelocityStencil_weight]
  norm_num [SignedUpwind.courant, diffusionNumber]

example :
    (negativeVelocityStencil (G := gridTwo) (-1 / 2) (1 / 4) 1 1
      negativeEndpointCombinedCFL).weight StencilPoint.right = 3 / 4 := by
  rw [negativeVelocityStencil_weight]
  norm_num [SignedUpwind.courant, diffusionNumber]

example : combinedUpdate (G := gridTwo) 3 0 2 5 = SignedUpwind.update 3 2 5 :=
  combinedUpdate_zeroDiffusivity 3 2 5

example : combinedUpdate (G := gridTwo) 0 7 2 5 = diffusionUpdate 7 2 5 :=
  combinedUpdate_zeroVelocity 7 2 5

example : combinedUpdate (G := gridTwo) 3 7 0 5 = id :=
  combinedUpdate_zeroTime 3 7 5

example : CombinedCFL 2 0 1 2 ↔ SignedUpwind.CFL 2 1 2 :=
  combinedCFL_zeroDiffusivity_iff 2 1 2

example : CombinedCFL 0 1 (1 / 2) 1 ↔ DiffusionCFL 1 (1 / 2) 1 :=
  combinedCFL_zeroVelocity_iff 1 (1 / 2) 1
