import CertifiedNumerics.AdvectionDiffusion

open CertifiedNumerics
open CertifiedNumerics.AdvectionDiffusion

#check @diffusionNumber
#check @DiffusionCFL
#check @diffusionSpatialOperator
#check @diffusionUpdate
#check @diffusionStencil_weight
#check @diffusionUpdate_eq_affine
#check @diffusionUpdate_eq_stencil
#check @diffusionUpdate_zeroDiffusivity
#check @diffusionUpdate_zeroTime

private def gridTwo : PeriodicGrid := ⟨2, by norm_num⟩
private def gridThree : PeriodicGrid := ⟨3, by norm_num⟩

private def sampleState : PeriodicGrid.State gridTwo :=
  fun j => if j = 0 then 2 else 6

private def orientationState : PeriodicGrid.State gridThree :=
  fun j => if j = 0 then 10 else if j = 1 then 20 else 30

private theorem endpointDiffusionCFL : DiffusionCFL 1 (1 / 2) 1 := by
  norm_num [DiffusionCFL, SignedUpwind.StepAdmissible, diffusionNumber]

example : diffusionNumber 1 (1 / 2) 1 = 1 / 2 := by
  norm_num [diffusionNumber]

example (D dt dx : ℝ) : diffusionNumber D dt dx = D * dt / dx ^ 2 := rfl

example {G : PeriodicGrid} (D dx : ℝ) (u : PeriodicGrid.State G)
    (j : PeriodicGrid.Cell G) :
    diffusionSpatialOperator D dx u j =
      D * (u (j + 1) - 2 * u j + u (j - 1)) / dx ^ 2 := rfl

example : (shifts gridTwo).offset StencilPoint.left = -1 := rfl
example : (shifts gridTwo).offset StencilPoint.center = 0 := rfl
example : (shifts gridTwo).offset StencilPoint.right = 1 := rfl

example :
    (diffusionStencil (G := gridTwo) 1 (1 / 2) 1 endpointDiffusionCFL).weight
        StencilPoint.left = 1 / 2 := by
  rw [diffusionStencil_weight]
  norm_num [diffusionNumber]

example :
    (diffusionStencil (G := gridTwo) 1 (1 / 2) 1 endpointDiffusionCFL).weight
        StencilPoint.center = 0 := by
  rw [diffusionStencil_weight]
  norm_num [diffusionNumber]

example :
    (diffusionStencil (G := gridTwo) 1 (1 / 2) 1 endpointDiffusionCFL).weight
        StencilPoint.right = 1 / 2 := by
  rw [diffusionStencil_weight]
  norm_num [diffusionNumber]

example : diffusionUpdate (G := gridTwo) 1 (1 / 2) 1 sampleState 0 = 6 := by
  rw [diffusionUpdate_eq_affine 1 (1 / 2) 1
    (by norm_num [SignedUpwind.StepAdmissible])]
  have h10 : (1 : PeriodicGrid.Cell gridTwo) ≠ 0 := by decide
  norm_num [diffusionNumber, sampleState, gridTwo, h10]

example : diffusionUpdate (G := gridThree) 1 1 2 orientationState 0 = 35 / 2 := by
  rw [diffusionUpdate_eq_affine 1 1 2
    (by norm_num [SignedUpwind.StepAdmissible])]
  have hleft : (0 - 1 : PeriodicGrid.Cell gridThree) = 2 := by decide
  have hright : (0 + 1 : PeriodicGrid.Cell gridThree) = 1 := by decide
  have h20 : (2 : PeriodicGrid.Cell gridThree) ≠ 0 := by decide
  have h21 : (2 : PeriodicGrid.Cell gridThree) ≠ 1 := by decide
  have h10 : (1 : PeriodicGrid.Cell gridThree) ≠ 0 := by decide
  rw [hleft, hright]
  norm_num [diffusionNumber, orientationState, h20, h21, h10]

example : diffusionUpdate (G := gridTwo) 1 (1 / 2) 1 =
    (diffusionStencil (G := gridTwo) 1 (1 / 2) 1 endpointDiffusionCFL).update :=
  diffusionUpdate_eq_stencil 1 (1 / 2) 1 endpointDiffusionCFL

example : diffusionUpdate (G := gridTwo) 0 3 2 = id :=
  diffusionUpdate_zeroDiffusivity 3 2

example : diffusionUpdate (G := gridTwo) 7 0 2 = id :=
  diffusionUpdate_zeroTime 7 2
