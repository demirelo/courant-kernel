import CertifiedNumerics.Harten

open CertifiedNumerics
open CertifiedNumerics.Harten

noncomputable section

private def gridTwo : PeriodicGrid := ⟨2, by norm_num⟩
private def sampleState : PeriodicGrid.State gridTwo :=
  fun j => if j = 0 then 4 else 8

private theorem positiveUpwindCFL : SignedUpwind.CFL 1 1 1 := by
  norm_num [SignedUpwind.CFL, SignedUpwind.StepAdmissible, SignedUpwind.courant]

private theorem negativeUpwindCFL : SignedUpwind.CFL (-1) 1 1 := by
  norm_num [SignedUpwind.CFL, SignedUpwind.StepAdmissible, SignedUpwind.courant]

private theorem positiveCombinedCFL :
    AdvectionDiffusion.CombinedCFL (1 / 2) (1 / 4) 1 1 := by
  norm_num [AdvectionDiffusion.CombinedCFL, SignedUpwind.StepAdmissible,
    SignedUpwind.courant, AdvectionDiffusion.diffusionNumber]

private theorem negativeCombinedCFL :
    AdvectionDiffusion.CombinedCFL (-1 / 2) (1 / 4) 1 1 := by
  norm_num [AdvectionDiffusion.CombinedCFL, SignedUpwind.StepAdmissible,
    SignedUpwind.courant, AdvectionDiffusion.diffusionNumber]

example : (upwindCoefficients (G := gridTwo) 1 1 1).C sampleState 0 = 0 ∧
    (upwindCoefficients (G := gridTwo) 1 1 1).D sampleState 0 = 1 := by
  simpa [SignedUpwind.courant] using
    upwindCoefficients_of_nonnegativeVelocity (G := gridTwo) 1 1 1 (by norm_num)
      sampleState 0

example : (upwindCoefficients (G := gridTwo) (-1) 1 1).C sampleState 0 = 1 ∧
    (upwindCoefficients (G := gridTwo) (-1) 1 1).D sampleState 0 = 0 := by
  simpa [SignedUpwind.courant] using
    upwindCoefficients_of_negativeVelocity (G := gridTwo) (-1) 1 1 (by norm_num)
      sampleState 0

example : (upwindCoefficients (G := gridTwo) 0 7 3).C sampleState 0 = 0 ∧
    (upwindCoefficients (G := gridTwo) 0 7 3).D sampleState 0 = 0 :=
  upwindCoefficients_zeroVelocity 7 3 sampleState 0

example : Realizes (SignedUpwind.update (G := gridTwo) 1 1 1)
    (upwindCoefficients 1 1 1) :=
  upwindCoefficients_realize 1 1 1 (by norm_num [SignedUpwind.StepAdmissible])

example : TVD (SignedUpwind.update (G := gridTwo) 1 1 1) :=
  upwind_tvd 1 1 1 positiveUpwindCFL

example : TVD (SignedUpwind.update (G := gridTwo) (-1) 1 1) :=
  upwind_tvd (-1) 1 1 negativeUpwindCFL

example : (upwindCertificate (G := gridTwo) 1 1 1 positiveUpwindCFL).coefficients =
    upwindCoefficients 1 1 1 :=
  upwindCertificate_coefficients 1 1 1 positiveUpwindCFL

example :
    (combinedCoefficients (G := gridTwo) (1 / 2) (1 / 4) 1 1).C sampleState 0 =
        1 / 4 ∧
      (combinedCoefficients (G := gridTwo) (1 / 2) (1 / 4) 1 1).D sampleState 0 =
        3 / 4 := by
  norm_num [combinedCoefficients, SignedUpwind.courant,
    AdvectionDiffusion.diffusionNumber]

example :
    (combinedCoefficients (G := gridTwo) (-1 / 2) (1 / 4) 1 1).C sampleState 0 =
        3 / 4 ∧
      (combinedCoefficients (G := gridTwo) (-1 / 2) (1 / 4) 1 1).D sampleState 0 =
        1 / 4 := by
  norm_num [combinedCoefficients, SignedUpwind.courant,
    AdvectionDiffusion.diffusionNumber]

example :
    (combinedCoefficients (G := gridTwo) 0 (1 / 2) 1 1).C sampleState 0 = 1 / 2 ∧
      (combinedCoefficients (G := gridTwo) 0 (1 / 2) 1 1).D sampleState 0 = 1 / 2 := by
  simpa [AdvectionDiffusion.diffusionNumber] using
    combinedCoefficients_zeroVelocity (G := gridTwo) (1 / 2) 1 1 sampleState 0

example : Realizes
    (AdvectionDiffusion.combinedUpdate (G := gridTwo) (1 / 2) (1 / 4) 1 1)
    (combinedCoefficients (1 / 2) (1 / 4) 1 1) :=
  combinedCoefficients_realize (1 / 2) (1 / 4) 1 1
    (by norm_num [SignedUpwind.StepAdmissible])

example : TVD
    (AdvectionDiffusion.combinedUpdate (G := gridTwo) (1 / 2) (1 / 4) 1 1) :=
  combined_tvd (1 / 2) (1 / 4) 1 1 positiveCombinedCFL

example : TVD
    (AdvectionDiffusion.combinedUpdate (G := gridTwo) (-1 / 2) (1 / 4) 1 1) :=
  combined_tvd (-1 / 2) (1 / 4) 1 1 negativeCombinedCFL

example :
    (combinedCertificate (G := gridTwo) (1 / 2) (1 / 4) 1 1
      positiveCombinedCFL).coefficients = combinedCoefficients (1 / 2) (1 / 4) 1 1 :=
  combinedCertificate_coefficients (1 / 2) (1 / 4) 1 1 positiveCombinedCFL
