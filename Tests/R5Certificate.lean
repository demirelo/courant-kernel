import CertifiedNumerics.Minmod

open CertifiedNumerics
open CertifiedNumerics.Minmod

noncomputable section

private def gridTwo : PeriodicGrid := ⟨2, by norm_num⟩
private def sampleState : PeriodicGrid.State gridTwo :=
  fun j => if j = 0 then 4 else 8

private theorem positiveEndpointCFL : CFL 1 ((2 : ℝ) / 3) 1 := by
  norm_num [CFL, SignedUpwind.StepAdmissible, SignedUpwind.courant]

private theorem negativeEndpointCFL : CFL (-1) ((2 : ℝ) / 3) 1 := by
  norm_num [CFL, SignedUpwind.StepAdmissible, SignedUpwind.courant]

example : SignedUpwind.courant 1 ((2 : ℝ) / 3) 1 = (2 : ℝ) / 3 := by
  norm_num [SignedUpwind.courant]

example : Harten.Realizes
    (update (G := gridTwo) 1 ((2 : ℝ) / 3) 1)
    (coefficients 1 ((2 : ℝ) / 3) 1) :=
  coefficients_realize 1 ((2 : ℝ) / 3) 1
    (by norm_num [SignedUpwind.StepAdmissible])

example : Harten.Admissible
    (coefficients (G := gridTwo) 1 ((2 : ℝ) / 3) 1) :=
  coefficients_admissible 1 ((2 : ℝ) / 3) 1 positiveEndpointCFL

example : Harten.Admissible
    (coefficients (G := gridTwo) (-1) ((2 : ℝ) / 3) 1) :=
  coefficients_admissible (-1) ((2 : ℝ) / 3) 1 negativeEndpointCFL

example : Harten.TVD (update (G := gridTwo) 1 ((2 : ℝ) / 3) 1) :=
  update_tvd 1 ((2 : ℝ) / 3) 1 positiveEndpointCFL

example : Harten.TVD (update (G := gridTwo) (-1) ((2 : ℝ) / 3) 1) :=
  update_tvd (-1) ((2 : ℝ) / 3) 1 negativeEndpointCFL

example :
    (coefficients (G := gridTwo) 1 ((2 : ℝ) / 3) 1).C sampleState 0 = 0 ∧
      (coefficients (G := gridTwo) 1 ((2 : ℝ) / 3) 1).D sampleState 0 =
        (2 : ℝ) / 3 * positiveFactor sampleState 0 := by
  simpa [SignedUpwind.courant] using
    coefficients_of_nonnegativeVelocity (G := gridTwo) 1 ((2 : ℝ) / 3) 1
      (by norm_num) sampleState 0

example :
    (coefficients (G := gridTwo) (-1) ((2 : ℝ) / 3) 1).C sampleState 0 =
        (2 : ℝ) / 3 * negativeFactor sampleState 0 ∧
      (coefficients (G := gridTwo) (-1) ((2 : ℝ) / 3) 1).D sampleState 0 = 0 := by
  simpa [SignedUpwind.courant] using
    coefficients_of_negativeVelocity (G := gridTwo) (-1) ((2 : ℝ) / 3) 1
      (by norm_num) sampleState 0

example :
    (coefficients (G := gridTwo) 0 7 3).C sampleState 0 = 0 ∧
      (coefficients (G := gridTwo) 0 7 3).D sampleState 0 = 0 :=
  coefficients_zeroVelocity 7 3 sampleState 0

example :
    (certificate (G := gridTwo) 1 ((2 : ℝ) / 3) 1 positiveEndpointCFL).coefficients =
      coefficients 1 ((2 : ℝ) / 3) 1 :=
  certificate_coefficients 1 ((2 : ℝ) / 3) 1 positiveEndpointCFL
