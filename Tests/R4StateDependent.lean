import CertifiedNumerics.Harten

open CertifiedNumerics
open CertifiedNumerics.Harten

noncomputable section

private def gridTwo : PeriodicGrid := ⟨2, by norm_num⟩
private def mixedState : PeriodicGrid.State gridTwo :=
  fun j => if j = 0 then 2 else -3

example : (switchingCoefficients gridTwo).C mixedState 0 = 1 ∧
    (switchingCoefficients gridTwo).D mixedState 0 = 0 := by
  norm_num [switchingCoefficients, mixedState]

example : (switchingCoefficients gridTwo).C mixedState 1 = 0 ∧
    (switchingCoefficients gridTwo).D mixedState 1 = 1 := by
  have h10 : (1 : PeriodicGrid.Cell gridTwo) ≠ 0 := by decide
  norm_num [switchingCoefficients, mixedState, h10]

example : (switchingCoefficients gridTwo).C mixedState 0 +
    (switchingCoefficients gridTwo).D mixedState 0 = 1 := by
  norm_num [switchingCoefficients, mixedState]

example : (switchingCoefficients gridTwo).C (fun _ => (1 : ℝ)) 0 = 1 ∧
    (switchingCoefficients gridTwo).C (fun _ => (-1 : ℝ)) 0 = 0 := by
  norm_num [switchingCoefficients]

example : Admissible (switchingCoefficients gridTwo) :=
  switchingCoefficients_admissible gridTwo

example : TVD (switchingCoefficients gridTwo).incrementalUpdate :=
  switchingUpdate_tvd gridTwo

example : (switchingCertificate gridTwo).coefficients = switchingCoefficients gridTwo :=
  switchingCertificate_coefficients gridTwo

example : (antiDiffusiveCoefficients gridTwo).C mixedState 0 = -1 ∧
    (antiDiffusiveCoefficients gridTwo).D mixedState 0 = 0 := by
  constructor <;> rfl

example : ¬ Admissible (antiDiffusiveCoefficients gridTwo) :=
  antiDiffusiveCoefficients_not_admissible gridTwo

example :
    let G := AdvectionDiffusion.Counterexample.grid
    let u := AdvectionDiffusion.Counterexample.state10
    PeriodicGrid.totalVariation ((antiDiffusiveCoefficients G).incrementalUpdate u) = 6 ∧
      PeriodicGrid.totalVariation u = 2 :=
  antiDiffusiveUpdate_increases_totalVariation

example :
    let G := AdvectionDiffusion.Counterexample.grid
    ¬ Nonempty (Certificate (antiDiffusiveCoefficients G).incrementalUpdate) :=
  antiDiffusiveUpdate_has_no_certificate
