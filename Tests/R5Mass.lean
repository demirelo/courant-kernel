import CertifiedNumerics.Minmod

namespace CertifiedNumerics

noncomputable section

namespace R5Mass

def gridTwo : PeriodicGrid := ⟨2, by norm_num⟩

def sampleState : PeriodicGrid.State gridTwo :=
  fun j => if j = 0 then 4 else 8

private theorem hstep : SignedUpwind.StepAdmissible (1 / 3 : ℝ) 1 := by
  norm_num [SignedUpwind.StepAdmissible]

/- A nonconstant state exercises conservation independently of constant preservation. -/
example :
    GridOperator.mass (Minmod.update (G := gridTwo) 1 (1 / 3 : ℝ) 1 sampleState) =
      GridOperator.mass sampleState := by
  exact Minmod.update_massPreserving 1 (1 / 3 : ℝ) 1 hstep sampleState

/- Constant preservation remains a separate control witness for the same update. -/
example :
    Minmod.update (G := gridTwo) 1 (1 / 3 : ℝ) 1 (fun _ => 5) =
      (fun _ => 5) := by
  exact Minmod.update_constant 1 (1 / 3 : ℝ) 1 5 hstep

end R5Mass

end

end CertifiedNumerics
