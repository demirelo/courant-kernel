import CertifiedNumerics.AdvectionDiffusion

open CertifiedNumerics
open CertifiedNumerics.AdvectionDiffusion

#check Counterexample.diffusionNumberOne_breaks_range_and_positivity
#check Counterexample.combinedNumberThree_breaks_range_and_positivity

-- Freeze the exact signed two-cell witness definitions, not only their theorem outputs.
example : Counterexample.grid.cells = 2 := rfl

example : Counterexample.state10 =
    fun j => if j = (0 : PeriodicGrid.Cell Counterexample.grid) then 1 else 0 := rfl

example :
    SignedUpwind.StepAdmissible 1 1 ∧
      diffusionNumber 1 1 1 = 1 ∧
      (∀ i, 0 ≤ Counterexample.state10 i ∧ Counterexample.state10 i ≤ 1) ∧
      diffusionUpdate (G := Counterexample.grid) 1 1 1 Counterexample.state10 0 = -1 :=
  Counterexample.diffusionNumberOne_breaks_range_and_positivity

example :
    SignedUpwind.StepAdmissible 1 1 ∧
      SignedUpwind.courant 1 1 1 + 2 * diffusionNumber 1 1 1 = 3 ∧
      (∀ i, 0 ≤ Counterexample.state10 i ∧ Counterexample.state10 i ≤ 1) ∧
      combinedUpdate (G := Counterexample.grid) 1 1 1 1 Counterexample.state10 0 = -2 :=
  Counterexample.combinedNumberThree_breaks_range_and_positivity
