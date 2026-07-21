import CertifiedNumerics.Upwind

open CertifiedNumerics
open CertifiedNumerics.SignedUpwind

#check Counterexample.negativeCourant_breaks_positivity
#check Counterexample.courantAboveOne_breaks_range_and_positivity

example :
    (-1 : ℝ) < 0 ∧
      (∀ i, 0 ≤ Counterexample.state01 i) ∧
      Counterexample.affineLeftUpdate (-1) Counterexample.state01 0 = -1 :=
  Counterexample.negativeCourant_breaks_positivity

example :
    StepAdmissible 1 1 ∧
      courant 2 1 1 = 2 ∧
      (∀ i, 0 ≤ Counterexample.state01 i ∧ Counterexample.state01 i ≤ 1) ∧
      update (G := Counterexample.grid) 2 1 1 Counterexample.state01 0 = 2 ∧
      (∀ i, 0 ≤ Counterexample.state10 i) ∧
      update (G := Counterexample.grid) 2 1 1 Counterexample.state10 0 = -1 :=
  Counterexample.courantAboveOne_breaks_range_and_positivity
