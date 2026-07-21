import CertifiedNumerics.Harten

open CertifiedNumerics
open CertifiedNumerics.Harten

noncomputable section

private def gridOne : PeriodicGrid := ⟨1, by norm_num⟩
private abbrev gridTwo : PeriodicGrid := AdvectionDiffusion.Counterexample.grid
private abbrev state10 : PeriodicGrid.State gridTwo :=
  AdvectionDiffusion.Counterexample.state10

example : PeriodicGrid.forwardDifference (G := gridTwo) state10 0 = -1 := by
  have h10 : (1 : PeriodicGrid.Cell gridTwo) ≠ 0 := by decide
  norm_num [PeriodicGrid.forwardDifference, state10, gridTwo,
    AdvectionDiffusion.Counterexample.state10, h10]

example : PeriodicGrid.forwardDifference (G := gridTwo) state10 1 = 1 := by
  have h10 : (1 : PeriodicGrid.Cell gridTwo) ≠ 0 := by decide
  have h11 : (1 : PeriodicGrid.Cell gridTwo) + 1 = 0 := by decide
  rw [PeriodicGrid.forwardDifference, h11]
  norm_num [state10, gridTwo, AdvectionDiffusion.Counterexample.state10, h10]

example : PeriodicGrid.totalVariation state10 = 2 := by
  simpa only using
    (Harten.antiDiffusiveUpdate_increases_totalVariation).2

example : PeriodicGrid.totalVariation
    (PeriodicGrid.cyclicShift (G := gridTwo) 1 state10) = 2 := by
  rw [PeriodicGrid.totalVariation_cyclicShift]
  exact (by simpa only using
    (Harten.antiDiffusiveUpdate_increases_totalVariation).2)

example : PeriodicGrid.totalVariation
    (fun _ : PeriodicGrid.Cell gridTwo => (7 : ℝ)) = 0 :=
  PeriodicGrid.totalVariation_constant 7

example : PeriodicGrid.totalVariation
    (fun _ : PeriodicGrid.Cell gridOne => (3 : ℝ)) = 0 :=
  PeriodicGrid.totalVariation_constant 3

example (q : Coefficients gridTwo) (hq : Admissible q)
    (u : PeriodicGrid.State gridTwo) :
    PeriodicGrid.totalVariation (q.incrementalUpdate u) ≤
      PeriodicGrid.totalVariation u :=
  totalVariation_incrementalUpdate_le q hq u

example (q : Coefficients gridTwo) (hq : Admissible q) :
    TVD q.incrementalUpdate := by
  intro u
  exact totalVariation_incrementalUpdate_le q hq u
