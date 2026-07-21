import CertifiedNumerics.Minmod

open CertifiedNumerics
open CertifiedNumerics.Minmod

noncomputable section

private theorem r5Boundary_one_ne_zero :
    (1 : PeriodicGrid.Cell Counterexample.grid) ≠ 0 := by decide
private theorem r5Boundary_two_ne_zero :
    (2 : PeriodicGrid.Cell Counterexample.grid) ≠ 0 := by decide
private theorem r5Boundary_two_ne_one :
    (2 : PeriodicGrid.Cell Counterexample.grid) ≠ 1 := by decide
private theorem r5Boundary_three_ne_zero :
    (3 : PeriodicGrid.Cell Counterexample.grid) ≠ 0 := by decide
private theorem r5Boundary_three_ne_one :
    (3 : PeriodicGrid.Cell Counterexample.grid) ≠ 1 := by decide
private theorem r5Boundary_three_ne_two :
    (3 : PeriodicGrid.Cell Counterexample.grid) ≠ 2 := by decide
private theorem r5Boundary_negOne_ne_zero :
    (-1 : PeriodicGrid.Cell Counterexample.grid) ≠ 0 := by decide
private theorem r5Boundary_negOne_ne_one :
    (-1 : PeriodicGrid.Cell Counterexample.grid) ≠ 1 := by decide
private theorem r5Boundary_negOne_ne_two :
    (-1 : PeriodicGrid.Cell Counterexample.grid) ≠ 2 := by decide

example : positiveFactor Counterexample.alternatingState 1 = (3 : ℝ) / 2 := by
  norm_num [positiveFactor, slopeJumpRatio, CertifiedNumerics.Minmod.slope,
    Lanyon.LinearAdvection1D.minmod, PeriodicGrid.forwardDifference,
    Counterexample.alternatingState, Counterexample.grid, r5Boundary_one_ne_zero,
    r5Boundary_two_ne_zero, r5Boundary_two_ne_one, r5Boundary_three_ne_zero,
    r5Boundary_three_ne_one, r5Boundary_three_ne_two, r5Boundary_negOne_ne_zero,
    r5Boundary_negOne_ne_one, r5Boundary_negOne_ne_two]

example : negativeFactor Counterexample.alternatingState 0 = (3 : ℝ) / 2 := by
  norm_num [negativeFactor, slopeJumpRatio, CertifiedNumerics.Minmod.slope,
    Lanyon.LinearAdvection1D.minmod, PeriodicGrid.forwardDifference,
    Counterexample.alternatingState, Counterexample.grid, r5Boundary_one_ne_zero,
    r5Boundary_two_ne_zero, r5Boundary_two_ne_one, r5Boundary_three_ne_zero,
    r5Boundary_three_ne_one, r5Boundary_three_ne_two, r5Boundary_negOne_ne_zero,
    r5Boundary_negOne_ne_one, r5Boundary_negOne_ne_two]

example :
    (coefficients (G := Counterexample.grid) 1 ((2 : ℝ) / 3) 1).D
      Counterexample.alternatingState 1 = 1 := by
  norm_num [coefficients, positiveFactor, slopeJumpRatio,
    CertifiedNumerics.Minmod.slope,
    Lanyon.LinearAdvection1D.minmod, PeriodicGrid.forwardDifference,
    SignedUpwind.courant, Counterexample.alternatingState, Counterexample.grid,
    r5Boundary_one_ne_zero, r5Boundary_two_ne_zero, r5Boundary_two_ne_one,
    r5Boundary_three_ne_zero, r5Boundary_three_ne_one, r5Boundary_three_ne_two,
    r5Boundary_negOne_ne_zero, r5Boundary_negOne_ne_one, r5Boundary_negOne_ne_two]

example :
    (coefficients (G := Counterexample.grid) (-1) ((2 : ℝ) / 3) 1).C
      Counterexample.alternatingState 0 = 1 := by
  norm_num [coefficients, negativeFactor, slopeJumpRatio,
    CertifiedNumerics.Minmod.slope,
    Lanyon.LinearAdvection1D.minmod, PeriodicGrid.forwardDifference,
    SignedUpwind.courant, Counterexample.alternatingState, Counterexample.grid,
    r5Boundary_one_ne_zero, r5Boundary_two_ne_zero, r5Boundary_two_ne_one,
    r5Boundary_three_ne_zero, r5Boundary_three_ne_one, r5Boundary_three_ne_two,
    r5Boundary_negOne_ne_zero, r5Boundary_negOne_ne_one, r5Boundary_negOne_ne_two]

example : PeriodicGrid.totalVariation Counterexample.alternatingState = 4 :=
  Counterexample.alternatingState_totalVariation

example :
    PeriodicGrid.totalVariation
      (update 1 ((2 : ℝ) / 3) 1 Counterexample.alternatingState) = 4 :=
  Counterexample.alternatingState_endpoint_totalVariation

example :
    PeriodicGrid.totalVariation (update 1 1 1 Counterexample.alternatingState) = 6 := by
  simpa using Counterexample.alternatingState_update_totalVariation 1 (by norm_num)

example :
    PeriodicGrid.totalVariation (update 1 1 1 Counterexample.alternatingState) >
      PeriodicGrid.totalVariation Counterexample.alternatingState :=
  Counterexample.aboveCFL_increases_totalVariation 1 (by norm_num)

example : ¬ Harten.TVD (update (G := Counterexample.grid) 1 1 1) :=
  Counterexample.aboveCFL_not_tvd 1 (by norm_num)
