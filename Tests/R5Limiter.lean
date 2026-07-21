import CertifiedNumerics.Minmod

open CertifiedNumerics
open CertifiedNumerics.Minmod

noncomputable section

private def gridOne : PeriodicGrid := ⟨1, by norm_num⟩

example (x y : ℝ) (hxy : x * y ≤ 0) : sourceMinmod x y = 0 :=
  sourceMinmod_eq_zero_of_product_nonpositive x y hxy

example (x y : ℝ) :
    min 0 x ≤ sourceMinmod x y ∧ sourceMinmod x y ≤ max 0 x :=
  sourceMinmod_between_zero_left x y

example (x y : ℝ) :
    min 0 y ≤ sourceMinmod x y ∧ sourceMinmod x y ≤ max 0 y :=
  sourceMinmod_between_zero_right x y

example {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G)
    (hext : (u j - u (j - 1)) * PeriodicGrid.forwardDifference u j ≤ 0) :
    slope u j = 0 :=
  slope_zero_of_localExtremum u j hext

example {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G)
    (hzero : PeriodicGrid.forwardDifference u j = 0) :
    slope u j = 0 ∧ slope u (j + 1) = 0 :=
  adjacentSlopes_zero_of_forwardDifference_zero u j hzero

example (j : PeriodicGrid.Cell gridOne) :
    let u : PeriodicGrid.State gridOne := fun _ => 7
    PeriodicGrid.forwardDifference u j = 0 ∧
      slopeJumpRatio u j = 0 ∧ positiveFactor u j = 1 ∧ negativeFactor u j = 1 := by
  dsimp only
  have hdiff : PeriodicGrid.forwardDifference
      (fun _ : PeriodicGrid.Cell gridOne => (7 : ℝ)) j = 0 := by
    simp [PeriodicGrid.forwardDifference]
  refine ⟨hdiff,
    slopeJumpRatio_zero_of_forwardDifference_zero (fun _ => (7 : ℝ)) j hdiff, ?_, ?_⟩
  · simp [positiveFactor,
      slopeJumpRatio_zero_of_forwardDifference_zero (fun _ => (7 : ℝ)) j hdiff]
  · simp [negativeFactor,
      slopeJumpRatio_zero_of_forwardDifference_zero (fun _ => (7 : ℝ)) j hdiff]

example {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    -((1 : ℝ) / 2) ≤ slopeJumpRatio u j ∧
      slopeJumpRatio u j ≤ (1 : ℝ) / 2 :=
  slopeJumpRatio_bounds u j

example {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    (1 : ℝ) / 2 ≤ positiveFactor u j ∧ positiveFactor u j ≤ (3 : ℝ) / 2 ∧
      (1 : ℝ) / 2 ≤ negativeFactor u j ∧ negativeFactor u j ≤ (3 : ℝ) / 2 :=
  factor_bounds u j
