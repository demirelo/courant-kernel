import CourantKernel.BurgersEvolution

namespace CourantKernel.BurgersLine
open scoped Classical

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (u : G.State)
    (j : G.Cell) (_hj : ¬activeFace boundary j),
    difference boundary u j = 0 :=
  @difference_eq_zero_at_cut

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (u : G.State)
    (j : G.Cell) (_hj : ¬activeFace boundary j),
    negativeCoefficient boundary u j = 0 ∧ positiveCoefficient boundary u j = 0 :=
  @coefficients_eq_zero_at_cut

example : ∀ (left right : ℝ),
    guardedPublicMinus left right = nativeMinus left right ∧
    guardedPublicPlus left right = nativePlus left right :=
  @guarded_public_waves_eq_native

example : ∀ (a b : ℝ),
    nativeMinmod a b = Minmod.sourceMinmod a b :=
  @nativeMinmod_eq_source

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell),
    leftRatio boundary u j * difference boundary u j = slope boundary u j :=
  @leftRatio_mul_difference

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell),
    rightRatio boundary u j * difference boundary u j = slope boundary u (j + 1) :=
  @rightRatio_mul_difference

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell),
    (0 ≤ leftRatio boundary u j ∧ leftRatio boundary u j ≤ 1) ∧
      (0 ≤ rightRatio boundary u j ∧ rightRatio boundary u j ≤ 1) :=
  @face_ratio_bounds

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell)
    (_hj : activeFace boundary j),
    leftTrace boundary u (j + 1) - rightTrace boundary u j =
      jumpFactor boundary u j * difference boundary u j :=
  @reconstructed_jump

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell),
    volume boundary u j = u j * slope boundary u j :=
  @volume_eq_cell_times_slope

example : ∀ {G : PeriodicGrid} (u : G.State),
    slope .openEnds u 0 = 0 ∧ slope .openEnds u (-1) = 0 :=
  @open_endpoint_slopes

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (scale : ℝ)
    (u : G.State) (j : G.Cell),
    euler boundary scale u j = u j + scale *
      (negativeCoefficient boundary u j * difference boundary u j -
        positiveCoefficient boundary u (j - 1) * difference boundary u (j - 1)) :=
  @euler_eq_incremental

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (scale : ℝ)
    (u : G.State) (j : G.Cell),
    euler boundary scale u j = u j -
      scale * (numericalFlux boundary u j - numericalFlux boundary u (j - 1)) +
      scale * (if j = 0 then transfer boundary u else 0) :=
  @euler_eq_flux_difference

example : ∀ {G : PeriodicGrid} (boundary : Boundary) {M : ℝ}
    {u : G.State} (_hbound : bounded M u) (j : G.Cell),
    speed boundary u j ≤ M :=
  @reconstructed_speed_le_bound

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell),
    |secant boundary u j| ≤ speed boundary u j :=
  @abs_secant_le_speed

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell),
    0 ≤ negativeCoefficient boundary u j ∧ 0 ≤ positiveCoefficient boundary u j :=
  @coefficient_nonnegative

example : ∀ {G : PeriodicGrid} (boundary : Boundary) {M : ℝ}
    {u : G.State} (_hbound : bounded M u) (j : G.Cell),
    negativeCoefficient boundary u j + positiveCoefficient boundary u j ≤ 2 * M :=
  @face_coefficient_sum_le

example : ∀ {G : PeriodicGrid} (boundary : Boundary) {M : ℝ}
    {u : G.State} (_hbound : bounded M u) (j : G.Cell),
    negativeCoefficient boundary u j + positiveCoefficient boundary u (j - 1) ≤ 3 * M :=
  @row_coefficient_sum_le

end CourantKernel.BurgersLine

namespace CourantKernel.BurgersEvolution
open PeriodicGrid BurgersLine
open scoped Classical

example : ∀ {G : PeriodicGrid} (u : State G),
    totalVariation .periodic u = PeriodicGrid.totalVariation u :=
  @totalVariation_periodic_eq

example : ∀ {G : PeriodicGrid} (u : State G),
    totalVariation .openEnds u =
      ∑ j ∈ Finset.univ.filter (fun j : Cell G => j ≠ -1), |forwardDifference u j| :=
  @totalVariation_open_eq

example : ∀ {G : PeriodicGrid} (boundary : Boundary) {scale M : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : scale * M ≤ 1 / 3) (_hu : bounded M u),
    totalVariation boundary (euler boundary scale u) ≤ totalVariation boundary u :=
  @euler_tvd

example : ∀ {G : PeriodicGrid} (boundary : Boundary) {scale M lower upper : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : scale * M ≤ 1 / 3) (_hu : bounded M u) (_hrange : inRange lower upper u),
    inRange lower upper (euler boundary scale u) :=
  @euler_inRange

example : ∀ {G : PeriodicGrid} (boundary : Boundary) {scale M : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : scale * M ≤ 1 / 3) (_hu : bounded M u),
    bounded M (euler boundary scale u) :=
  @euler_bounded

example : ∀ {G : PeriodicGrid} (boundary : Boundary) {scale M lower upper : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : scale * M ≤ 1 / 3) (_hu : bounded M u) (_hrange : inRange lower upper u),
    inRange lower upper (ssprk2 boundary scale u) :=
  @ssprk2_inRange

example : ∀ {G : PeriodicGrid} (boundary : Boundary) {scale M : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : scale * M ≤ 1 / 3) (_hu : bounded M u),
    bounded M (ssprk2 boundary scale u) :=
  @ssprk2_bounded

example : ∀ {G : PeriodicGrid} (boundary : Boundary) {scale M : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : scale * M ≤ 1 / 3) (_hu : bounded M u),
    totalVariation boundary (ssprk2 boundary scale u) ≤ totalVariation boundary u :=
  @ssprk2_tvd

example : ∀ {G : PeriodicGrid} (boundary : Boundary) {scale M : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : scale * M ≤ 1 / 3) (_hu : bounded M u) (steps : ℕ),
    bounded M (iterate boundary scale steps u) :=
  @iterate_bounded

example : ∀ {G : PeriodicGrid} (boundary : Boundary) {scale M lower upper : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : scale * M ≤ 1 / 3) (_hu : bounded M u)
    (_hrange : inRange lower upper u) (steps : ℕ),
    inRange lower upper (iterate boundary scale steps u) :=
  @iterate_inRange

example : ∀ {G : PeriodicGrid} (boundary : Boundary) {scale M : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : scale * M ≤ 1 / 3) (_hu : bounded M u) (steps : ℕ),
    totalVariation boundary (iterate boundary scale steps u) ≤ totalVariation boundary u :=
  @iterate_tvd

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (dt dx : ℝ) (_hdx : 0 < dx) (u : State G),
    mass dx (euler boundary (dt / dx) u) = mass dx u + dt * transfer boundary u :=
  @euler_mass_balance

example : ∀ {G : PeriodicGrid} (dt dx : ℝ) (_hdx : 0 < dx) (u : State G),
    mass dx (euler .periodic (dt / dx) u) = mass dx u :=
  @euler_periodic_mass

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (dt dx : ℝ) (_hdx : 0 < dx) (u : State G),
    mass dx (ssprk2 boundary (dt / dx) u) = mass dx u + transferIncrement boundary dt dx u :=
  @ssprk2_mass_balance

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (dt dx : ℝ) (_hdx : 0 < dx) (u : State G) (steps : ℕ),
    mass dx (iterate boundary (dt / dx) steps u) = mass dx u +
      ∑ k ∈ Finset.range steps, transferIncrement boundary dt dx (iterate boundary (dt / dx) k u) :=
  @iterate_mass_balance

example : ∀ {G : PeriodicGrid} (dt dx : ℝ) (_hdx : 0 < dx) (u : State G),
    mass dx (ssprk2 .periodic (dt / dx) u) = mass dx u :=
  @ssprk2_periodic_mass

example : ∀ {G : PeriodicGrid} (dt dx : ℝ) (_hdx : 0 < dx) (u : State G) (steps : ℕ),
    mass dx (iterate .periodic (dt / dx) steps u) = mass dx u :=
  @iterate_periodic_mass

end CourantKernel.BurgersEvolution
