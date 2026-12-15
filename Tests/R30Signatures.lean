import CourantKernel.AdvectionCube

namespace CourantKernel.AdvectionCube

open BurgersCube (Axis State line inRange mass)
open scoped BigOperators

example : ∀ (a : ℝ),
    |a| = 0 ↔ a = 0 :=
  @speedDenominator_eq_zero_iff

example : ∀ (left right : ℝ),
    fluctuationMinus 0 left right = 0 ∧ fluctuationPlus 0 left right = 0 :=
  @fluctuations_zero

example : ∀ (a : Velocity) (axis : Axis) (left right : ℝ),
    guardedPublicMinus (a axis) left right = fluctuationMinus (a axis) left right ∧
    guardedPublicPlus (a axis) left right = fluctuationPlus (a axis) left right :=
  @guarded_public_waves_eq_native

example : ∀ {G : PeriodicGrid} (a : ℝ) (u : G.State) (j : G.Cell),
    a * Minmod.rightReconstruction u j - a * Minmod.leftReconstruction u j = a * Minmod.slope u j :=
  @cellFluxChange_eq_slope

example : ∀ {G : PeriodicGrid} (a : ℝ) (u : G.State) (j : G.Cell),
    lineChange a u j = Minmod.numericalFlux a u j - Minmod.numericalFlux a u (j - 1) :=
  @lineChange_eq_fluxDifference

example : ∀ (a : Velocity),
    speedSum a = 0 ↔ ∀ axis, a axis = 0 :=
  @speedSum_eq_zero_iff

example : ∀ (a : Velocity) (_hs : 0 < speedSum a),
    (∀ axis, 0 ≤ weight a axis) ∧ weight a .x + weight a .y + weight a .z = 1 :=
  @weights_form_convex_combination

example : ∀ (a : Velocity) (axis : Axis) (scale : ℝ),
    SignedUpwind.courant (direction (a axis)) (speedSum a * scale) 1 = speedSum a * scale :=
  @line_courant_eq

example : ∀ {G : PeriodicGrid} (a : Velocity) (axis : Axis) (scale : ℝ)
    (u : G.State) (j : G.Cell) (_ha : a axis = 0),
    weight a axis = 0 ∧ weightedLine a axis scale u j = 0 :=
  @weightedLine_eq_zero

example : ∀ {G : PeriodicGrid} (a : Velocity) (scale : ℝ) (u : State G)
    (x y z : G.Cell) (_hs : 0 < speedSum a),
    euler a scale u x y z =
      weightedLine a .x scale (line .x u y z) x +
      weightedLine a .y scale (line .y u x z) y +
      weightedLine a .z scale (line .z u x y) z :=
  @euler_eq_weighted_lines

example : ∀ {G : PeriodicGrid} (a : Velocity) (scale : ℝ) (u : State G) (_hs : speedSum a = 0),
    euler a scale u = u :=
  @euler_zero

example : ∀ {G : PeriodicGrid} (a : Velocity) (scale : ℝ) (u : State G) (_hs : speedSum a = 0),
    ssprk2 a scale u = u :=
  @ssprk2_zero

example : ∀ {G : PeriodicGrid} (a : Velocity) (scales : List ℝ) (u : State G) (_hs : speedSum a = 0),
    advance a scales u = u :=
  @advance_zero

example : ∀ {G : PeriodicGrid} (a : Velocity) {scale lo hi : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : speedSum a * scale ≤ 1 / 3) (_hu : inRange lo hi u),
    inRange lo hi (euler a scale u) :=
  @euler_inRange

example : ∀ {G : PeriodicGrid} (a : Velocity) {scale lo hi : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : speedSum a * scale ≤ 1 / 3) (_hu : inRange lo hi u),
    inRange lo hi (ssprk2 a scale u) :=
  @ssprk2_inRange

example : ∀ {G : PeriodicGrid} (a : Velocity) {lo hi : ℝ} {u : State G} (scales : List ℝ)
    (_hscales : ∀ scale ∈ scales, 0 ≤ scale ∧ speedSum a * scale ≤ 1 / 3) (_hu : inRange lo hi u),
    inRange lo hi (advance a scales u) :=
  @advance_inRange

example : ∀ {G : PeriodicGrid} (a : Velocity) {dx lo hi : ℝ}
    {u : State G} (steps : List ℝ) (_hdx : 0 < dx)
    (_hsteps : ∀ dt ∈ steps, 0 ≤ dt ∧ speedSum a * dt / dx ≤ 1 / 3)
    (_hu : inRange lo hi u),
    inRange lo hi (advance a (steps.map (· / dx)) u) :=
  @advance_inRange_of_physical_steps

example : ∀ {G : PeriodicGrid} (a : Velocity) (scale : ℝ) (u : State G),
    (∑ z, ∑ y, ∑ x, euler a scale u x y z) = ∑ z, ∑ y, ∑ x, u x y z :=
  @euler_periodic_sum

example : ∀ {G : PeriodicGrid} (a : Velocity) (scale : ℝ) (u : State G),
    (∑ z, ∑ y, ∑ x, ssprk2 a scale u x y z) = ∑ z, ∑ y, ∑ x, u x y z :=
  @ssprk2_periodic_sum

example : ∀ {G : PeriodicGrid} (a : Velocity) (dx : ℝ) (scales : List ℝ) (u : State G),
    mass dx (advance a scales u) = mass dx u :=
  @advance_periodic_mass

end CourantKernel.AdvectionCube
