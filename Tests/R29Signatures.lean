import CourantKernel.BurgersCube

namespace CourantKernel.BurgersCube

open scoped BigOperators

example : ∀ {G : PeriodicGrid} (axis : Axis) (u : State G) (a b i : G.Cell),
    BurgersLine.localSpeed (faceTraces axis u a b i).1 (faceTraces axis u a b i).2 = 0 ↔
      (faceTraces axis u a b i).1 = 0 ∧ (faceTraces axis u a b i).2 = 0 :=
  @localSpeed_eq_zero_iff

example : ∀ {G : PeriodicGrid} (axis : Axis) (u : State G) (a b i : G.Cell),
    BurgersLine.guardedPublicMinus (faceTraces axis u a b i).1 (faceTraces axis u a b i).2 =
      BurgersLine.fluctuationMinus .periodic (line axis u a b) i ∧
    BurgersLine.guardedPublicPlus (faceTraces axis u a b i).1 (faceTraces axis u a b i).2 =
      BurgersLine.fluctuationPlus .periodic (line axis u a b) i :=
  @guarded_public_waves_eq_native

example : ∀ {G : PeriodicGrid} (scale : ℝ) (u : State G) (x y z : G.Cell),
    euler scale u x y z =
      (1 / 3) * BurgersLine.euler .periodic (3 * scale) (line .x u y z) x +
      (1 / 3) * BurgersLine.euler .periodic (3 * scale) (line .y u x z) y +
      (1 / 3) * BurgersLine.euler .periodic (3 * scale) (line .z u x y) z :=
  @euler_eq_mean

example : ∀ {G : PeriodicGrid} {scale M lower upper : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : 3 * scale * M ≤ 1 / 3) (_hu : bounded M u) (_hrange : inRange lower upper u),
    inRange lower upper (euler scale u) :=
  @euler_inRange

example : ∀ {G : PeriodicGrid} {scale M lower upper : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : 3 * scale * M ≤ 1 / 3) (_hu : bounded M u) (_hrange : inRange lower upper u),
    inRange lower upper (ssprk2 scale u) :=
  @ssprk2_inRange

example : ∀ {G : PeriodicGrid} {M lower upper : ℝ} {u : State G} (scales : List ℝ)
    (_hscales : ∀ scale ∈ scales, 0 ≤ scale ∧ 3 * scale * M ≤ 1 / 3)
    (_hu : bounded M u) (_hrange : inRange lower upper u),
    inRange lower upper (advance scales u) :=
  @advance_inRange

example : ∀ {G : PeriodicGrid} {M : ℝ} {u : State G} (scales : List ℝ)
    (_hscales : ∀ scale ∈ scales, 0 ≤ scale ∧ 3 * scale * M ≤ 1 / 3)
    (_hu : bounded M u),
    bounded M (advance scales u) :=
  @advance_bounded

example : ∀ {G : PeriodicGrid} (scale : ℝ) (u : State G),
    (∑ z, ∑ y, ∑ x, euler scale u x y z) = ∑ z, ∑ y, ∑ x, u x y z :=
  @euler_periodic_sum

example : ∀ {G : PeriodicGrid} (scale : ℝ) (u : State G),
    (∑ z, ∑ y, ∑ x, ssprk2 scale u x y z) = ∑ z, ∑ y, ∑ x, u x y z :=
  @ssprk2_periodic_sum

example : ∀ {G : PeriodicGrid} (dx : ℝ) (scales : List ℝ) (u : State G),
    mass dx (advance scales u) = mass dx u :=
  @advance_periodic_mass

example : ∀ {G : PeriodicGrid} (axis : Axis) (scale : ℝ) (u : G.State),
    euler scale (lift axis u) = lift axis (BurgersLine.euler .periodic scale u) :=
  @euler_reduce

example : ∀ {G : PeriodicGrid} (axis : Axis) (scale : ℝ) (u : G.State),
    ssprk2 scale (lift axis u) = lift axis (BurgersLine.ssprk2 .periodic scale u) :=
  @ssprk2_reduce

example : ∀ {G : PeriodicGrid} (axis : Axis) (scales : List ℝ) (u : G.State),
    advance scales (lift axis u) = lift axis (scales.foldl (fun v scale => BurgersLine.ssprk2 .periodic scale v) u) :=
  @advance_reduce

end CourantKernel.BurgersCube
