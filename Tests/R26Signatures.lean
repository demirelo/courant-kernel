import CourantKernel.BurgersPlane

namespace CourantKernel.BurgersPlane
open BurgersLine (Boundary)
open scoped Classical

example : ∀ {G : PeriodicGrid} (boundaryX boundaryY : Boundary) (scale : ℝ) (u : State G) (x y : G.Cell),
    euler boundaryX boundaryY scale u x y =
      (1 / 2) * BurgersLine.euler boundaryX (2 * scale) (row u y) x +
      (1 / 2) * BurgersLine.euler boundaryY (2 * scale) (column u x) y :=
  @euler_eq_mean

example : ∀ (left right : ℝ),
    BurgersLine.localSpeed left right = 0 ↔ left = 0 ∧ right = 0 :=
  @localSpeed_eq_zero_iff

example : ∀ {G : PeriodicGrid} (boundaryX boundaryY : Boundary) {scale M lower upper : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : 2 * scale * M ≤ 1 / 3) (_hu : bounded M u) (_hrange : inRange lower upper u),
    inRange lower upper (euler boundaryX boundaryY scale u) :=
  @euler_inRange

example : ∀ {G : PeriodicGrid} (boundaryX boundaryY : Boundary) {scale M : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : 2 * scale * M ≤ 1 / 3) (_hu : bounded M u),
    bounded M (euler boundaryX boundaryY scale u) :=
  @euler_bounded

example : ∀ {G : PeriodicGrid} (boundaryX boundaryY : Boundary) {scale M lower upper : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : 2 * scale * M ≤ 1 / 3) (_hu : bounded M u) (_hrange : inRange lower upper u),
    inRange lower upper (ssprk2 boundaryX boundaryY scale u) :=
  @ssprk2_inRange

example : ∀ {G : PeriodicGrid} (boundaryX boundaryY : Boundary) {scale M : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : 2 * scale * M ≤ 1 / 3) (_hu : bounded M u),
    bounded M (ssprk2 boundaryX boundaryY scale u) :=
  @ssprk2_bounded

example : ∀ {G : PeriodicGrid} (boundaryX boundaryY : Boundary) {scale M : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : 2 * scale * M ≤ 1 / 3) (_hu : bounded M u) (steps : ℕ),
    bounded M (iterate boundaryX boundaryY scale steps u) :=
  @iterate_bounded

example : ∀ {G : PeriodicGrid} (boundaryX boundaryY : Boundary) {scale M lower upper : ℝ} {u : State G}
    (_hscale : 0 ≤ scale) (_hcfl : 2 * scale * M ≤ 1 / 3) (_hu : bounded M u)
    (_hrange : inRange lower upper u) (steps : ℕ),
    inRange lower upper (iterate boundaryX boundaryY scale steps u) :=
  @iterate_inRange

example : ∀ {G : PeriodicGrid} (boundaryX boundaryY : Boundary) (dt dx : ℝ) (_hdx : 0 < dx) (u : State G),
    mass dx (euler boundaryX boundaryY (dt / dx) u) = mass dx u + dx * dt * netTransfer boundaryX boundaryY u :=
  @euler_mass_balance

example : ∀ {G : PeriodicGrid} (boundaryX boundaryY : Boundary) (dt dx : ℝ) (_hdx : 0 < dx) (u : State G),
    mass dx (ssprk2 boundaryX boundaryY (dt / dx) u) = mass dx u + transferIncrement boundaryX boundaryY dt dx u :=
  @ssprk2_mass_balance

example : ∀ {G : PeriodicGrid} (boundaryX boundaryY : Boundary) (dt dx : ℝ) (_hdx : 0 < dx) (u : State G) (steps : ℕ),
    mass dx (iterate boundaryX boundaryY (dt / dx) steps u) = mass dx u +
      ∑ k ∈ Finset.range steps,
        transferIncrement boundaryX boundaryY dt dx (iterate boundaryX boundaryY (dt / dx) k u) :=
  @iterate_mass_balance

example : ∀ {G : PeriodicGrid} (scale : ℝ) (u : State G),
    (∑ y, ∑ x, euler .periodic .periodic scale u x y) = ∑ y, ∑ x, u x y :=
  @euler_periodic_sum

example : ∀ {G : PeriodicGrid} (scale : ℝ) (u : State G),
    (∑ y, ∑ x, ssprk2 .periodic .periodic scale u x y) = ∑ y, ∑ x, u x y :=
  @ssprk2_periodic_sum

example : ∀ {G : PeriodicGrid} (scale : ℝ) (steps : ℕ) (u : State G),
    (∑ y, ∑ x, iterate .periodic .periodic scale steps u x y) = ∑ y, ∑ x, u x y :=
  @iterate_periodic_sum

example : ∀ {G : PeriodicGrid} (boundaryX boundaryY : Boundary) (scale : ℝ) (u : G.State),
    euler boundaryX boundaryY scale (liftX u) = liftX (BurgersLine.euler boundaryX scale u) :=
  @euler_reduce_x

example : ∀ {G : PeriodicGrid} (boundaryX boundaryY : Boundary) (scale : ℝ) (u : G.State),
    euler boundaryX boundaryY scale (liftY u) = liftY (BurgersLine.euler boundaryY scale u) :=
  @euler_reduce_y

example : ∀ {G : PeriodicGrid} (boundaryX boundaryY : Boundary) (scale : ℝ) (u : G.State),
    ssprk2 boundaryX boundaryY scale (liftX u) = liftX (BurgersLine.ssprk2 boundaryX scale u) :=
  @ssprk2_reduce_x

example : ∀ {G : PeriodicGrid} (boundaryX boundaryY : Boundary) (scale : ℝ) (u : G.State),
    ssprk2 boundaryX boundaryY scale (liftY u) = liftY (BurgersLine.ssprk2 boundaryY scale u) :=
  @ssprk2_reduce_y

example : ∀ {G : PeriodicGrid} (boundaryX boundaryY : Boundary) (scale : ℝ) (steps : ℕ) (u : G.State),
    iterate boundaryX boundaryY scale steps (liftX u) = liftX (BurgersEvolution.iterate boundaryX scale steps u) :=
  @iterate_reduce_x

example : ∀ {G : PeriodicGrid} (boundaryX boundaryY : Boundary) (scale : ℝ) (steps : ℕ) (u : G.State),
    iterate boundaryX boundaryY scale steps (liftY u) = liftY (BurgersEvolution.iterate boundaryY scale steps u) :=
  @iterate_reduce_y

end CourantKernel.BurgersPlane
