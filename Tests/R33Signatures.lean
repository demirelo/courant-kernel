import CourantKernel.ViscousGrids

namespace CourantKernel.ViscousGrids

open scoped BigOperators

example : ∀ (d : Dimension) {ν dt dx M : ℝ} (_h : Admissible d ν dt dx M),
    ViscousLine.Admissible ν ((d.count : ℝ) * dt) dx M :=
  @line_admissible

example : ∀ {d : Dimension} {G : PeriodicGrid} (ν dt dx : ℝ) (u : State d G) (p : Point d G),
    euler ν dt dx u p = (1 / (d.count : ℝ)) *
      ∑ axis, ViscousLine.euler ν ((d.count : ℝ) * dt) dx (line u p axis) (p axis) :=
  @euler_eq_mean

example : ∀ {d : Dimension} {G : PeriodicGrid} (ν dx : ℝ) (u : State d G)
    (p : Point d G) (axis : Axis d) (_hdx : 0 < dx),
    directionalChange ν dx u p axis = faceFlux ν dx u p axis - faceFlux ν dx u (shift p axis (-1)) axis :=
  @directionalChange_eq_flux_difference

example : ∀ {d : Dimension} {G : PeriodicGrid} (ν dt dx : ℝ) (u : State d G)
    (p : Point d G) (_hdx : 0 < dx),
    euler ν dt dx u p = u p - (dt / dx) *
      ∑ axis, (faceFlux ν dx u p axis - faceFlux ν dx u (shift p axis (-1)) axis) :=
  @euler_eq_flux_divergences

example : ∀ {d : Dimension} {G : PeriodicGrid} (ν dt dx : ℝ) (u : State d G) (_hdx : 0 < dx),
    mass dx (euler ν dt dx u) = mass dx u :=
  @euler_periodic_mass

example : ∀ {d : Dimension} {G : PeriodicGrid} (ν dt dx : ℝ) (u : State d G) (_hdx : 0 < dx),
    mass dx (ssprk2 ν dt dx u) = mass dx u :=
  @ssprk2_periodic_mass

example : ∀ {d : Dimension} {G : PeriodicGrid} (ν dt dx : ℝ) (u : State d G) (steps : ℕ)
    (_hdx : 0 < dx),
    mass dx (iterate ν dt dx steps u) = mass dx u :=
  @iterate_periodic_mass

example : ∀ {d : Dimension} {G : PeriodicGrid} {ν dt dx M lo hi : ℝ} {u : State d G}
    (_h : Admissible d ν dt dx M) (_hu : bounded M u) (_hrange : inRange lo hi u),
    inRange lo hi (euler ν dt dx u) :=
  @euler_inRange

example : ∀ {d : Dimension} {G : PeriodicGrid} {ν dt dx M lo hi : ℝ} {u : State d G}
    (_h : Admissible d ν dt dx M) (_hu : bounded M u) (_hrange : inRange lo hi u),
    inRange lo hi (ssprk2 ν dt dx u) :=
  @ssprk2_inRange

example : ∀ {d : Dimension} {G : PeriodicGrid} {ν dt dx M : ℝ} {u : State d G}
    (_h : Admissible d ν dt dx M) (_hu : bounded M u) (steps : ℕ),
    bounded M (iterate ν dt dx steps u) :=
  @iterate_bounded

example : ∀ {d : Dimension} {G : PeriodicGrid} {ν dt dx M lo hi : ℝ} {u : State d G}
    (_h : Admissible d ν dt dx M) (_hu : bounded M u) (_hrange : inRange lo hi u) (steps : ℕ),
    inRange lo hi (iterate ν dt dx steps u) :=
  @iterate_inRange

example : ∀ {d : Dimension} (ν b t : ℝ) (active : Axis d) (p : Coordinates d)
    (_hν : 0 < ν) (_ht : 0 ≤ t),
    Solves ν (axisField ν b active) t p :=
  @axis_pde

example : ∀ {d : Dimension} (ν b t : ℝ) (p : Coordinates d) (_hν : 0 < ν) (_ht : 0 ≤ t),
    deriv (fun s => diagonalField ν b s p) t =
      (d.count : ℝ) * deriv (fun s => ColeHopf.u ν b s (∑ axis, p axis)) ((d.count : ℝ) * t) :=
  @diagonal_time_deriv

example : ∀ {d : Dimension} (ν b t : ℝ) (p : Coordinates d) (axis : Axis d)
    (_hν : 0 < ν) (_ht : 0 ≤ t),
    deriv (spatialProfile (diagonalField ν b t) p axis) (p axis) =
      deriv (ColeHopf.u ν b ((d.count : ℝ) * t)) (∑ i, p i) ∧
    deriv (deriv (spatialProfile (diagonalField ν b t) p axis)) (p axis) =
      deriv (deriv (ColeHopf.u ν b ((d.count : ℝ) * t))) (∑ i, p i) :=
  @diagonal_spatial_derivs

example : ∀ {d : Dimension} (ν b t : ℝ) (p : Coordinates d) (_hν : 0 < ν) (_ht : 0 ≤ t),
    Solves ν (diagonalField ν b) t p :=
  @diagonal_pde

example : ∀ {d : Dimension} (b t : ℝ) (axis : Axis d) (p : Coordinates d) (_ht : 0 ≤ t),
    |axisField (1 / 64) b axis t p - b| ≤ Real.pi / 16 :=
  @axis_field_speed_bound

example : ∀ {d : Dimension} (b t : ℝ) (p : Coordinates d) (_ht : 0 ≤ t),
    |diagonalField (1 / 64) b t p - b| ≤ Real.pi / 16 :=
  @diagonal_field_speed_bound

-- The square and cube use two and three line stages, respectively.
example {G : PeriodicGrid} (ν dt dx : ℝ) (u : State .square G) (p : Point .square G) :
    euler ν dt dx u p = (1 / 2) * ∑ axis, ViscousLine.euler ν (2 * dt) dx (line u p axis) (p axis) :=
  euler_eq_mean ν dt dx u p

example {G : PeriodicGrid} (ν dt dx : ℝ) (u : State .cube G) (p : Point .cube G) :
    euler ν dt dx u p = (1 / 3) * ∑ axis, ViscousLine.euler ν (3 * dt) dx (line u p axis) (p axis) :=
  euler_eq_mean ν dt dx u p

-- The diagonal equations include the initial time with the actual dimension count.
example (b : ℝ) (p : Coordinates .square) : Solves (1 / 64) (diagonalField (1 / 64) b) 0 p :=
  diagonal_pde (1 / 64) b 0 p (by norm_num) (by norm_num)

example (b : ℝ) (p : Coordinates .cube) : Solves (1 / 64) (diagonalField (1 / 64) b) 0 p :=
  diagonal_pde (1 / 64) b 0 p (by norm_num) (by norm_num)

end CourantKernel.ViscousGrids
