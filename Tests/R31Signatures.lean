import CourantKernel.ViscousLine

namespace CourantKernel.ViscousLine

open PeriodicGrid
open BurgersLine (bounded)
open BurgersEvolution (inRange mass)
open scoped BigOperators

example : ∀ (left right α M : ℝ) (_hα : 0 < α)
    (_hz : |(left + right) / 2| ≤ α) (_hM : α ≤ M),
    let z := (left + right) / 2
    let jump := right - left
    let fluxJump := BurgersLine.physicalFlux right - BurgersLine.physicalFlux left
    (-α) * ((jump - fluxJump / α) / 2) = (z - α) / 2 * jump ∧
    α * ((jump + fluxJump / α) / 2) = (z + α) / 2 * jump ∧
    0 ≤ (α - z) / 2 ∧ (α - z) / 2 ≤ M ∧ 0 ≤ (α + z) / 2 ∧ (α + z) / 2 ≤ M :=
  @lf_split_general

example : ∀ {G : PeriodicGrid} {M : ℝ} {u : State G}
    (_hu : bounded M u) (j : Cell G),
    |BurgersLine.secant .periodic u j| ≤ BurgersLine.speed .periodic u j ∧
    BurgersLine.speed .periodic u j ≤ M :=
  @pinned_speed_bounds

example : ∀ (left right : ℝ),
    BurgersLine.localSpeed left right = 0 ↔ left = 0 ∧ right = 0 :=
  @zero_pair_denominator

example :
    BurgersLine.nativeMinus 0 0 = 0 ∧ BurgersLine.nativePlus 0 0 = 0 :=
  @zero_pair_fluctuations

example : ∀ (left right : ℝ),
    BurgersLine.guardedPublicMinus left right = BurgersLine.nativeMinus left right ∧
    BurgersLine.guardedPublicPlus left right = BurgersLine.nativePlus left right :=
  @guarded_public_waves_eq_native

example : ∀ {G : PeriodicGrid} (u : State G) (j : Cell G),
    let jump := BurgersLine.leftTrace .periodic u (j + 1) - BurgersLine.rightTrace .periodic u j
    let z := BurgersLine.secant .periodic u j
    let α := BurgersLine.speed .periodic u j
    BurgersLine.fluctuationMinus .periodic u j = (z - α) / 2 * jump ∧
    BurgersLine.fluctuationPlus .periodic u j = (z + α) / 2 * jump :=
  @pinned_reconstructed_split

example : ∀ (ν dx x left right : ℝ),
    ν * ((right - left) / ((x + dx) - x)) = (ν / dx) * (right - left) :=
  @centered_flux_eq_gradient

example : ∀ {G : PeriodicGrid} (ν dt dx : ℝ) (u : State G) (j : Cell G),
    euler ν dt dx u j = u j - (dt / dx) * (numericalFlux ν dx u j - numericalFlux ν dx u (j - 1)) :=
  @euler_eq_flux_difference

example : ∀ {G : PeriodicGrid} (ν dt dx : ℝ) (u : State G) (j : Cell G)
    (_hdx : 0 < dx),
    euler ν dt dx u j = BurgersLine.euler .periodic (dt / dx) u j +
      diffusionWeight ν dt dx * (neighborAverage u j - u j) :=
  @euler_eq_add_average

example : ∀ {G : PeriodicGrid} (ν dt dx : ℝ) (u : State G)
    (_hdx : 0 < dx) (_hw : diffusionWeight ν dt dx < 1),
    euler ν dt dx u = blend (diffusionWeight ν dt dx)
      (BurgersLine.euler .periodic ((dt / dx) / (1 - diffusionWeight ν dt dx)) u) (neighborAverage u) :=
  @euler_eq_blend

example : ∀ {G : PeriodicGrid} (ν dt dx : ℝ) (u : State G)
    (_hdx : 0 < dx) (_hw : diffusionWeight ν dt dx = 0),
    euler ν dt dx u = BurgersLine.euler .periodic (dt / dx) u :=
  @euler_zero_diffusion_weight

example : ∀ {G : PeriodicGrid} {ν dt dx M : ℝ} {u : State G}
    (_h : Admissible ν dt dx M) (_hu : bounded M u),
    0 ≤ diffusionWeight ν dt dx ∧ diffusionWeight ν dt dx ≤ 1 :=
  @diffusionWeight_bounds

example : ∀ {ν dt dx M : ℝ} (_h : Admissible ν dt dx M)
    (_hw : diffusionWeight ν dt dx < 1),
    0 ≤ (dt / dx) / (1 - diffusionWeight ν dt dx) ∧
    ((dt / dx) / (1 - diffusionWeight ν dt dx)) * M ≤ 1 / 3 :=
  @inviscid_blend_cfl

example : ∀ {G : PeriodicGrid} {ν dt dx M : ℝ} {u : State G}
    (_h : Admissible ν dt dx M) (_hu : bounded M u) (_hw : diffusionWeight ν dt dx = 1),
    M = 0 ∧ euler ν dt dx u = neighborAverage u :=
  @euler_pure_averaging

example : ∀ {G : PeriodicGrid} {ν dt dx M lower upper : ℝ} {u : State G}
    (_h : Admissible ν dt dx M) (_hu : bounded M u) (_hrange : inRange lower upper u),
    inRange lower upper (euler ν dt dx u) :=
  @euler_inRange

example : ∀ {G : PeriodicGrid} {ν dt dx M : ℝ} {u : State G}
    (_h : Admissible ν dt dx M) (_hu : bounded M u),
    totalVariation (euler ν dt dx u) ≤ totalVariation u :=
  @euler_tvd

example : ∀ {G : PeriodicGrid} (ν dt dx : ℝ) (u : State G),
    mass dx (euler ν dt dx u) = mass dx u :=
  @euler_periodic_mass

example : ∀ {G : PeriodicGrid} {ν dt dx M lower upper : ℝ} {u : State G}
    (_h : Admissible ν dt dx M) (_hu : bounded M u) (_hrange : inRange lower upper u),
    inRange lower upper (ssprk2 ν dt dx u) :=
  @ssprk2_inRange

example : ∀ {G : PeriodicGrid} {ν dt dx M : ℝ} {u : State G}
    (_h : Admissible ν dt dx M) (_hu : bounded M u),
    totalVariation (ssprk2 ν dt dx u) ≤ totalVariation u :=
  @ssprk2_tvd

example : ∀ {G : PeriodicGrid} (ν dt dx : ℝ) (u : State G),
    mass dx (ssprk2 ν dt dx u) = mass dx u :=
  @ssprk2_periodic_mass

example : ∀ {G : PeriodicGrid} {ν dt dx M lower upper : ℝ} {u : State G}
    (_h : Admissible ν dt dx M) (_hu : bounded M u) (_hrange : inRange lower upper u) (steps : ℕ),
    inRange lower upper (iterate ν dt dx steps u) :=
  @iterate_inRange

example : ∀ {G : PeriodicGrid} {ν dt dx M : ℝ} {u : State G}
    (_h : Admissible ν dt dx M) (_hu : bounded M u) (steps : ℕ),
    totalVariation (iterate ν dt dx steps u) ≤ totalVariation u :=
  @iterate_tvd

example : ∀ {G : PeriodicGrid} (ν dt dx : ℝ) (u : State G) (steps : ℕ),
    mass dx (iterate ν dt dx steps u) = mass dx u :=
  @iterate_periodic_mass

-- The periodic proofs also apply when cell neighbors repeat.
example (u : State ⟨1, by norm_num⟩) (ν dt dx : ℝ) (steps : ℕ) :
    mass dx (iterate ν dt dx steps u) = mass dx u :=
  iterate_periodic_mass ν dt dx u steps

example (u : State ⟨2, by norm_num⟩) {ν dt dx M : ℝ}
    (h : Admissible ν dt dx M) (hu : bounded M u) (steps : ℕ) :
    totalVariation (iterate ν dt dx steps u) ≤ totalVariation u :=
  iterate_tvd h hu steps

end CourantKernel.ViscousLine
