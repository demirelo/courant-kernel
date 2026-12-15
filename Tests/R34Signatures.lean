import CourantKernel.Pulse

namespace CourantKernel.Pulse
open PeriodicGrid

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ),
    advance (G := G) a dt dx = LimitedWave.advance a dt dx :=
  @advance_eq_limitedWave

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ) (k : ℕ) (u : State G),
    GridOperator.mass (iterate a dt dx k u) = GridOperator.mass u :=
  @iterate_mass

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ) (_h : SignedUpwind.CFL a dt dx)
    (k : ℕ) (u : State G),
    totalVariation (iterate a dt dx (k + 1) u) ≤ totalVariation (iterate a dt dx k u) :=
  @iterate_step_tvd

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ) (_h : SignedUpwind.CFL a dt dx)
    (k : ℕ) (u : State G),
    totalVariation (iterate a dt dx k u) ≤ totalVariation u :=
  @iterate_tvd

end CourantKernel.Pulse
