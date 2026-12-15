import CourantKernel.MaxwellLine

namespace CourantKernel.MaxwellLine

example : ∀ {G : PeriodicGrid} (axis : Axis) (pol : Polarization)
    (wave : Wave) (dt dx : ℝ) (_hstep : SignedUpwind.StepAdmissible dt dx) (u : State G),
    projectState axis pol wave (euler axis (dt/dx) u) =
      Minmod.update (speed wave) dt dx (projectState axis pol wave u) :=
  @project_euler_eq_minmod

example : ∀ {G : PeriodicGrid} (axis : Axis) (pol : Polarization)
    (wave : Wave) (dt dx : ℝ) (_hstep : SignedUpwind.StepAdmissible dt dx) (u : State G),
    projectState axis pol wave (ssprk2 axis (dt/dx) u) =
      scalarSSPRK2 (speed wave) dt dx (projectState axis pol wave u) :=
  @project_ssprk2_eq_minmod

example : ∀ {G : PeriodicGrid} (axis : Axis) (pol : Polarization)
    (wave : Wave) (dt dx : ℝ) (_hCFL : Minmod.CFL (speed wave) dt dx) (u : State G),
    PeriodicGrid.totalVariation (projectState axis pol wave (ssprk2 axis (dt/dx) u)) ≤
      PeriodicGrid.totalVariation (projectState axis pol wave u) :=
  @ssprk2_characteristic_tvd

example : ∀ {G : PeriodicGrid} (axis : Axis) (pol : Polarization)
    (dt dx : ℝ) (_hstep : SignedUpwind.StepAdmissible dt dx) (u : State G),
    GridOperator.mass (G := G) (fun j => (pair axis pol (ssprk2 axis (dt/dx) u j)).1) =
      GridOperator.mass (G := G) (fun j => (pair axis pol (u j)).1) ∧
    GridOperator.mass (G := G) (fun j => (pair axis pol (ssprk2 axis (dt/dx) u j)).2) =
      GridOperator.mass (G := G) (fun j => (pair axis pol (u j)).2) :=
  @ssprk2_pair_mass

example : ∀ {G : PeriodicGrid} (axis : Axis) (scale : ℝ)
    (u : State G) (j : G.Cell),
    longitudinal axis (ssprk2 axis scale u j) = longitudinal axis (u j) :=
  @ssprk2_longitudinal

end CourantKernel.MaxwellLine
