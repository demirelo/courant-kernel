import CourantKernel.MaxwellPlane

namespace CourantKernel.MaxwellPlane
open MaxwellLine (Axis Polarization Wave)

example : ∀ {G : PeriodicGrid} (axis : Axis) (scale : ℝ)
    (u : MaxwellLine.State G) (j : G.Cell),
    MaxwellLine.longitudinal axis (MaxwellLine.euler axis scale u j) =
      MaxwellLine.longitudinal axis (u j) :=
  @line_euler_longitudinal

example : ∀ {G : PeriodicGrid} (axis : Axis) (c : Component) (scale : ℝ)
    (u : MaxwellLine.State G),
    GridOperator.mass (fun j => component c (MaxwellLine.euler axis scale u j)) =
      GridOperator.mass (fun j => component c (u j)) :=
  @line_euler_component_sum

example : ∀ {G : PeriodicGrid} (c : Component) (scale : ℝ) (u : State G),
    componentSum c (euler scale u) = componentSum c u :=
  @euler_component_sum

example : ∀ {G : PeriodicGrid} (c : Component) (scale : ℝ) (u : State G),
    componentSum c (ssprk2 scale u) = componentSum c u :=
  @ssprk2_component_sum

example : ∀ {G : PeriodicGrid} (c : Component) (scale : ℝ) (steps : ℕ)
    (u : State G),
    componentSum c ((ssprk2 scale)^[steps] u) = componentSum c u :=
  @iterate_component_sum

example : ∀ {G : PeriodicGrid} (axis : Axis) (u : State G),
    ConstantAcross axis u ↔ ∃ line : MaxwellLine.State G, u = embed axis line :=
  @constantAcross_iff_embed

example : ∀ {G : PeriodicGrid} (axis : Axis) (scale : ℝ) (u : MaxwellLine.State G),
    euler scale (embed axis u) = embed axis (MaxwellLine.euler axis scale u) :=
  @euler_embed

example : ∀ {G : PeriodicGrid} (axis : Axis) (scale : ℝ) (u : MaxwellLine.State G),
    ssprk2 scale (embed axis u) = embed axis (MaxwellLine.ssprk2 axis scale u) :=
  @ssprk2_embed

example : ∀ {G : PeriodicGrid} (axis : Axis) (scale : ℝ) (steps : ℕ)
    (u : MaxwellLine.State G),
    (ssprk2 scale)^[steps] (embed axis u) = embed axis ((MaxwellLine.ssprk2 axis scale)^[steps] u) :=
  @iterate_embed

example : ∀ (wave : Wave) (scale : ℝ) (_hscale : 0 ≤ scale)
    (_hsum : 2 * scale ≤ 2 / 5),
    Minmod.CFL (MaxwellLine.speed wave) scale 1 :=
  @plan_cfl

example : ∀ {G : PeriodicGrid}
    (axis : Axis) (pol : Polarization) (wave : Wave) (dt dx : ℝ)
    (_hCFL : Minmod.CFL (MaxwellLine.speed wave) dt dx) (steps : ℕ)
    (u : MaxwellLine.State G) (j : G.Cell),
    PeriodicGrid.totalVariation
        (MaxwellLine.projectState axis pol wave (slice axis ((ssprk2 (dt / dx))^[steps] (embed axis u)) j)) ≤
      PeriodicGrid.totalVariation (MaxwellLine.projectState axis pol wave u) :=
  @iterate_embed_characteristic_tvd

end CourantKernel.MaxwellPlane
