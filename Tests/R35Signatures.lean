import CourantKernel.GeneratedMaxwell

namespace CourantKernel.GeneratedMaxwell
open MaxwellLine (Axis Polarization Wave)

example : ∀ {G : PeriodicGrid} (axis : Axis) (u : MaxwellLine.State G) (j : G.Cell),
    reconstruct axis u j = (MaxwellLine.leftTrace axis u j, MaxwellLine.rightTrace axis u j) :=
  @reconstruct_eq

example : ∀ {G : PeriodicGrid} (axis : Axis) (left right : MaxwellLine.State G) (j : G.Cell),
    fluctuations axis left right j =
      (MaxwellLine.fluctuationMinus axis (left j) (right (j + 1)),
       MaxwellLine.fluctuationPlus axis (left j) (right (j + 1))) :=
  @fluctuations_eq

example : ∀ {G : PeriodicGrid} (axis : Axis) (left right : MaxwellLine.State G) (j : G.Cell),
    volume axis left right j = MaxwellLine.volume axis (left j) (right j) :=
  @volume_eq

example : ∀ {G : PeriodicGrid} (scale : ℝ), euler (G := G) scale = MaxwellPlane.euler scale :=
  @euler_eq

example : ∀ {G : PeriodicGrid} (scale : ℝ), ssprk2 (G := G) scale = MaxwellPlane.ssprk2 scale :=
  @ssprk2_eq

example : ∀ {G : PeriodicGrid} (c : MaxwellPlane.Component) (scale : ℝ)
    (steps : ℕ) (u : MaxwellPlane.State G),
    MaxwellPlane.componentSum c ((ssprk2 scale)^[steps] u) = MaxwellPlane.componentSum c u :=
  @iterate_component_sum

example : ∀ {G : PeriodicGrid} (axis : Axis) (pol : Polarization) (wave : Wave) (dt dx : ℝ)
    (_hCFL : Minmod.CFL (MaxwellLine.speed wave) dt dx) (steps : ℕ) (u : MaxwellLine.State G) (j : G.Cell),
    PeriodicGrid.totalVariation
        (MaxwellLine.projectState axis pol wave
          (MaxwellPlane.slice axis ((ssprk2 (dt / dx))^[steps] (MaxwellPlane.embed axis u)) j)) ≤
      PeriodicGrid.totalVariation (MaxwellLine.projectState axis pol wave u) :=
  @iterate_embed_characteristic_tvd

end CourantKernel.GeneratedMaxwell
