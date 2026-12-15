import CourantKernel.GeneratedBurgers

namespace CourantKernel.GeneratedBurgers
open PeriodicGrid
open BurgersLine (Boundary)
open scoped BigOperators

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (u : State G) (j : Cell G),
    reconstruct boundary u j = (BurgersLine.leftTrace boundary u j, BurgersLine.rightTrace boundary u j) :=
  @reconstruct_eq

example : ∀ (left right : ℝ),
    faceFlux left right =
      (1 / 2) * (BurgersLine.physicalFlux left + BurgersLine.physicalFlux right) -
        (1 / 2) * (BurgersLine.localSpeed left right * (right - left)) :=
  @faceFlux_eq

example : ∀ (left right : ℝ),
    (right - left) * faceFlux left right ≤ (right ^ 3 - left ^ 3) / 6 :=
  @faceFlux_entropy

example : ∀ {G : PeriodicGrid} (u : State G),
    (boundaryValues .openEnds u).1 = BurgersLine.physicalFlux (u 0) ∧
      (boundaryValues .openEnds u).2.1 = BurgersLine.physicalFlux (u (-1)) :=
  @cut_face_eq

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (u : State G),
    transfer boundary u = BurgersLine.transfer boundary u :=
  @transfer_eq

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (scale : ℝ),
    euler (G := G) boundary scale = BurgersLine.euler boundary scale :=
  @euler_eq

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (scale : ℝ),
    ssprk2 (G := G) boundary scale = BurgersLine.ssprk2 boundary scale :=
  @ssprk2_eq

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (dt dx : ℝ) (_hdx : 0 < dx) (u : State G),
    BurgersEvolution.mass dx (euler boundary (dt / dx) u) =
      BurgersEvolution.mass dx u + dt * transfer boundary u :=
  @euler_mass_balance

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (dt dx : ℝ) (_hdx : 0 < dx) (u : State G),
    BurgersEvolution.mass dx (ssprk2 boundary (dt / dx) u) =
      BurgersEvolution.mass dx u + transferIncrement boundary dt dx u :=
  @ssprk2_mass_balance

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (dt dx : ℝ) (_hdx : 0 < dx)
    (u : State G) (steps : ℕ),
    BurgersEvolution.mass dx (iterate boundary (dt / dx) steps u) = BurgersEvolution.mass dx u +
      ∑ k ∈ Finset.range steps, transferIncrement boundary dt dx (iterate boundary (dt / dx) k u) :=
  @iterate_mass_balance

example : ∀ {G : PeriodicGrid} (boundary : Boundary) {scale M lower upper : ℝ}
    {u : State G} (_hscale : 0 ≤ scale) (_hcfl : scale * M ≤ 1 / 3) (_hu : BurgersLine.bounded M u)
    (_hrange : BurgersEvolution.inRange lower upper u) (steps : ℕ),
    BurgersEvolution.inRange lower upper (iterate boundary scale steps u) :=
  @iterate_inRange

example : ∀ {G : PeriodicGrid} (boundary : Boundary) {scale M : ℝ}
    {u : State G} (_hscale : 0 ≤ scale) (_hcfl : scale * M ≤ 1 / 3) (_hu : BurgersLine.bounded M u)
    (steps : ℕ),
    BurgersEvolution.totalVariation boundary (iterate boundary scale steps u) ≤
      BurgersEvolution.totalVariation boundary u :=
  @iterate_tvd

private def exampleGrid : PeriodicGrid := ⟨3, by decide⟩

private noncomputable def examplePulse : State exampleGrid := fun j => if j = 0 then 1 else 0

-- The exact real Euler step changes the first cell and admits net influx at positive scale.
example : 0 < (1 / 4 : ℝ) ∧ euler .openEnds (1 / 4) examplePulse 0 = 15 / 16 ∧
    transfer .openEnds examplePulse = 1 / 2 := by
  refine ⟨by norm_num, ?_, ?_⟩
  · rw [euler_eq]
    norm_num (config := { decide := true })
      [examplePulse, BurgersLine.euler, BurgersLine.fluctuationPlus, BurgersLine.fluctuationMinus,
      BurgersLine.activeFace, BurgersLine.nativePlus, BurgersLine.nativeMinus, BurgersLine.volume,
      BurgersLine.leftTrace, BurgersLine.rightTrace, BurgersLine.slope, BurgersLine.nativeMinmod,
      BurgersLine.difference, BurgersLine.physicalFlux, BurgersLine.localSpeed]
  · rw [transfer_eq]
    norm_num (config := { decide := true }) [examplePulse, BurgersLine.transfer, BurgersLine.physicalFlux]

end CourantKernel.GeneratedBurgers
