import CourantKernel.GeneratedBurgersWaves

namespace CourantKernel.GeneratedBurgersWaves
open PeriodicGrid
open BurgersLine (Boundary)
open scoped BigOperators Classical

example : ∀ (westLeft westRight eastLeft eastRight
    westJump eastJump westSpeed eastSpeed : ℝ),
    plusWave westLeft westRight westJump westSpeed +
        minusWave eastLeft eastRight eastJump eastSpeed + (eastLeft - westRight) =
      sharedFlux eastLeft eastRight eastJump eastSpeed -
        sharedFlux westLeft westRight westJump westSpeed :=
  @wave_flux_difference

example : ∀ (interior ghost fluxInterior fluxGhost speed : ℝ)
    (_hTrace : ghost = interior) (_hFlux : fluxGhost = fluxInterior),
    minusWave fluxInterior fluxGhost (ghost - interior) speed = 0 ∧
    plusWave fluxInterior fluxGhost (ghost - interior) speed = 0 ∧
    sharedFlux fluxInterior fluxGhost (ghost - interior) speed = fluxInterior :=
  @open_cut

example : ∀ (cutWest cutEast : Prop)
    (qWestLeft qWestRight qEastLeft qEastRight
      westLeft westRight eastLeft eastRight westSpeed eastSpeed : ℝ)
    (_hWest : cutWest → qWestLeft = qWestRight ∧ westLeft = westRight)
    (_hEast : cutEast → qEastRight = qEastLeft ∧ eastRight = eastLeft),
    (if cutWest then 0 else plusWave westLeft westRight (qWestRight - qWestLeft) westSpeed) +
        (if cutEast then 0 else minusWave eastLeft eastRight (qEastRight - qEastLeft) eastSpeed) +
        (eastLeft - westRight) =
      (if cutEast then eastLeft else sharedFlux eastLeft eastRight (qEastRight - qEastLeft) eastSpeed) -
        (if cutWest then westRight else sharedFlux westLeft westRight (qWestRight - qWestLeft) westSpeed) :=
  @wave_flux_difference_with_cuts

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (u : State G) (j : Cell G),
    reconstruct boundary u j = (BurgersLine.leftTrace boundary u j, BurgersLine.rightTrace boundary u j) :=
  @reconstruct_eq

example : ∀ (left right : ℝ),
    waves left right = (BurgersLine.nativeMinus left right, BurgersLine.nativePlus left right) :=
  @waves_eq

example : ∀ {G : PeriodicGrid} (u : State G),
    let left := (reconstruct .openEnds u 0).1
    let right := (reconstruct .openEnds u (-1)).2
    let ghost := endpointGhosts u
    left = ghost.1 ∧ right = ghost.2 ∧
      physicalFlux left = physicalFlux ghost.1 ∧ physicalFlux right = physicalFlux ghost.2 :=
  @copied_endpoints

example : ∀ {G : PeriodicGrid} (u : State G),
    faceWaves .openEnds u (-1) = (0, 0) :=
  @cut_waves_eq_zero

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (u : State G),
    transfer boundary u = BurgersLine.transfer boundary u :=
  @transfer_eq

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (scale : ℝ),
    euler (G := G) boundary scale = BurgersLine.euler boundary scale :=
  @euler_eq

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (scale : ℝ),
    ssprk2 (G := G) boundary scale = BurgersLine.ssprk2 boundary scale :=
  @ssprk2_eq

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (dt dx : ℝ) (u : State G),
    transferIncrement boundary dt dx u = GeneratedBurgers.transferIncrement boundary dt dx u :=
  @transferIncrement_eq_shared

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (scale : ℝ)
    (steps : ℕ) (u : State G),
    iterate boundary scale steps u = GeneratedBurgers.iterate boundary scale steps u :=
  @iterate_eq_shared

example : ∀ {G : PeriodicGrid} (boundary : Boundary) (dt dx : ℝ)
    (_hDx : 0 < dx) (u : State G) (steps : ℕ),
    BurgersEvolution.mass dx (iterate boundary (dt / dx) steps u) =
      BurgersEvolution.mass dx u +
        ∑ k ∈ Finset.range steps, transferIncrement boundary dt dx (iterate boundary (dt / dx) k u) :=
  @iterate_mass_balance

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

end CourantKernel.GeneratedBurgersWaves
