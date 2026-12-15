import CourantKernel.GeneratedMaxwell

namespace CourantKernel.GeneratedMaxwell.Deployment
open MaxwellLine (Wave)

private def lineGrid : PeriodicGrid := ⟨4, by decide⟩

private noncomputable def pulse : MaxwellLine.State lineGrid := fun j =>
  if j = 0 then ⟨0, 1, 0, 0, 0, 1⟩ else ⟨0, 0, 0, 0, 0, 0⟩

-- A positive-moving characteristic loses one fifth of its peak electric field
-- in the first Euler stage at scale 1/5.
example : (euler (1 / 5) (MaxwellPlane.embed .x pulse) 0 0).ey = 4 / 5 := by
  rw [euler_eq, MaxwellPlane.euler_embed]
  norm_num (config := { decide := true })
    [MaxwellPlane.embed, MaxwellLine.euler, MaxwellLine.leftTrace, MaxwellLine.rightTrace,
    MaxwellLine.halfSlope, MaxwellLine.projectState, MaxwellLine.project, MaxwellLine.speed,
    MaxwellLine.sign, MaxwellLine.pair, MaxwellLine.cMinmod, MaxwellLine.decode, MaxwellLine.flux,
    MaxwellLine.fluctuationPlus, MaxwellLine.fluctuationMinus, MaxwellLine.volume,
    MaxwellLine.add, MaxwellLine.sub, MaxwellLine.scaleField, pulse]

private def square : PeriodicGrid := ⟨100, by decide⟩

-- Exact real scale for T = 137/1000, dx = 1/100, and 69 steps.
private noncomputable def diagonalScale : ℝ := 137 / 690

example : 0 < diagonalScale ∧ 2 * diagonalScale ≤ 2 / 5 := by
  norm_num [diagonalScale]

example (c : MaxwellPlane.Component) (u : MaxwellPlane.State square) :
    MaxwellPlane.componentSum c ((ssprk2 diagonalScale)^[69] u) = MaxwellPlane.componentSum c u :=
  iterate_component_sum c diagonalScale 69 u

-- The variation claim applies to embedded lines, at the same scale as the
-- diagonal test. The binary64 run and diagonal field accuracy are checked separately.
example (wave : Wave) (u : MaxwellLine.State square) (j : square.Cell) :
    PeriodicGrid.totalVariation
        (MaxwellLine.projectState .x .first wave
          (MaxwellPlane.slice .x ((ssprk2 diagonalScale)^[69] (MaxwellPlane.embed .x u)) j)) ≤
      PeriodicGrid.totalVariation (MaxwellLine.projectState .x .first wave u) := by
  have h := MaxwellPlane.plan_cfl wave diagonalScale
    (by norm_num [diagonalScale]) (by norm_num [diagonalScale])
  simpa only [div_one] using
    iterate_embed_characteristic_tvd .x .first wave diagonalScale 1 h 69 u j

end CourantKernel.GeneratedMaxwell.Deployment
