import CourantKernel.MatrixWave

namespace CourantKernel.MatrixWave
open scoped BigOperators Classical

example : ∀ {n : ℕ} (A : FluxMatrix n),
    minusProjection A + zeroProjection A + plusProjection A = 1 :=
  @projection_partition

example : ∀ {n : ℕ} (A : FluxMatrix n),
    plusProjection A - minusProjection A = A :=
  @flux_projection_difference

example : ∀ (a b : ℝ),
    strictMinmod a b = Minmod.sourceMinmod a b :=
  @strict_minmod_eq

example : ∀ {n : ℕ} (A encode decode : FluxMatrix n)
    (rows : Fin n → BlockRow n) (_hRows : CanonicalRows A rows)
    (_hEncode : encode.mulVec = blockEncode rows) (_hDecode : decode.mulVec = blockDecode rows),
    reconstruct rows = reconstructInBasis encode decode :=
  @reconstruct_eq_canonical_basis

example : ∀ {n : ℕ} (A : FluxMatrix n) (left right : Field n) (k : Fin n),
    (waves A left right).1 k + (waves A left right).2 k =
      A.mulVec (difference right left) k :=
  @signed_wave_sum

example : ∀ {G : PeriodicGrid} {n : ℕ}
    (A : FluxMatrix n) (rows : Fin n → BlockRow n) (u : Line G n) (k : Fin n),
    (∑ j, lineChange (referenceAxis A rows) u j k) = 0 :=
  @line_change_sum_zero

example : ∀ {G : PeriodicGrid} {n : ℕ}
    (A : FluxMatrix n) (rows : Fin n → BlockRow n) (scale : ℝ) (u : Line G n) (k : Fin n),
    lineSum (lineEuler (referenceAxis A rows) lineUpdate scale u) k = lineSum u k :=
  @line_euler_sum

example : ∀ {Gx Gy : PeriodicGrid} {n : ℕ}
    (Ax Ay : FluxMatrix n) (rx ry : Fin n → BlockRow n)
    (sx sy : ℝ) (u : Plane Gx Gy n) (k : Fin n),
    planeSum (planeEuler (referenceAxis Ax rx) (referenceAxis Ay ry) planeUpdate sx sy u) k = planeSum u k :=
  @plane_euler_sum

example : ∀ {G : PeriodicGrid} {n : ℕ}
    (A : FluxMatrix n) (rows : Fin n → BlockRow n) (scale : ℝ) (u : Line G n) (k : Fin n),
    lineSum (lineStep (lineEuler (referenceAxis A rows) lineUpdate scale) blend u) k = lineSum u k :=
  @line_step_sum

example : ∀ {Gx Gy : PeriodicGrid} {n : ℕ}
    (Ax Ay : FluxMatrix n) (rx ry : Fin n → BlockRow n)
    (sx sy : ℝ) (u : Plane Gx Gy n) (k : Fin n),
    planeSum (planeStep (planeEuler (referenceAxis Ax rx) (referenceAxis Ay ry) planeUpdate sx sy)
      blend u) k = planeSum u k :=
  @plane_step_sum

private noncomputable def signedPairRows : Fin 2 → BlockRow 2 :=
  ![.first 1 (-1), .second 0 (-1)]

-- This signed-pair example limits the two characteristic coordinates
-- independently. Its traces differ from componentwise limiting.
example :
    blockTrace signedPairRows ![0, 0] ![2, 0] ![4, 2] 0 = (3 / 2, 5 / 2) ∧
    blockTrace signedPairRows ![0, 0] ![2, 0] ![4, 2] 1 = (-1 / 2, 1 / 2) := by
  norm_num [blockTrace, signedPairRows, pairedTraces, scalarTrace, Minmod.sourceMinmod,
    Lanyon.LinearAdvection1D.minmod]

end CourantKernel.MatrixWave
