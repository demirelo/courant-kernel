import CourantKernel.BurgersLine
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Data.Matrix.Mul

/-!
# Real reference operators for the matrix-wave compiler

Each axis uses its own canonical block basis and the polynomial flux
projections of its matrix. Distinct periodic axes can have different sizes.
The spatial terms of both directions read the same stage input.
-/

namespace CourantKernel.MatrixWave

noncomputable section
open scoped BigOperators Classical

abbrev Field (n : ℕ) := Fin n → ℝ
abbrev FluxMatrix (n : ℕ) := Matrix (Fin n) (Fin n) ℝ
abbrev Line (G : PeriodicGrid) (n : ℕ) := G.Cell → Field n
abbrev Plane (Gx Gy : PeriodicGrid) (n : ℕ) := Gx.Cell → Gy.Cell → Field n

/-- Projections onto the minus, stationary, and plus characteristic spaces
on the supported matrices. The signed flux uses the negative of the minus projection. -/
def minusProjection {n : ℕ} (A : FluxMatrix n) : FluxMatrix n :=
  (1 / 2 : ℝ) • (A * A - A)

def zeroProjection {n : ℕ} (A : FluxMatrix n) : FluxMatrix n :=
  1 - A * A

def plusProjection {n : ℕ} (A : FluxMatrix n) : FluxMatrix n :=
  (1 / 2 : ℝ) • (A * A + A)

theorem projection_partition {n : ℕ} (A : FluxMatrix n) :
    minusProjection A + zeroProjection A + plusProjection A = 1 := by
  ext i j
  simp [minusProjection, zeroProjection, plusProjection]
  ring

theorem flux_projection_difference {n : ℕ} (A : FluxMatrix n) :
    plusProjection A - minusProjection A = A := by
  ext i j
  simp [plusProjection, minusProjection]
  ring

/-- The emitted scalar comparison order, with the first argument on ties. -/
def strictMinmod (a b : ℝ) : ℝ :=
  if 0 < a ∧ 0 < b then (if b < a then b else a)
  else if a < 0 ∧ b < 0 then (if a < b then b else a)
  else 0

theorem strict_minmod_eq (a b : ℝ) : strictMinmod a b = Minmod.sourceMinmod a b := by
  rw [← BurgersLine.nativeMinmod_eq_source]
  have hMin : (if b < a then b else a) = min a b := by
    by_cases h : b < a
    · rw [if_pos h, min_eq_right (le_of_lt h)]
    · rw [if_neg h, min_eq_left (le_of_not_gt h)]
  have hMax : (if a < b then b else a) = max a b := by
    by_cases h : a < b
    · rw [if_pos h, max_eq_right (le_of_lt h)]
    · rw [if_neg h, max_eq_left (le_of_not_gt h)]
  simp only [strictMinmod, BurgersLine.nativeMinmod, hMin, hMax, lt_min_iff, max_lt_iff]
  by_cases hp : 0 < a ∧ 0 < b
  · have hn : ¬ (a < 0 ∧ b < 0) := fun h => (lt_asymm hp.1 h.1)
    simp [hp, hn]
  · simp [hp]

/-- For a pair, the first coordinate is (i+s*j)/2, the second is (i-s*j)/2.
Single-component modes keep their original coordinates. -/
inductive BlockRow (n : ℕ) where
  | single
  | first (other : Fin n) (sign : ℝ)
  | second (other : Fin n) (sign : ℝ)

/-- Each row describes its unique block in the supplied matrix. Paired tags
use the lower index first and carry the same sign at both endpoints. -/
def CanonicalRows {n : ℕ} (A : FluxMatrix n) (rows : Fin n → BlockRow n) : Prop :=
  ∀ i j, match rows i with
  | .single => (A i i = -1 ∨ A i i = 0 ∨ A i i = 1) ∧ (j ≠ i → A i j = 0)
  | .first k s =>
    i < k ∧ (s = -1 ∨ s = 1) ∧ rows k = .second i s ∧ A i j = (if j = k then s else 0)
  | .second k s =>
    k < i ∧ (s = -1 ∨ s = 1) ∧ rows k = .first i s ∧ A i j = (if j = k then s else 0)

def blockEncode {n : ℕ} (rows : Fin n → BlockRow n) (q : Field n) (k : Fin n) : ℝ :=
  match rows k with
  | .single => q k
  | .first j s => (1 / 2) * (q k + s * q j)
  | .second i s => (1 / 2) * (q i - s * q k)

def blockDecode {n : ℕ} (rows : Fin n → BlockRow n) (q : Field n) (k : Fin n) : ℝ :=
  match rows k with
  | .single => q k
  | .first j _ => q k + q j
  | .second i s => s * (q i - q k)

/-- The reference uses the scalar limiter already proved in Minmod. -/
def scalarTrace (before center after : ℝ) : ℝ × ℝ :=
  let offset := (1 / 2) * Minmod.sourceMinmod (center - before) (after - center)
  (center - offset, center + offset)

def pairedTraces {n : ℕ} (before center after : Field n) (i j : Fin n) (s : ℝ) :
    (ℝ × ℝ) × (ℝ × ℝ) :=
  let modePlus (q : Field n) := (1 / 2) * (q i + s * q j)
  let modeMinus (q : Field n) := (1 / 2) * (q i - s * q j)
  (scalarTrace (modePlus before) (modePlus center) (modePlus after),
   scalarTrace (modeMinus before) (modeMinus center) (modeMinus after))

def blockTrace {n : ℕ} (rows : Fin n → BlockRow n)
    (before center after : Field n) (k : Fin n) : ℝ × ℝ :=
  match rows k with
  | .single => scalarTrace (before k) (center k) (after k)
  | .first j s =>
    let (p, m) := pairedTraces before center after k j s
    (p.1 + m.1, p.2 + m.2)
  | .second i s =>
    let (p, m) := pairedTraces before center after i k s
    (s * (p.1 - m.1), s * (p.2 - m.2))

def reconstruct {n : ℕ} (rows : Fin n → BlockRow n)
    (before center after : Field n) : Field n × Field n :=
  (fun k => (blockTrace rows before center after k).1,
   fun k => (blockTrace rows before center after k).2)

/-- Apply the scalar limiter separately to every encoded coordinate, then
decode the two reconstructed conserved states. -/
def reconstructInBasis {n : ℕ} (encode decode : FluxMatrix n)
    (before center after : Field n) : Field n × Field n :=
  let tr k := scalarTrace (encode.mulVec before k) (encode.mulVec center k) (encode.mulVec after k)
  (decode.mulVec fun k => (tr k).1, decode.mulVec fun k => (tr k).2)

private theorem block_trace_eq_coordinate_trace {n : ℕ} (A : FluxMatrix n)
    (rows : Fin n → BlockRow n) (hRows : CanonicalRows A rows)
    (before center after : Field n) (k : Fin n) :
    let tr j := scalarTrace (blockEncode rows before j) (blockEncode rows center j) (blockEncode rows after j)
    blockTrace rows before center after k =
      (blockDecode rows (fun j => (tr j).1) k, blockDecode rows (fun j => (tr j).2) k) := by
  unfold CanonicalRows at hRows
  have h := hRows k k
  cases hk : rows k with
  | single => simp [blockTrace, blockEncode, blockDecode, hk]
  | first i s =>
    rw [hk] at h
    simp only [blockTrace, blockEncode, blockDecode, hk, h.2.2.1, pairedTraces]
  | second i s =>
    rw [hk] at h
    simp only [blockTrace, blockEncode, blockDecode, hk, h.2.2.1, pairedTraces]

theorem reconstruct_eq_canonical_basis {n : ℕ} (A encode decode : FluxMatrix n)
    (rows : Fin n → BlockRow n) (hRows : CanonicalRows A rows)
    (hEncode : encode.mulVec = blockEncode rows) (hDecode : decode.mulVec = blockDecode rows) :
    reconstruct rows = reconstructInBasis encode decode := by
  funext before center after
  simp only [reconstruct, reconstructInBasis, hEncode, hDecode]
  apply Prod.ext <;> funext k
  · exact congrArg Prod.fst (block_trace_eq_coordinate_trace A rows hRows before center after k)
  · exact congrArg Prod.snd (block_trace_eq_coordinate_trace A rows hRows before center after k)

def difference {n : ℕ} (right left : Field n) : Field n := fun k => right k - left k

def waves {n : ℕ} (A : FluxMatrix n) (left right : Field n) : Field n × Field n :=
  let jump := difference right left
  (fun k => -((minusProjection A).mulVec jump k), (plusProjection A).mulVec jump)

def internalChange {n : ℕ} (A : FluxMatrix n) (lo hi : Field n) : Field n :=
  A.mulVec (difference hi lo)

theorem signed_wave_sum {n : ℕ} (A : FluxMatrix n) (left right : Field n) (k : Fin n) :
    (waves A left right).1 k + (waves A left right).2 k =
      A.mulVec (difference right left) k := by
  have h := congrFun (congrArg (fun B : FluxMatrix n => B.mulVec (difference right left))
    (flux_projection_difference A)) k
  rw [Matrix.sub_mulVec] at h
  change (plusProjection A).mulVec (difference right left) k -
    (minusProjection A).mulVec (difference right left) k = _ at h
  simp only [waves]
  linarith

def combine {n : ℕ} (incoming internal outgoing : Field n) : Field n :=
  fun k => (incoming k + internal k) + outgoing k

structure AxisKernel (n : ℕ) where
  reconstruct : Field n → Field n → Field n → Field n × Field n
  waves : Field n → Field n → Field n × Field n
  internal : Field n → Field n → Field n
  combine : Field n → Field n → Field n → Field n

def referenceAxis {n : ℕ} (A : FluxMatrix n) (rows : Fin n → BlockRow n) : AxisKernel n :=
  ⟨reconstruct rows, waves A, internalChange A, combine⟩

def cellTraces {G : PeriodicGrid} {n : ℕ}
    (axis : AxisKernel n) (u : Line G n) (j : G.Cell) : Field n × Field n :=
  axis.reconstruct (u (j - 1)) (u j) (u (j + 1))

def lineChange {G : PeriodicGrid} {n : ℕ}
    (axis : AxisKernel n) (u : Line G n) (j : G.Cell) : Field n :=
  let (lo, hi) := cellTraces axis u j
  let incoming := (axis.waves (cellTraces axis u (j - 1)).2 lo).2
  let outgoing := (axis.waves hi (cellTraces axis u (j + 1)).1).1
  axis.combine incoming (axis.internal lo hi) outgoing

def lineUpdate {n : ℕ} (base : Field n) (scale : ℝ) (change : Field n) : Field n :=
  fun k => base k - scale * change k

def planeUpdate {n : ℕ} (base : Field n) (sx : ℝ) (xTerm : Field n)
    (sy : ℝ) (yTerm : Field n) : Field n :=
  fun k => base k - (sx * xTerm k + sy * yTerm k)

def blend {n : ℕ} (base second : Field n) : Field n := fun k => (1 / 2) * (base k + second k)

def lineEuler {G : PeriodicGrid} {n : ℕ} (axis : AxisKernel n)
    (update : Field n → ℝ → Field n → Field n)
    (scale : ℝ) (u : Line G n) : Line G n :=
  fun j => update (u j) scale (lineChange axis u j)

def planeEuler {Gx Gy : PeriodicGrid} {n : ℕ} (xAxis yAxis : AxisKernel n)
    (update : Field n → ℝ → Field n → ℝ → Field n → Field n)
    (sx sy : ℝ) (u : Plane Gx Gy n) : Plane Gx Gy n :=
  fun x y => update (u x y) sx (lineChange xAxis (fun j => u j y) x)
    sy (lineChange yAxis (u x) y)

def lineStep {G : PeriodicGrid} {n : ℕ} (stage : Line G n → Line G n)
    (finish : Field n → Field n → Field n) (u : Line G n) : Line G n :=
  fun j => finish (u j) (stage (stage u) j)

def planeStep {Gx Gy : PeriodicGrid} {n : ℕ} (stage : Plane Gx Gy n → Plane Gx Gy n)
    (finish : Field n → Field n → Field n) (u : Plane Gx Gy n) : Plane Gx Gy n :=
  fun x y => finish (u x y) (stage (stage u) x y)

def lineSum {G : PeriodicGrid} {n : ℕ} (u : Line G n) (k : Fin n) : ℝ := ∑ j, u j k

def planeSum {Gx Gy : PeriodicGrid} {n : ℕ} (u : Plane Gx Gy n) (k : Fin n) : ℝ := ∑ y, ∑ x, u x y k

private theorem shift_sum {G : PeriodicGrid} (f : G.Cell → ℝ) (shift : G.Cell) :
    (∑ j, f (j + shift)) = ∑ j, f j := by
  exact Fintype.sum_equiv (Equiv.addRight shift) _ _ (fun _ => rfl)

private theorem apply_difference {n : ℕ} (A : FluxMatrix n) (right left : Field n) (k : Fin n) :
    A.mulVec (difference right left) k = A.mulVec right k - A.mulVec left k := by
  exact congrFun (Matrix.mulVec_sub A right left) k

theorem line_change_sum_zero {G : PeriodicGrid} {n : ℕ}
    (A : FluxMatrix n) (rows : Fin n → BlockRow n) (u : Line G n) (k : Fin n) :
    (∑ j, lineChange (referenceAxis A rows) u j k) = 0 := by
  let axis := referenceAxis A rows
  let low (j : G.Cell) := (cellTraces axis u j).1
  let high (j : G.Cell) := (cellTraces axis u j).2
  let face (j : G.Cell) := waves A (high j) (low (j + 1))
  let internal (j : G.Cell) := internalChange A (low j) (high j)
  change (∑ j, (((waves A (high (j - 1)) (low j)).2 k + internal j k) + (face j).1 k)) = 0
  have hw (j : G.Cell) : (waves A (high (j - 1)) (low j)).2 k = (face (j - 1)).2 k := by
    simp [face]
  have hs : (∑ j, (face (j - 1)).2 k) = ∑ j, (face j).2 k := by
    simpa only [sub_eq_add_neg] using shift_sum (fun j => (face j).2 k) (-1)
  calc
    _ = ∑ j, (((face (j - 1)).2 k + internal j k) + (face j).1 k) := by
      exact Finset.sum_congr rfl (fun j _ => by rw [hw j])
    _ = ∑ j, ((face j).2 k + ((face j).1 k + internal j k)) := by
      simp only [Finset.sum_add_distrib, hs]
      ring
    _ = ∑ j, (A.mulVec (low (j + 1)) k - A.mulVec (low j) k) := by
      apply Finset.sum_congr rfl
      intro j _
      rw [← add_assoc, add_comm ((face j).2 k), show (face j).1 k + (face j).2 k =
        A.mulVec (difference (low (j + 1)) (high j)) k from signed_wave_sum _ _ _ _]
      simp only [internal, internalChange, apply_difference]
      ring
    _ = 0 := by rw [Finset.sum_sub_distrib, shift_sum (fun j => A.mulVec (low j) k)]; ring

theorem line_euler_sum {G : PeriodicGrid} {n : ℕ}
    (A : FluxMatrix n) (rows : Fin n → BlockRow n) (scale : ℝ) (u : Line G n) (k : Fin n) :
    lineSum (lineEuler (referenceAxis A rows) lineUpdate scale u) k = lineSum u k := by
  simp only [lineSum, lineEuler, lineUpdate, Finset.sum_sub_distrib,
    ← Finset.mul_sum, line_change_sum_zero, mul_zero, sub_zero]

theorem plane_euler_sum {Gx Gy : PeriodicGrid} {n : ℕ}
    (Ax Ay : FluxMatrix n) (rx ry : Fin n → BlockRow n)
    (sx sy : ℝ) (u : Plane Gx Gy n) (k : Fin n) :
    planeSum (planeEuler (referenceAxis Ax rx) (referenceAxis Ay ry) planeUpdate sx sy u) k = planeSum u k := by
  have hx (y : Gy.Cell) : (∑ x, lineChange (referenceAxis Ax rx) (fun j => u j y) x k) = 0 :=
    line_change_sum_zero _ _ _ _
  have hy : (∑ y, ∑ x, lineChange (referenceAxis Ay ry) (u x) y k) = 0 := by
    rw [Finset.sum_comm]
    simp only [line_change_sum_zero, Finset.sum_const_zero]
  simp only [planeSum, planeEuler, planeUpdate, Finset.sum_sub_distrib, Finset.sum_add_distrib,
    ← Finset.mul_sum, hx, hy, mul_zero, add_zero, Finset.sum_const_zero, sub_zero]

theorem line_step_sum {G : PeriodicGrid} {n : ℕ}
    (A : FluxMatrix n) (rows : Fin n → BlockRow n) (scale : ℝ) (u : Line G n) (k : Fin n) :
    lineSum (lineStep (lineEuler (referenceAxis A rows) lineUpdate scale) blend u) k = lineSum u k := by
  change (∑ j, (1 / 2) * (u j k +
    lineEuler (referenceAxis A rows) lineUpdate scale (lineEuler (referenceAxis A rows) lineUpdate scale u) j k))
    = ∑ j, u j k
  rw [← Finset.mul_sum, Finset.sum_add_distrib]
  change (1 / 2) * (lineSum u k +
    lineSum (lineEuler (referenceAxis A rows) lineUpdate scale
      (lineEuler (referenceAxis A rows) lineUpdate scale u)) k) = lineSum u k
  rw [line_euler_sum, line_euler_sum]
  ring

theorem plane_step_sum {Gx Gy : PeriodicGrid} {n : ℕ}
    (Ax Ay : FluxMatrix n) (rx ry : Fin n → BlockRow n)
    (sx sy : ℝ) (u : Plane Gx Gy n) (k : Fin n) :
    planeSum (planeStep (planeEuler (referenceAxis Ax rx) (referenceAxis Ay ry) planeUpdate sx sy)
      blend u) k = planeSum u k := by
  change (∑ y, ∑ x, (1 / 2) * (u x y k +
    planeEuler (referenceAxis Ax rx) (referenceAxis Ay ry) planeUpdate sx sy
      (planeEuler (referenceAxis Ax rx) (referenceAxis Ay ry) planeUpdate sx sy u) x y k)) = ∑ y, ∑ x, u x y k
  simp only [← Finset.mul_sum, Finset.sum_add_distrib]
  change (1 / 2) * (planeSum u k + planeSum
    (planeEuler (referenceAxis Ax rx) (referenceAxis Ay ry) planeUpdate sx sy
      (planeEuler (referenceAxis Ax rx) (referenceAxis Ay ry) planeUpdate sx sy u)) k) = planeSum u k
  rw [plane_euler_sum, plane_euler_sum]
  ring

end
end CourantKernel.MatrixWave
