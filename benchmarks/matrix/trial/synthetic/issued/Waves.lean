import CourantKernel.MatrixWave
import CourantKernel.AxiomAudit

/-! Generated from the checked scalar graph. Proofs concern real arithmetic. -/
namespace CourantKernel.MatrixWaveInstance

noncomputable section
open CourantKernel.MatrixWave
open scoped Classical
set_option autoImplicit false
-- Matrix expansion is bounded by six rows and columns.
set_option maxHeartbeats 2000000

-- A single proof script covers both one-component and larger matrices.
-- For a given input, simplification can discharge the optional algebra goals.
set_option linter.unnecessarySeqFocus false
set_option linter.unusedTactic false
set_option linter.unreachableTactic false

@[local simp] private theorem fin_mk_0 : (⟨0, by decide⟩ : Fin 5) = 0 := rfl
@[local simp] private theorem fin_mk_1 : (⟨1, by decide⟩ : Fin 5) = 1 := rfl
@[local simp] private theorem fin_mk_2 : (⟨2, by decide⟩ : Fin 5) = 2 := rfl
@[local simp] private theorem fin_mk_3 : (⟨3, by decide⟩ : Fin 5) = 3 := rfl
@[local simp] private theorem fin_mk_4 : (⟨4, by decide⟩ : Fin 5) = 4 := rfl
@[local simp] private theorem fin_succ_1_0 : (0 : Fin 1).succ = (1 : Fin 2) := rfl
@[local simp] private theorem fin_succ_2_0 : (0 : Fin 2).succ = (1 : Fin 3) := rfl
@[local simp] private theorem fin_succ_2_1 : (1 : Fin 2).succ = (2 : Fin 3) := rfl
@[local simp] private theorem fin_succ_3_0 : (0 : Fin 3).succ = (1 : Fin 4) := rfl
@[local simp] private theorem fin_succ_3_1 : (1 : Fin 3).succ = (2 : Fin 4) := rfl
@[local simp] private theorem fin_succ_3_2 : (2 : Fin 3).succ = (3 : Fin 4) := rfl
@[local simp] private theorem fin_succ_4_0 : (0 : Fin 4).succ = (1 : Fin 5) := rfl
@[local simp] private theorem fin_succ_4_1 : (1 : Fin 4).succ = (2 : Fin 5) := rfl
@[local simp] private theorem fin_succ_4_2 : (2 : Fin 4).succ = (3 : Fin 5) := rfl
@[local simp] private theorem fin_succ_4_3 : (3 : Fin 4).succ = (4 : Fin 5) := rfl

def matrix_x : FluxMatrix 5 := Matrix.of (fun (idx : Fin 5) => if idx.val = 0 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 1) else if idx.val = 1 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 1 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 2 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then -1 else 0) else if idx.val = 3 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then -1 else if idx.val = 3 then 0 else 0) else (fun (idx : Fin 5) => if idx.val = 0 then 1 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0))

private def squared_x : FluxMatrix 5 := Matrix.of (fun (idx : Fin 5) => if idx.val = 0 then (fun (idx : Fin 5) => if idx.val = 0 then 1 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 1 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 1 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 2 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 1 else if idx.val = 3 then 0 else 0) else if idx.val = 3 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 1 else 0) else (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 1))

def rows_x : Fin 5 → BlockRow 5 := (fun (idx : Fin 5) => if idx.val = 0 then .first 4 (1) else if idx.val = 1 then .single else if idx.val = 2 then .first 3 (-1) else if idx.val = 3 then .second 2 (-1) else .second 0 (1))

def negative_x : FluxMatrix 5 := Matrix.of (fun (idx : Fin 5) => if idx.val = 0 then (fun (idx : Fin 5) => if idx.val = 0 then (1 / 2) else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else (-1 / 2)) else if idx.val = 1 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 2 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then (1 / 2) else if idx.val = 3 then (1 / 2) else 0) else if idx.val = 3 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then (1 / 2) else if idx.val = 3 then (1 / 2) else 0) else (fun (idx : Fin 5) => if idx.val = 0 then (-1 / 2) else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else (1 / 2)))

def stationary_x : FluxMatrix 5 := Matrix.of (fun (idx : Fin 5) => if idx.val = 0 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 1 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 2 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 3 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0))

def positive_x : FluxMatrix 5 := Matrix.of (fun (idx : Fin 5) => if idx.val = 0 then (fun (idx : Fin 5) => if idx.val = 0 then (1 / 2) else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else (1 / 2)) else if idx.val = 1 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 1 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 2 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then (1 / 2) else if idx.val = 3 then (-1 / 2) else 0) else if idx.val = 3 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then (-1 / 2) else if idx.val = 3 then (1 / 2) else 0) else (fun (idx : Fin 5) => if idx.val = 0 then (1 / 2) else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else (1 / 2)))

def encode_x : FluxMatrix 5 := Matrix.of (fun (idx : Fin 5) => if idx.val = 0 then (fun (idx : Fin 5) => if idx.val = 0 then (1 / 2) else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else (1 / 2)) else if idx.val = 1 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 1 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 2 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then (1 / 2) else if idx.val = 3 then (-1 / 2) else 0) else if idx.val = 3 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then (1 / 2) else if idx.val = 3 then (1 / 2) else 0) else (fun (idx : Fin 5) => if idx.val = 0 then (1 / 2) else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else (-1 / 2)))

def decode_x : FluxMatrix 5 := Matrix.of (fun (idx : Fin 5) => if idx.val = 0 then (fun (idx : Fin 5) => if idx.val = 0 then 1 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 1) else if idx.val = 1 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 1 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 2 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 1 else if idx.val = 3 then 1 else 0) else if idx.val = 3 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then -1 else if idx.val = 3 then 1 else 0) else (fun (idx : Fin 5) => if idx.val = 0 then 1 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else -1))

def speeds_x : Field 5 := (fun (idx : Fin 5) => if idx.val = 0 then 1 else if idx.val = 1 then 1 else if idx.val = 2 then 1 else if idx.val = 3 then -1 else -1)

def reconstruct_x (before : Field 5) (center : Field 5) (after : Field 5) : Field 5 × Field 5 :=
  let v_before_0 : ℝ := before 0
  let v_before_1 : ℝ := before 1
  let v_before_2 : ℝ := before 2
  let v_before_3 : ℝ := before 3
  let v_before_4 : ℝ := before 4
  let v_center_0 : ℝ := center 0
  let v_center_1 : ℝ := center 1
  let v_center_2 : ℝ := center 2
  let v_center_3 : ℝ := center 3
  let v_center_4 : ℝ := center 4
  let v_after_0 : ℝ := after 0
  let v_after_1 : ℝ := after 1
  let v_after_2 : ℝ := after 2
  let v_after_3 : ℝ := after 3
  let v_after_4 : ℝ := after 4
  let v_v0 : ℝ := (1 / 2)
  let v_v1 : ℝ := v_center_0 + v_center_4
  let v_v2 : ℝ := v_v0 * v_v1
  let v_v3 : ℝ := v_before_0 + v_before_4
  let v_v4 : ℝ := v_v0 * v_v3
  let v_v5 : ℝ := v_v2 - v_v4
  let v_v6 : ℝ := v_after_0 + v_after_4
  let v_v7 : ℝ := v_v0 * v_v6
  let v_v8 : ℝ := v_v7 - v_v2
  let v_v9 : ℝ := strictMinmod v_v5 v_v8
  let v_v10 : ℝ := v_v0 * v_v9
  let v_v11 : ℝ := v_v2 - v_v10
  let v_v12 : ℝ := v_center_0 - v_center_4
  let v_v13 : ℝ := v_v0 * v_v12
  let v_v14 : ℝ := v_before_0 - v_before_4
  let v_v15 : ℝ := v_v0 * v_v14
  let v_v16 : ℝ := v_v13 - v_v15
  let v_v17 : ℝ := v_after_0 - v_after_4
  let v_v18 : ℝ := v_v0 * v_v17
  let v_v19 : ℝ := v_v18 - v_v13
  let v_v20 : ℝ := strictMinmod v_v16 v_v19
  let v_v21 : ℝ := v_v0 * v_v20
  let v_v22 : ℝ := v_v13 - v_v21
  let v_v23 : ℝ := v_v11 + v_v22
  let v_v24 : ℝ := v_center_1 - v_before_1
  let v_v25 : ℝ := v_after_1 - v_center_1
  let v_v26 : ℝ := strictMinmod v_v24 v_v25
  let v_v27 : ℝ := v_v0 * v_v26
  let v_v28 : ℝ := v_center_1 - v_v27
  let v_v29 : ℝ := -v_center_3
  let v_v30 : ℝ := v_center_2 + v_v29
  let v_v31 : ℝ := v_v0 * v_v30
  let v_v32 : ℝ := -v_before_3
  let v_v33 : ℝ := v_before_2 + v_v32
  let v_v34 : ℝ := v_v0 * v_v33
  let v_v35 : ℝ := v_v31 - v_v34
  let v_v36 : ℝ := -v_after_3
  let v_v37 : ℝ := v_after_2 + v_v36
  let v_v38 : ℝ := v_v0 * v_v37
  let v_v39 : ℝ := v_v38 - v_v31
  let v_v40 : ℝ := strictMinmod v_v35 v_v39
  let v_v41 : ℝ := v_v0 * v_v40
  let v_v42 : ℝ := v_v31 - v_v41
  let v_v43 : ℝ := v_center_2 - v_v29
  let v_v44 : ℝ := v_v0 * v_v43
  let v_v45 : ℝ := v_before_2 - v_v32
  let v_v46 : ℝ := v_v0 * v_v45
  let v_v47 : ℝ := v_v44 - v_v46
  let v_v48 : ℝ := v_after_2 - v_v36
  let v_v49 : ℝ := v_v0 * v_v48
  let v_v50 : ℝ := v_v49 - v_v44
  let v_v51 : ℝ := strictMinmod v_v47 v_v50
  let v_v52 : ℝ := v_v0 * v_v51
  let v_v53 : ℝ := v_v44 - v_v52
  let v_v54 : ℝ := v_v42 + v_v53
  let v_v55 : ℝ := v_v42 - v_v53
  let v_v56 : ℝ := -v_v55
  let v_v57 : ℝ := v_v11 - v_v22
  let v_v58 : ℝ := v_v2 + v_v10
  let v_v59 : ℝ := v_v13 + v_v21
  let v_v60 : ℝ := v_v58 + v_v59
  let v_v61 : ℝ := v_center_1 + v_v27
  let v_v62 : ℝ := v_v31 + v_v41
  let v_v63 : ℝ := v_v44 + v_v52
  let v_v64 : ℝ := v_v62 + v_v63
  let v_v65 : ℝ := v_v62 - v_v63
  let v_v66 : ℝ := -v_v65
  let v_v67 : ℝ := v_v58 - v_v59
  ((fun (idx : Fin 5) => if idx.val = 0 then v_v23 else if idx.val = 1 then v_v28 else if idx.val = 2 then v_v54 else if idx.val = 3 then v_v56 else v_v57), (fun (idx : Fin 5) => if idx.val = 0 then v_v60 else if idx.val = 1 then v_v61 else if idx.val = 2 then v_v64 else if idx.val = 3 then v_v66 else v_v67))

def waves_x (left : Field 5) (right : Field 5) : Field 5 × Field 5 :=
  let v_left_0 : ℝ := left 0
  let v_left_1 : ℝ := left 1
  let v_left_2 : ℝ := left 2
  let v_left_3 : ℝ := left 3
  let v_left_4 : ℝ := left 4
  let v_right_0 : ℝ := right 0
  let v_right_1 : ℝ := right 1
  let v_right_2 : ℝ := right 2
  let v_right_3 : ℝ := right 3
  let v_right_4 : ℝ := right 4
  let v_v0 : ℝ := (1 / 2)
  let v_v1 : ℝ := v_right_0 - v_left_0
  let v_v2 : ℝ := v_right_4 - v_left_4
  let v_v3 : ℝ := v_v1 - v_v2
  let v_v4 : ℝ := v_v0 * v_v3
  let v_v5 : ℝ := -v_v4
  let v_v6 : ℝ := 0
  let v_v7 : ℝ := v_right_2 - v_left_2
  let v_v8 : ℝ := v_right_3 - v_left_3
  let v_v9 : ℝ := -v_v8
  let v_v10 : ℝ := v_v7 - v_v9
  let v_v11 : ℝ := v_v0 * v_v10
  let v_v12 : ℝ := -v_v11
  let v_v13 : ℝ := v_v1 + v_v2
  let v_v14 : ℝ := v_v0 * v_v13
  let v_v15 : ℝ := v_right_1 - v_left_1
  let v_v16 : ℝ := v_v7 + v_v9
  let v_v17 : ℝ := v_v0 * v_v16
  let v_v18 : ℝ := -v_v17
  ((fun (idx : Fin 5) => if idx.val = 0 then v_v5 else if idx.val = 1 then v_v6 else if idx.val = 2 then v_v12 else if idx.val = 3 then v_v12 else v_v4), (fun (idx : Fin 5) => if idx.val = 0 then v_v14 else if idx.val = 1 then v_v15 else if idx.val = 2 then v_v17 else if idx.val = 3 then v_v18 else v_v14))

def internal_x (lo : Field 5) (hi : Field 5) : Field 5 :=
  let v_lo_0 : ℝ := lo 0
  let v_lo_1 : ℝ := lo 1
  let v_lo_2 : ℝ := lo 2
  let v_lo_3 : ℝ := lo 3
  let v_lo_4 : ℝ := lo 4
  let v_hi_0 : ℝ := hi 0
  let v_hi_1 : ℝ := hi 1
  let v_hi_2 : ℝ := hi 2
  let v_hi_3 : ℝ := hi 3
  let v_hi_4 : ℝ := hi 4
  let v_v0 : ℝ := v_hi_4 - v_lo_4
  let v_v1 : ℝ := v_hi_1 - v_lo_1
  let v_v2 : ℝ := v_hi_3 - v_lo_3
  let v_v3 : ℝ := -v_v2
  let v_v4 : ℝ := v_hi_2 - v_lo_2
  let v_v5 : ℝ := -v_v4
  let v_v6 : ℝ := v_hi_0 - v_lo_0
  (fun (idx : Fin 5) => if idx.val = 0 then v_v0 else if idx.val = 1 then v_v1 else if idx.val = 2 then v_v3 else if idx.val = 3 then v_v5 else v_v6)

private theorem squared_x_eq : matrix_x * matrix_x = squared_x := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    norm_num (config := { decide := true }) [matrix_x, squared_x, Matrix.mul_apply, Fin.sum_univ_succ]

theorem cubic_x : (matrix_x * matrix_x) * matrix_x = matrix_x := by
  rw [squared_x_eq]
  ext i j
  fin_cases i <;> fin_cases j <;>
    norm_num (config := { decide := true }) [matrix_x, squared_x, Matrix.mul_apply, Fin.sum_univ_succ]

theorem projectors_x :
    negative_x = minusProjection matrix_x ∧ stationary_x = zeroProjection matrix_x ∧
      positive_x = plusProjection matrix_x := by
  refine ⟨?_, ?_, ?_⟩
  all_goals
    simp only [minusProjection, zeroProjection, plusProjection, squared_x_eq]
    ext i j
    fin_cases i <;> fin_cases j <;>
      norm_num (config := { decide := true })
        [matrix_x, squared_x, negative_x, stationary_x, positive_x, Matrix.one_apply]

theorem basis_x :
    decode_x * encode_x = 1 ∧ encode_x * decode_x = 1 ∧
      encode_x * matrix_x = Matrix.diagonal speeds_x * encode_x := by
  refine ⟨?_, ?_, ?_⟩
  all_goals
    ext i j
    fin_cases i <;> fin_cases j <;>
      norm_num (config := { decide := true }) [encode_x, decode_x, matrix_x, speeds_x, Matrix.diagonal,
        Matrix.mul_apply, Matrix.one_apply, Fin.sum_univ_succ]

theorem canonical_rows_x : CanonicalRows matrix_x rows_x := by
  intro i j
  fin_cases i <;> fin_cases j <;> norm_num (config := { decide := true }) [CanonicalRows, rows_x, matrix_x, Fin.lt_def]

theorem coordinates_x_eq :
    encode_x.mulVec = blockEncode rows_x ∧ decode_x.mulVec = blockDecode rows_x := by
  constructor <;> funext q k <;> fin_cases k <;>
    norm_num (config := { decide := true }) [encode_x, decode_x, rows_x, blockEncode, blockDecode,
      Matrix.mulVec, dotProduct, Fin.sum_univ_succ]
  all_goals ring

theorem canonical_basis_reconstruct_x :
    reconstruct rows_x = reconstructInBasis encode_x decode_x :=
  reconstruct_eq_canonical_basis _ _ _ _ canonical_rows_x coordinates_x_eq.1 coordinates_x_eq.2

theorem reconstruct_x_eq : reconstruct_x = reconstruct rows_x := by
  funext before center after
  apply Prod.ext <;> funext k <;> fin_cases k <;>
    norm_num (config := { decide := true }) [reconstruct_x, reconstruct, rows_x, blockTrace, pairedTraces, scalarTrace, strict_minmod_eq]
  all_goals rfl

theorem waves_x_eq : waves_x = waves matrix_x := by
  funext left right
  simp only [waves, ← projectors_x.1, ← projectors_x.2.2]
  apply Prod.ext <;> funext k <;> fin_cases k <;>
    norm_num (config := { decide := true }) [waves_x, negative_x, positive_x, difference,
      Matrix.mulVec, dotProduct, Fin.sum_univ_succ]
  all_goals ring

theorem internal_x_eq : internal_x = internalChange matrix_x := by
  funext lo hi k
  fin_cases k <;>
    norm_num (config := { decide := true }) [internal_x, internalChange, matrix_x, difference, Matrix.mulVec,
      dotProduct, Fin.sum_univ_succ]

theorem signed_wave_sum_x (left right : Field 5) (k : Fin 5) :
    (waves_x left right).1 k + (waves_x left right).2 k =
      matrix_x.mulVec (difference right left) k := by
  rw [waves_x_eq]
  exact signed_wave_sum _ _ _ _

def matrix_y : FluxMatrix 5 := Matrix.of (fun (idx : Fin 5) => if idx.val = 0 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 1 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 1 then (fun (idx : Fin 5) => if idx.val = 0 then 1 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 2 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then -1 else if idx.val = 3 then 0 else 0) else if idx.val = 3 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 1) else (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 1 else 0))

private def squared_y : FluxMatrix 5 := Matrix.of (fun (idx : Fin 5) => if idx.val = 0 then (fun (idx : Fin 5) => if idx.val = 0 then 1 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 1 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 1 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 2 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 1 else if idx.val = 3 then 0 else 0) else if idx.val = 3 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 1 else 0) else (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 1))

def rows_y : Fin 5 → BlockRow 5 := (fun (idx : Fin 5) => if idx.val = 0 then .first 1 (1) else if idx.val = 1 then .second 0 (1) else if idx.val = 2 then .single else if idx.val = 3 then .first 4 (1) else .second 3 (1))

def negative_y : FluxMatrix 5 := Matrix.of (fun (idx : Fin 5) => if idx.val = 0 then (fun (idx : Fin 5) => if idx.val = 0 then (1 / 2) else if idx.val = 1 then (-1 / 2) else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 1 then (fun (idx : Fin 5) => if idx.val = 0 then (-1 / 2) else if idx.val = 1 then (1 / 2) else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 2 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 1 else if idx.val = 3 then 0 else 0) else if idx.val = 3 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then (1 / 2) else (-1 / 2)) else (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then (-1 / 2) else (1 / 2)))

def stationary_y : FluxMatrix 5 := Matrix.of (fun (idx : Fin 5) => if idx.val = 0 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 1 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 2 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 3 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0))

def positive_y : FluxMatrix 5 := Matrix.of (fun (idx : Fin 5) => if idx.val = 0 then (fun (idx : Fin 5) => if idx.val = 0 then (1 / 2) else if idx.val = 1 then (1 / 2) else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 1 then (fun (idx : Fin 5) => if idx.val = 0 then (1 / 2) else if idx.val = 1 then (1 / 2) else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 2 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 3 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then (1 / 2) else (1 / 2)) else (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then (1 / 2) else (1 / 2)))

def encode_y : FluxMatrix 5 := Matrix.of (fun (idx : Fin 5) => if idx.val = 0 then (fun (idx : Fin 5) => if idx.val = 0 then (1 / 2) else if idx.val = 1 then (1 / 2) else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 1 then (fun (idx : Fin 5) => if idx.val = 0 then (1 / 2) else if idx.val = 1 then (-1 / 2) else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 2 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 1 else if idx.val = 3 then 0 else 0) else if idx.val = 3 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then (1 / 2) else (1 / 2)) else (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then (1 / 2) else (-1 / 2)))

def decode_y : FluxMatrix 5 := Matrix.of (fun (idx : Fin 5) => if idx.val = 0 then (fun (idx : Fin 5) => if idx.val = 0 then 1 else if idx.val = 1 then 1 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 1 then (fun (idx : Fin 5) => if idx.val = 0 then 1 else if idx.val = 1 then -1 else if idx.val = 2 then 0 else if idx.val = 3 then 0 else 0) else if idx.val = 2 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 1 else if idx.val = 3 then 0 else 0) else if idx.val = 3 then (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 1 else 1) else (fun (idx : Fin 5) => if idx.val = 0 then 0 else if idx.val = 1 then 0 else if idx.val = 2 then 0 else if idx.val = 3 then 1 else -1))

def speeds_y : Field 5 := (fun (idx : Fin 5) => if idx.val = 0 then 1 else if idx.val = 1 then -1 else if idx.val = 2 then -1 else if idx.val = 3 then 1 else -1)

def reconstruct_y (before : Field 5) (center : Field 5) (after : Field 5) : Field 5 × Field 5 :=
  let v_before_0 : ℝ := before 0
  let v_before_1 : ℝ := before 1
  let v_before_2 : ℝ := before 2
  let v_before_3 : ℝ := before 3
  let v_before_4 : ℝ := before 4
  let v_center_0 : ℝ := center 0
  let v_center_1 : ℝ := center 1
  let v_center_2 : ℝ := center 2
  let v_center_3 : ℝ := center 3
  let v_center_4 : ℝ := center 4
  let v_after_0 : ℝ := after 0
  let v_after_1 : ℝ := after 1
  let v_after_2 : ℝ := after 2
  let v_after_3 : ℝ := after 3
  let v_after_4 : ℝ := after 4
  let v_v0 : ℝ := (1 / 2)
  let v_v1 : ℝ := v_center_0 + v_center_1
  let v_v2 : ℝ := v_v0 * v_v1
  let v_v3 : ℝ := v_before_0 + v_before_1
  let v_v4 : ℝ := v_v0 * v_v3
  let v_v5 : ℝ := v_v2 - v_v4
  let v_v6 : ℝ := v_after_0 + v_after_1
  let v_v7 : ℝ := v_v0 * v_v6
  let v_v8 : ℝ := v_v7 - v_v2
  let v_v9 : ℝ := strictMinmod v_v5 v_v8
  let v_v10 : ℝ := v_v0 * v_v9
  let v_v11 : ℝ := v_v2 - v_v10
  let v_v12 : ℝ := v_center_0 - v_center_1
  let v_v13 : ℝ := v_v0 * v_v12
  let v_v14 : ℝ := v_before_0 - v_before_1
  let v_v15 : ℝ := v_v0 * v_v14
  let v_v16 : ℝ := v_v13 - v_v15
  let v_v17 : ℝ := v_after_0 - v_after_1
  let v_v18 : ℝ := v_v0 * v_v17
  let v_v19 : ℝ := v_v18 - v_v13
  let v_v20 : ℝ := strictMinmod v_v16 v_v19
  let v_v21 : ℝ := v_v0 * v_v20
  let v_v22 : ℝ := v_v13 - v_v21
  let v_v23 : ℝ := v_v11 + v_v22
  let v_v24 : ℝ := v_v11 - v_v22
  let v_v25 : ℝ := v_center_2 - v_before_2
  let v_v26 : ℝ := v_after_2 - v_center_2
  let v_v27 : ℝ := strictMinmod v_v25 v_v26
  let v_v28 : ℝ := v_v0 * v_v27
  let v_v29 : ℝ := v_center_2 - v_v28
  let v_v30 : ℝ := v_center_3 + v_center_4
  let v_v31 : ℝ := v_v0 * v_v30
  let v_v32 : ℝ := v_before_3 + v_before_4
  let v_v33 : ℝ := v_v0 * v_v32
  let v_v34 : ℝ := v_v31 - v_v33
  let v_v35 : ℝ := v_after_3 + v_after_4
  let v_v36 : ℝ := v_v0 * v_v35
  let v_v37 : ℝ := v_v36 - v_v31
  let v_v38 : ℝ := strictMinmod v_v34 v_v37
  let v_v39 : ℝ := v_v0 * v_v38
  let v_v40 : ℝ := v_v31 - v_v39
  let v_v41 : ℝ := v_center_3 - v_center_4
  let v_v42 : ℝ := v_v0 * v_v41
  let v_v43 : ℝ := v_before_3 - v_before_4
  let v_v44 : ℝ := v_v0 * v_v43
  let v_v45 : ℝ := v_v42 - v_v44
  let v_v46 : ℝ := v_after_3 - v_after_4
  let v_v47 : ℝ := v_v0 * v_v46
  let v_v48 : ℝ := v_v47 - v_v42
  let v_v49 : ℝ := strictMinmod v_v45 v_v48
  let v_v50 : ℝ := v_v0 * v_v49
  let v_v51 : ℝ := v_v42 - v_v50
  let v_v52 : ℝ := v_v40 + v_v51
  let v_v53 : ℝ := v_v40 - v_v51
  let v_v54 : ℝ := v_v2 + v_v10
  let v_v55 : ℝ := v_v13 + v_v21
  let v_v56 : ℝ := v_v54 + v_v55
  let v_v57 : ℝ := v_v54 - v_v55
  let v_v58 : ℝ := v_center_2 + v_v28
  let v_v59 : ℝ := v_v31 + v_v39
  let v_v60 : ℝ := v_v42 + v_v50
  let v_v61 : ℝ := v_v59 + v_v60
  let v_v62 : ℝ := v_v59 - v_v60
  ((fun (idx : Fin 5) => if idx.val = 0 then v_v23 else if idx.val = 1 then v_v24 else if idx.val = 2 then v_v29 else if idx.val = 3 then v_v52 else v_v53), (fun (idx : Fin 5) => if idx.val = 0 then v_v56 else if idx.val = 1 then v_v57 else if idx.val = 2 then v_v58 else if idx.val = 3 then v_v61 else v_v62))

def waves_y (left : Field 5) (right : Field 5) : Field 5 × Field 5 :=
  let v_left_0 : ℝ := left 0
  let v_left_1 : ℝ := left 1
  let v_left_2 : ℝ := left 2
  let v_left_3 : ℝ := left 3
  let v_left_4 : ℝ := left 4
  let v_right_0 : ℝ := right 0
  let v_right_1 : ℝ := right 1
  let v_right_2 : ℝ := right 2
  let v_right_3 : ℝ := right 3
  let v_right_4 : ℝ := right 4
  let v_v0 : ℝ := (1 / 2)
  let v_v1 : ℝ := v_right_0 - v_left_0
  let v_v2 : ℝ := v_right_1 - v_left_1
  let v_v3 : ℝ := v_v1 - v_v2
  let v_v4 : ℝ := v_v0 * v_v3
  let v_v5 : ℝ := -v_v4
  let v_v6 : ℝ := v_right_2 - v_left_2
  let v_v7 : ℝ := -v_v6
  let v_v8 : ℝ := v_right_3 - v_left_3
  let v_v9 : ℝ := v_right_4 - v_left_4
  let v_v10 : ℝ := v_v8 - v_v9
  let v_v11 : ℝ := v_v0 * v_v10
  let v_v12 : ℝ := -v_v11
  let v_v13 : ℝ := v_v1 + v_v2
  let v_v14 : ℝ := v_v0 * v_v13
  let v_v15 : ℝ := 0
  let v_v16 : ℝ := v_v8 + v_v9
  let v_v17 : ℝ := v_v0 * v_v16
  ((fun (idx : Fin 5) => if idx.val = 0 then v_v5 else if idx.val = 1 then v_v4 else if idx.val = 2 then v_v7 else if idx.val = 3 then v_v12 else v_v11), (fun (idx : Fin 5) => if idx.val = 0 then v_v14 else if idx.val = 1 then v_v14 else if idx.val = 2 then v_v15 else if idx.val = 3 then v_v17 else v_v17))

def internal_y (lo : Field 5) (hi : Field 5) : Field 5 :=
  let v_lo_0 : ℝ := lo 0
  let v_lo_1 : ℝ := lo 1
  let v_lo_2 : ℝ := lo 2
  let v_lo_3 : ℝ := lo 3
  let v_lo_4 : ℝ := lo 4
  let v_hi_0 : ℝ := hi 0
  let v_hi_1 : ℝ := hi 1
  let v_hi_2 : ℝ := hi 2
  let v_hi_3 : ℝ := hi 3
  let v_hi_4 : ℝ := hi 4
  let v_v0 : ℝ := v_hi_1 - v_lo_1
  let v_v1 : ℝ := v_hi_0 - v_lo_0
  let v_v2 : ℝ := v_hi_2 - v_lo_2
  let v_v3 : ℝ := -v_v2
  let v_v4 : ℝ := v_hi_4 - v_lo_4
  let v_v5 : ℝ := v_hi_3 - v_lo_3
  (fun (idx : Fin 5) => if idx.val = 0 then v_v0 else if idx.val = 1 then v_v1 else if idx.val = 2 then v_v3 else if idx.val = 3 then v_v4 else v_v5)

private theorem squared_y_eq : matrix_y * matrix_y = squared_y := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    norm_num (config := { decide := true }) [matrix_y, squared_y, Matrix.mul_apply, Fin.sum_univ_succ]

theorem cubic_y : (matrix_y * matrix_y) * matrix_y = matrix_y := by
  rw [squared_y_eq]
  ext i j
  fin_cases i <;> fin_cases j <;>
    norm_num (config := { decide := true }) [matrix_y, squared_y, Matrix.mul_apply, Fin.sum_univ_succ]

theorem projectors_y :
    negative_y = minusProjection matrix_y ∧ stationary_y = zeroProjection matrix_y ∧
      positive_y = plusProjection matrix_y := by
  refine ⟨?_, ?_, ?_⟩
  all_goals
    simp only [minusProjection, zeroProjection, plusProjection, squared_y_eq]
    ext i j
    fin_cases i <;> fin_cases j <;>
      norm_num (config := { decide := true })
        [matrix_y, squared_y, negative_y, stationary_y, positive_y, Matrix.one_apply]

theorem basis_y :
    decode_y * encode_y = 1 ∧ encode_y * decode_y = 1 ∧
      encode_y * matrix_y = Matrix.diagonal speeds_y * encode_y := by
  refine ⟨?_, ?_, ?_⟩
  all_goals
    ext i j
    fin_cases i <;> fin_cases j <;>
      norm_num (config := { decide := true }) [encode_y, decode_y, matrix_y, speeds_y, Matrix.diagonal,
        Matrix.mul_apply, Matrix.one_apply, Fin.sum_univ_succ]

theorem canonical_rows_y : CanonicalRows matrix_y rows_y := by
  intro i j
  fin_cases i <;> fin_cases j <;> norm_num (config := { decide := true }) [CanonicalRows, rows_y, matrix_y, Fin.lt_def]

theorem coordinates_y_eq :
    encode_y.mulVec = blockEncode rows_y ∧ decode_y.mulVec = blockDecode rows_y := by
  constructor <;> funext q k <;> fin_cases k <;>
    norm_num (config := { decide := true }) [encode_y, decode_y, rows_y, blockEncode, blockDecode,
      Matrix.mulVec, dotProduct, Fin.sum_univ_succ]
  all_goals ring

theorem canonical_basis_reconstruct_y :
    reconstruct rows_y = reconstructInBasis encode_y decode_y :=
  reconstruct_eq_canonical_basis _ _ _ _ canonical_rows_y coordinates_y_eq.1 coordinates_y_eq.2

theorem reconstruct_y_eq : reconstruct_y = reconstruct rows_y := by
  funext before center after
  apply Prod.ext <;> funext k <;> fin_cases k <;>
    norm_num (config := { decide := true }) [reconstruct_y, reconstruct, rows_y, blockTrace, pairedTraces, scalarTrace, strict_minmod_eq]
  all_goals rfl

theorem waves_y_eq : waves_y = waves matrix_y := by
  funext left right
  simp only [waves, ← projectors_y.1, ← projectors_y.2.2]
  apply Prod.ext <;> funext k <;> fin_cases k <;>
    norm_num (config := { decide := true }) [waves_y, negative_y, positive_y, difference,
      Matrix.mulVec, dotProduct, Fin.sum_univ_succ]
  all_goals ring

theorem internal_y_eq : internal_y = internalChange matrix_y := by
  funext lo hi k
  fin_cases k <;>
    norm_num (config := { decide := true }) [internal_y, internalChange, matrix_y, difference, Matrix.mulVec,
      dotProduct, Fin.sum_univ_succ]

theorem signed_wave_sum_y (left right : Field 5) (k : Fin 5) :
    (waves_y left right).1 k + (waves_y left right).2 k =
      matrix_y.mulVec (difference right left) k := by
  rw [waves_y_eq]
  exact signed_wave_sum _ _ _ _

def directional (incoming : Field 5) (internal : Field 5) (outgoing : Field 5) : Field 5 :=
  let v_incoming_0 : ℝ := incoming 0
  let v_incoming_1 : ℝ := incoming 1
  let v_incoming_2 : ℝ := incoming 2
  let v_incoming_3 : ℝ := incoming 3
  let v_incoming_4 : ℝ := incoming 4
  let v_internal_0 : ℝ := internal 0
  let v_internal_1 : ℝ := internal 1
  let v_internal_2 : ℝ := internal 2
  let v_internal_3 : ℝ := internal 3
  let v_internal_4 : ℝ := internal 4
  let v_outgoing_0 : ℝ := outgoing 0
  let v_outgoing_1 : ℝ := outgoing 1
  let v_outgoing_2 : ℝ := outgoing 2
  let v_outgoing_3 : ℝ := outgoing 3
  let v_outgoing_4 : ℝ := outgoing 4
  let v_v0 : ℝ := v_incoming_0 + v_internal_0
  let v_v1 : ℝ := v_v0 + v_outgoing_0
  let v_v2 : ℝ := v_incoming_1 + v_internal_1
  let v_v3 : ℝ := v_v2 + v_outgoing_1
  let v_v4 : ℝ := v_incoming_2 + v_internal_2
  let v_v5 : ℝ := v_v4 + v_outgoing_2
  let v_v6 : ℝ := v_incoming_3 + v_internal_3
  let v_v7 : ℝ := v_v6 + v_outgoing_3
  let v_v8 : ℝ := v_incoming_4 + v_internal_4
  let v_v9 : ℝ := v_v8 + v_outgoing_4
  (fun (idx : Fin 5) => if idx.val = 0 then v_v1 else if idx.val = 1 then v_v3 else if idx.val = 2 then v_v5 else if idx.val = 3 then v_v7 else v_v9)

def graph_euler (base : Field 5) (scale_x : ℝ) (change_x : Field 5) (scale_y : ℝ) (change_y : Field 5) : Field 5 :=
  let v_base_0 : ℝ := base 0
  let v_base_1 : ℝ := base 1
  let v_base_2 : ℝ := base 2
  let v_base_3 : ℝ := base 3
  let v_base_4 : ℝ := base 4
  let v_change_x_0 : ℝ := change_x 0
  let v_change_x_1 : ℝ := change_x 1
  let v_change_x_2 : ℝ := change_x 2
  let v_change_x_3 : ℝ := change_x 3
  let v_change_x_4 : ℝ := change_x 4
  let v_scale_x : ℝ := scale_x
  let v_change_y_0 : ℝ := change_y 0
  let v_change_y_1 : ℝ := change_y 1
  let v_change_y_2 : ℝ := change_y 2
  let v_change_y_3 : ℝ := change_y 3
  let v_change_y_4 : ℝ := change_y 4
  let v_scale_y : ℝ := scale_y
  let v_v0 : ℝ := v_scale_x * v_change_x_0
  let v_v1 : ℝ := v_scale_y * v_change_y_0
  let v_v2 : ℝ := v_v0 + v_v1
  let v_v3 : ℝ := v_base_0 - v_v2
  let v_v4 : ℝ := v_scale_x * v_change_x_1
  let v_v5 : ℝ := v_scale_y * v_change_y_1
  let v_v6 : ℝ := v_v4 + v_v5
  let v_v7 : ℝ := v_base_1 - v_v6
  let v_v8 : ℝ := v_scale_x * v_change_x_2
  let v_v9 : ℝ := v_scale_y * v_change_y_2
  let v_v10 : ℝ := v_v8 + v_v9
  let v_v11 : ℝ := v_base_2 - v_v10
  let v_v12 : ℝ := v_scale_x * v_change_x_3
  let v_v13 : ℝ := v_scale_y * v_change_y_3
  let v_v14 : ℝ := v_v12 + v_v13
  let v_v15 : ℝ := v_base_3 - v_v14
  let v_v16 : ℝ := v_scale_x * v_change_x_4
  let v_v17 : ℝ := v_scale_y * v_change_y_4
  let v_v18 : ℝ := v_v16 + v_v17
  let v_v19 : ℝ := v_base_4 - v_v18
  (fun (idx : Fin 5) => if idx.val = 0 then v_v3 else if idx.val = 1 then v_v7 else if idx.val = 2 then v_v11 else if idx.val = 3 then v_v15 else v_v19)

def graph_blend (base : Field 5) (second : Field 5) : Field 5 :=
  let v_base_0 : ℝ := base 0
  let v_base_1 : ℝ := base 1
  let v_base_2 : ℝ := base 2
  let v_base_3 : ℝ := base 3
  let v_base_4 : ℝ := base 4
  let v_second_0 : ℝ := second 0
  let v_second_1 : ℝ := second 1
  let v_second_2 : ℝ := second 2
  let v_second_3 : ℝ := second 3
  let v_second_4 : ℝ := second 4
  let v_v0 : ℝ := (1 / 2)
  let v_v1 : ℝ := v_base_0 + v_second_0
  let v_v2 : ℝ := v_v0 * v_v1
  let v_v3 : ℝ := v_base_1 + v_second_1
  let v_v4 : ℝ := v_v0 * v_v3
  let v_v5 : ℝ := v_base_2 + v_second_2
  let v_v6 : ℝ := v_v0 * v_v5
  let v_v7 : ℝ := v_base_3 + v_second_3
  let v_v8 : ℝ := v_v0 * v_v7
  let v_v9 : ℝ := v_base_4 + v_second_4
  let v_v10 : ℝ := v_v0 * v_v9
  (fun (idx : Fin 5) => if idx.val = 0 then v_v2 else if idx.val = 1 then v_v4 else if idx.val = 2 then v_v6 else if idx.val = 3 then v_v8 else v_v10)

theorem directional_eq : directional = combine := by
  funext incoming internal outgoing k
  fin_cases k <;> rfl

theorem blend_eq : graph_blend = blend := by
  funext base second k
  fin_cases k <;> rfl

theorem update_eq : graph_euler = planeUpdate := by
  funext base sx dx sy dy k
  fin_cases k <;> rfl

def axis_x : AxisKernel 5 := ⟨reconstruct_x, waves_x, internal_x, directional⟩

theorem axis_x_eq : axis_x = referenceAxis matrix_x rows_x := by
  rw [axis_x, reconstruct_x_eq, waves_x_eq, internal_x_eq, directional_eq]
  rfl

def axis_y : AxisKernel 5 := ⟨reconstruct_y, waves_y, internal_y, directional⟩

theorem axis_y_eq : axis_y = referenceAxis matrix_y rows_y := by
  rw [axis_y, reconstruct_y_eq, waves_y_eq, internal_y_eq, directional_eq]
  rfl

def euler {Gx Gy : PeriodicGrid} (sx sy : ℝ) (u : Plane Gx Gy 5) : Plane Gx Gy 5 :=
  planeEuler axis_x axis_y graph_euler sx sy u

def step {Gx Gy : PeriodicGrid} (sx sy : ℝ) (u : Plane Gx Gy 5) : Plane Gx Gy 5 :=
  planeStep (euler sx sy) graph_blend u

theorem euler_eq {Gx Gy : PeriodicGrid} (sx sy : ℝ) (u : Plane Gx Gy 5) :
    euler sx sy u = planeEuler (referenceAxis matrix_x rows_x) (referenceAxis matrix_y rows_y) planeUpdate sx sy u := by
  simp only [euler, axis_x_eq, axis_y_eq, update_eq]

theorem second_stage_eq {Gx Gy : PeriodicGrid} (sx sy : ℝ) (u : Plane Gx Gy 5) :
    euler sx sy (euler sx sy u) =
      (planeEuler (referenceAxis matrix_x rows_x) (referenceAxis matrix_y rows_y) planeUpdate sx sy)
        (planeEuler (referenceAxis matrix_x rows_x) (referenceAxis matrix_y rows_y) planeUpdate sx sy u) := by
  simp only [euler_eq]

theorem step_eq {Gx Gy : PeriodicGrid} (sx sy : ℝ) (u : Plane Gx Gy 5) :
    step sx sy u = planeStep (planeEuler (referenceAxis matrix_x rows_x) (referenceAxis matrix_y rows_y) planeUpdate sx sy) blend u := by
  have hStage : (euler sx sy : Plane Gx Gy 5 → Plane Gx Gy 5) =
      planeEuler (referenceAxis matrix_x rows_x) (referenceAxis matrix_y rows_y) planeUpdate sx sy := funext (euler_eq sx sy)
  simp only [step, hStage, blend_eq]

theorem euler_sum {Gx Gy : PeriodicGrid} (sx sy : ℝ) (u : Plane Gx Gy 5) (k : Fin 5) :
    planeSum (euler sx sy u) k = planeSum u k := by
  rw [euler_eq]
  exact plane_euler_sum matrix_x matrix_y rows_x rows_y sx sy u k

theorem step_sum {Gx Gy : PeriodicGrid} (sx sy : ℝ) (u : Plane Gx Gy 5) (k : Fin 5) :
    planeSum (step sx sy u) k = planeSum u k := by
  rw [step_eq]
  exact plane_step_sum matrix_x matrix_y rows_x rows_y sx sy u k

audit_axioms 30 :
  CourantKernel.MatrixWaveInstance.cubic_x
  CourantKernel.MatrixWaveInstance.projectors_x
  CourantKernel.MatrixWaveInstance.basis_x
  CourantKernel.MatrixWaveInstance.canonical_rows_x
  CourantKernel.MatrixWaveInstance.coordinates_x_eq
  CourantKernel.MatrixWaveInstance.canonical_basis_reconstruct_x
  CourantKernel.MatrixWaveInstance.reconstruct_x_eq
  CourantKernel.MatrixWaveInstance.waves_x_eq
  CourantKernel.MatrixWaveInstance.internal_x_eq
  CourantKernel.MatrixWaveInstance.signed_wave_sum_x
  CourantKernel.MatrixWaveInstance.cubic_y
  CourantKernel.MatrixWaveInstance.projectors_y
  CourantKernel.MatrixWaveInstance.basis_y
  CourantKernel.MatrixWaveInstance.canonical_rows_y
  CourantKernel.MatrixWaveInstance.coordinates_y_eq
  CourantKernel.MatrixWaveInstance.canonical_basis_reconstruct_y
  CourantKernel.MatrixWaveInstance.reconstruct_y_eq
  CourantKernel.MatrixWaveInstance.waves_y_eq
  CourantKernel.MatrixWaveInstance.internal_y_eq
  CourantKernel.MatrixWaveInstance.signed_wave_sum_y
  CourantKernel.MatrixWaveInstance.directional_eq
  CourantKernel.MatrixWaveInstance.blend_eq
  CourantKernel.MatrixWaveInstance.update_eq
  CourantKernel.MatrixWaveInstance.axis_x_eq
  CourantKernel.MatrixWaveInstance.axis_y_eq
  CourantKernel.MatrixWaveInstance.euler_eq
  CourantKernel.MatrixWaveInstance.second_stage_eq
  CourantKernel.MatrixWaveInstance.step_eq
  CourantKernel.MatrixWaveInstance.euler_sum
  CourantKernel.MatrixWaveInstance.step_sum

#print axioms CourantKernel.MatrixWaveInstance.cubic_x
#print axioms CourantKernel.MatrixWaveInstance.projectors_x
#print axioms CourantKernel.MatrixWaveInstance.basis_x
#print axioms CourantKernel.MatrixWaveInstance.canonical_rows_x
#print axioms CourantKernel.MatrixWaveInstance.coordinates_x_eq
#print axioms CourantKernel.MatrixWaveInstance.canonical_basis_reconstruct_x
#print axioms CourantKernel.MatrixWaveInstance.reconstruct_x_eq
#print axioms CourantKernel.MatrixWaveInstance.waves_x_eq
#print axioms CourantKernel.MatrixWaveInstance.internal_x_eq
#print axioms CourantKernel.MatrixWaveInstance.signed_wave_sum_x
#print axioms CourantKernel.MatrixWaveInstance.cubic_y
#print axioms CourantKernel.MatrixWaveInstance.projectors_y
#print axioms CourantKernel.MatrixWaveInstance.basis_y
#print axioms CourantKernel.MatrixWaveInstance.canonical_rows_y
#print axioms CourantKernel.MatrixWaveInstance.coordinates_y_eq
#print axioms CourantKernel.MatrixWaveInstance.canonical_basis_reconstruct_y
#print axioms CourantKernel.MatrixWaveInstance.reconstruct_y_eq
#print axioms CourantKernel.MatrixWaveInstance.waves_y_eq
#print axioms CourantKernel.MatrixWaveInstance.internal_y_eq
#print axioms CourantKernel.MatrixWaveInstance.signed_wave_sum_y
#print axioms CourantKernel.MatrixWaveInstance.directional_eq
#print axioms CourantKernel.MatrixWaveInstance.blend_eq
#print axioms CourantKernel.MatrixWaveInstance.update_eq
#print axioms CourantKernel.MatrixWaveInstance.axis_x_eq
#print axioms CourantKernel.MatrixWaveInstance.axis_y_eq
#print axioms CourantKernel.MatrixWaveInstance.euler_eq
#print axioms CourantKernel.MatrixWaveInstance.second_stage_eq
#print axioms CourantKernel.MatrixWaveInstance.step_eq
#print axioms CourantKernel.MatrixWaveInstance.euler_sum
#print axioms CourantKernel.MatrixWaveInstance.step_sum

end
end CourantKernel.MatrixWaveInstance
