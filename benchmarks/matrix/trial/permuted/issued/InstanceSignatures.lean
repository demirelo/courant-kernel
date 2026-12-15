import Waves

set_option autoImplicit false
namespace CourantKernel.MatrixWaveInstance
open CourantKernel.MatrixWave
open scoped Classical

example : (matrix_x * matrix_x) * matrix_x = matrix_x :=
  @cubic_x

example : negative_x = minusProjection matrix_x ∧ stationary_x = zeroProjection matrix_x ∧ positive_x = plusProjection matrix_x :=
  @projectors_x

example : decode_x * encode_x = 1 ∧ encode_x * decode_x = 1 ∧ encode_x * matrix_x = Matrix.diagonal speeds_x * encode_x :=
  @basis_x

example : CanonicalRows matrix_x rows_x :=
  @canonical_rows_x

example : encode_x.mulVec = blockEncode rows_x ∧ decode_x.mulVec = blockDecode rows_x :=
  @coordinates_x_eq

example : reconstruct rows_x = reconstructInBasis encode_x decode_x :=
  @canonical_basis_reconstruct_x

example : reconstruct_x = reconstruct rows_x :=
  @reconstruct_x_eq

example : waves_x = waves matrix_x :=
  @waves_x_eq

example : internal_x = internalChange matrix_x :=
  @internal_x_eq

example : ∀ (l r : Field 3) (k : Fin 3), (waves_x l r).1 k + (waves_x l r).2 k = matrix_x.mulVec (difference r l) k :=
  @signed_wave_sum_x

example : axis_x = referenceAxis matrix_x rows_x :=
  @axis_x_eq

example : (matrix_y * matrix_y) * matrix_y = matrix_y :=
  @cubic_y

example : negative_y = minusProjection matrix_y ∧ stationary_y = zeroProjection matrix_y ∧ positive_y = plusProjection matrix_y :=
  @projectors_y

example : decode_y * encode_y = 1 ∧ encode_y * decode_y = 1 ∧ encode_y * matrix_y = Matrix.diagonal speeds_y * encode_y :=
  @basis_y

example : CanonicalRows matrix_y rows_y :=
  @canonical_rows_y

example : encode_y.mulVec = blockEncode rows_y ∧ decode_y.mulVec = blockDecode rows_y :=
  @coordinates_y_eq

example : reconstruct rows_y = reconstructInBasis encode_y decode_y :=
  @canonical_basis_reconstruct_y

example : reconstruct_y = reconstruct rows_y :=
  @reconstruct_y_eq

example : waves_y = waves matrix_y :=
  @waves_y_eq

example : internal_y = internalChange matrix_y :=
  @internal_y_eq

example : ∀ (l r : Field 3) (k : Fin 3), (waves_y l r).1 k + (waves_y l r).2 k = matrix_y.mulVec (difference r l) k :=
  @signed_wave_sum_y

example : axis_y = referenceAxis matrix_y rows_y :=
  @axis_y_eq

example : directional = combine :=
  @directional_eq

example : graph_blend = blend :=
  @blend_eq

example : graph_euler = planeUpdate :=
  @update_eq

example : ∀ {Gx Gy : PeriodicGrid} (sx sy : ℝ) (u : Plane Gx Gy 3), euler sx sy u = (planeEuler (referenceAxis matrix_x rows_x) (referenceAxis matrix_y rows_y) planeUpdate sx sy) u :=
  @euler_eq

example : ∀ {Gx Gy : PeriodicGrid} (sx sy : ℝ) (u : Plane Gx Gy 3), euler sx sy (euler sx sy u) = (planeEuler (referenceAxis matrix_x rows_x) (referenceAxis matrix_y rows_y) planeUpdate sx sy) ((planeEuler (referenceAxis matrix_x rows_x) (referenceAxis matrix_y rows_y) planeUpdate sx sy) u) :=
  @second_stage_eq

example : ∀ {Gx Gy : PeriodicGrid} (sx sy : ℝ) (u : Plane Gx Gy 3), step sx sy u = planeStep (planeEuler (referenceAxis matrix_x rows_x) (referenceAxis matrix_y rows_y) planeUpdate sx sy) blend u :=
  @step_eq

example : ∀ {Gx Gy : PeriodicGrid} (sx sy : ℝ) (u : Plane Gx Gy 3) (k : Fin 3), planeSum (euler sx sy u) k = planeSum u k :=
  @euler_sum

example : ∀ {Gx Gy : PeriodicGrid} (sx sy : ℝ) (u : Plane Gx Gy 3) (k : Fin 3), planeSum (step sx sy u) k = planeSum u k :=
  @step_sum

end CourantKernel.MatrixWaveInstance
