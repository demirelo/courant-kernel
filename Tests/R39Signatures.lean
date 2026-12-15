import CourantKernel.GeneratedEulerWaves

namespace CourantKernel.GeneratedEulerWaves
open scoped Classical
open GeneratedEuler (Axis Component State FaceState Stencil)

example : ∀ (left right : FaceState) (k : Component),
    (waves left right k).1 = GeneratedEuler.laxFace left right k - left.flux k ∧
    (waves left right k).2 = right.flux k - GeneratedEuler.laxFace left right k :=
  @waves_eq_fluxes

example : ∀ (left right : FaceState) (k : Component),
    (waves left right k).1 + (waves left right k).2 = right.flux k - left.flux k :=
  @waves_sum

example : ∀ (left right : FaceState) (k : Component)
    (_hTrace : left.conserved k = right.conserved k) (_hFlux : left.flux k = right.flux k),
    waves left right k = (0, 0) :=
  @zero_endpoint_waves

example : ∀ (lo hi : FaceState) (k : Component),
    internalChange lo hi k = hi.flux k - lo.flux k :=
  @internal_change_eq

example : ∀ (incoming internal : ℝ),
    carry incoming internal = incoming + internal :=
  @carry_eq

example : ∀ (cells carried outgoing : ℝ),
    directionalUpdate cells carried outgoing = -cells * (carried + outgoing) :=
  @directional_update_eq

example : ∀ (prior rate : ℝ),
    accumulatedRate prior rate = prior + rate :=
  @accumulated_rate_eq

example : ∀ (left center right : State),
    GeneratedEuler.rawTraces center center right = (center, center) ∧
      GeneratedEuler.rawTraces left center center = (center, center) :=
  @copied_raw_traces

example : ∀ (cells : ℝ) (cutWest cutEast : Prop)
    (west lo hi east : FaceState) (k : Component)
    (_hFirst : cutWest → lo.flux k = hi.flux k),
    directionalCellRate cells cutWest cutEast west lo hi east k =
      GeneratedEuler.directionalRate cells cutWest cutEast west lo hi east k :=
  @directional_rate_eq_conservative

example : ∀ (axis : Axis) (cells : ℝ) (s : Stencil) (k : Component),
    stencilRate axis cells s k = GeneratedEuler.stencilRate axis cells s k :=
  @stencil_rate_eq_conservative

example : ∀ (axis : Axis) (s : Stencil) (k : Component)
    (_hWest : s.cutWest) (_hEast : s.cutEast),
    stencilRate axis 1 s k = 0 :=
  @singleton_rate_zero

example : ∀ (nx ny : ℝ) (xStencil yStencil : Stencil) (k : Component),
    planarRate nx ny xStencil yStencil k = GeneratedEuler.planarRate nx ny xStencil yStencil k :=
  @planar_rate_eq_conservative

private noncomputable def upstream : State
  | .rho => 2
  | .mx => 2
  | .my => -1
  | .energy => 6

private noncomputable def downstream : State
  | .rho => 2
  | .mx => 0
  | .my => 1
  | .energy => 4

private noncomputable def firstStencil : Stencil :=
  ⟨True, False, upstream, upstream, downstream,
    GeneratedEuler.physical .x upstream (GeneratedEuler.pressure upstream),
    GeneratedEuler.physical .x downstream (GeneratedEuler.pressure downstream)⟩

-- For equal densities at the right face, the density jump contributes zero
-- dissipation. Distinct normal momenta give a nonzero first-cell density rate.
example : stencilRate .x 3 firstStencil .rho = 3 := by
  simp only [stencil_rate_eq_conservative, GeneratedEuler.stencilRate, firstStencil,
    GeneratedEuler.sweepTraces, if_true, GeneratedEuler.directionalRate, if_false]
  rw [GeneratedEuler.laxFace_eq]
  simp only [GeneratedEuler.physical_flux_eq]
  norm_num [GeneratedBurgersWaves.sharedFlux, GeneratedEuler.referenceFlux, GeneratedEuler.normal,
    GeneratedEuler.physical, upstream, downstream]

private noncomputable def singletonStencil : Stencil :=
  { firstStencil with cutEast := True }

example : stencilRate .y 1 singletonStencil .energy = 0 := by
  apply singleton_rate_zero <;> trivial

end CourantKernel.GeneratedEulerWaves
