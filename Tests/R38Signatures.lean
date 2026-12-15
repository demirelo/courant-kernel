import CourantKernel.GeneratedEuler

namespace CourantKernel.GeneratedEuler
open scoped Classical

example : ∀ (q : State),
    pressure q = referencePressure q :=
  @pressure_eq

example : ∀ (q : State) (p : ℝ),
    valid q p ↔ 0 < q .rho ∧ 0 < p :=
  @valid_iff

example : ∀ (left center right : State),
    rawTraces left center right =
      (fun k => (referenceTrace left center right k).1,
       fun k => (referenceTrace left center right k).2) :=
  @rawTraces_eq

example : ∀ (axis : Axis) (q : State) (p : ℝ) (k : Component),
    (physical axis q p).flux k = referenceFlux axis q p k :=
  @physical_flux_eq

example : ∀ (v sound : ℝ) (_hs : 0 ≤ sound),
    acousticRadius v sound = |v| + sound :=
  @acoustic_radius_eq

example : ∀ (axis : Axis) (q : State) (p : ℝ),
    (physical axis q p).speed = referenceSpeed axis q p :=
  @physical_speed_eq

example : ∀ (left right : FaceState) (running : ℝ),
    faceSpeed left right running =
      (max left.speed right.speed, max running (max left.speed right.speed)) :=
  @face_speed_eq

example : ∀ (left right : FaceState) (k : Component),
    laxFace left right k =
      GeneratedBurgersWaves.sharedFlux (left.flux k) (right.flux k)
        (right.conserved k - left.conserved k) (max left.speed right.speed) :=
  @laxFace_eq

example : ∀ (validLeft validRight : Prop),
    flatten validLeft validRight ↔ ¬ validLeft ∨ ¬ validRight :=
  @flatten_iff

example : ∀ (axis : Axis) (left center right : State),
    let lo := fun k => (referenceTrace left center right k).1
    let hi := fun k => (referenceTrace left center right k).2
    traces axis left center right =
      if admissible lo ∧ admissible hi then
        (physical axis lo (referencePressure lo), physical axis hi (referencePressure hi))
      else
        (physical axis center (referencePressure center), physical axis center (referencePressure center)) :=
  @traces_eq

example : ∀ (axis : Axis) (left center right : State)
    (_hCenter : admissible center),
    admissible (traces axis left center right).1.conserved ∧
      admissible (traces axis left center right).2.conserved :=
  @traces_admissible

example : ∀ (axis : Axis) (left center right : State),
    traces axis center center right =
      (physical axis center (pressure center), physical axis center (pressure center)) ∧
    traces axis left center center =
      (physical axis center (pressure center), physical axis center (pressure center)) :=
  @copied_traces

example : ∀ (inverseWidth : ℝ) (cutWest cutEast : Prop)
    (west centerLo centerHi east : FaceState) (k : Component)
    (_hWest : cutWest → west = centerLo) (_hEast : cutEast → east = centerHi),
    directionalRate inverseWidth cutWest cutEast west centerLo centerHi east k =
      waveRate inverseWidth cutWest cutEast west centerLo centerHi east k :=
  @directional_rate_eq_waves

example : ∀ (axis : Axis) (s : Stencil),
    sweepTraces axis s =
      traces axis (if s.cutWest then s.center else s.before) s.center
        (if s.cutEast then s.center else s.after) :=
  @sweep_traces_clamped

example : ∀ (axis : Axis) (inverseWidth : ℝ) (s : Stencil) (k : Component),
    stencilRate axis inverseWidth s k = stencilWaveRate axis inverseWidth s k :=
  @stencil_rate_eq_waves

example : ∀ (nx ny : ℝ) (xStencil yStencil : Stencil) (k : Component),
    planarRate nx ny xStencil yStencil k =
      stencilWaveRate .x nx xStencil k + stencilWaveRate .y ny yStencil k :=
  @planar_rate_eq_waves

private noncomputable def movingState : State
  | .rho => 2
  | .mx => 2
  | .my => -1
  | .energy => 6

private noncomputable def neighboringState : State
  | .rho => 2
  | .mx => 0
  | .my => 1
  | .energy => 4

-- The gas has positive pressure and transports transverse momentum in both directions.
example : admissible movingState ∧ pressure movingState = 19 / 10 ∧
    (physical .x movingState (pressure movingState)).flux .my = -1 ∧
    (physical .y movingState (pressure movingState)).flux .mx = -1 := by
  norm_num [admissible, pressure_eq, referencePressure, gamma, physical_flux_eq, referenceFlux,
    normal, movingState]
  decide

private noncomputable def firstStencil : Stencil :=
  ⟨True, False, movingState, movingState, neighboringState,
    physical .x movingState (pressure movingState),
    physical .x neighboringState (pressure neighboringState)⟩

-- For equal density and unequal normal momentum, the LF mass jump term vanishes.
-- The copied west boundary then gives a nonzero rate at positive inverse width.
example : stencilRate .x 3 firstStencil .rho = 3 := by
  simp only [stencilRate, sweepTraces, firstStencil, if_true, directionalRate, if_false]
  rw [laxFace_eq]
  simp only [physical_flux_eq]
  norm_num [GeneratedBurgersWaves.sharedFlux, referenceFlux, normal, physical, movingState,
    neighboringState]

end CourantKernel.GeneratedEuler
