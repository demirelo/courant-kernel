import CourantKernel.Minmod

/-!
# Exact Maxwell characteristic line update

The physical flux, reconstructed traces, signed jump split, and within-cell
flux change describe one coordinate direction of the native Maxwell update
over the reals. The two transverse pairs reduce to independent signed
minmod waves. The longitudinal fields are stationary in that direction.
-/

namespace CourantKernel.MaxwellLine

noncomputable section

inductive Axis where
  | x | y

inductive Polarization where
  | first | second

inductive Wave where
  | plus | minus

structure Fields where
  ex : ℝ
  ey : ℝ
  ez : ℝ
  bx : ℝ
  byField : ℝ
  bz : ℝ

abbrev State (G : PeriodicGrid) := G.Cell → Fields

def speed : Wave → ℝ
  | .plus => 1
  | .minus => -1

def sign : Axis → Polarization → ℝ
  | .x, .first => 1
  | .x, .second => -1
  | .y, .first => -1
  | .y, .second => 1

/-- Electric then magnetic field in each transverse polarization. -/
def pair : Axis → Polarization → Fields → ℝ × ℝ
  | .x, .first, q => (q.ey, q.bz)
  | .x, .second, q => (q.ez, q.byField)
  | .y, .first, q => (q.ex, q.bz)
  | .y, .second, q => (q.ez, q.bx)

def longitudinal : Axis → Fields → ℝ × ℝ
  | .x, q => (q.ex, q.bx)
  | .y, q => (q.ey, q.byField)

def project (axis : Axis) (pol : Polarization) (wave : Wave) (q : Fields) : ℝ :=
  (pair axis pol q).1 + speed wave * sign axis pol * (pair axis pol q).2

def projectState {G : PeriodicGrid}
    (axis : Axis) (pol : Polarization) (wave : Wave) (u : State G) : PeriodicGrid.State G :=
  fun j => project axis pol wave (u j)

def add (q r : Fields) : Fields :=
  ⟨q.ex + r.ex, q.ey + r.ey, q.ez + r.ez, q.bx + r.bx, q.byField + r.byField, q.bz + r.bz⟩

def sub (q r : Fields) : Fields :=
  ⟨q.ex - r.ex, q.ey - r.ey, q.ez - r.ez, q.bx - r.bx, q.byField - r.byField, q.bz - r.bz⟩

def scaleField (scale : ℝ) (q : Fields) : Fields :=
  ⟨scale * q.ex, scale * q.ey, scale * q.ez, scale * q.bx, scale * q.byField, scale * q.bz⟩

/-- The two physical fluxes use component order Ex, Ey, Ez, Bx, By, Bz. -/
def flux : Axis → Fields → Fields
  | .x, q => ⟨0, q.bz, -q.byField, 0, -q.ez, q.ey⟩
  | .y, q => ⟨-q.bz, 0, q.bx, q.ez, 0, -q.ex⟩

/-- Decode transverse traces and set both zero-speed trace components to zero. -/
def decode (axis : Axis) (z : Polarization → Wave → ℝ) : Fields :=
  let p₁ := z .first .plus
  let m₁ := z .first .minus
  let p₂ := z .second .plus
  let m₂ := z .second .minus
  match axis with
  | .x => ⟨0, (1 / 2) * (p₁ + m₁), (1 / 2) * (p₂ + m₂), 0,
           (1 / 2) * (m₂ - p₂), (1 / 2) * (p₁ - m₁)⟩
  | .y => ⟨(1 / 2) * (p₁ + m₁), 0, (1 / 2) * (p₂ + m₂), (1 / 2) * (p₂ - m₂),
           0, (1 / 2) * (m₁ - p₁)⟩

/-- The maximum and minimum expression used by the C limiter. -/
def cMinmod (a b : ℝ) : ℝ :=
  max 0 (min a b) + min 0 (max a b)

def halfSlope {G : PeriodicGrid}
    (axis : Axis) (pol : Polarization) (wave : Wave) (u : State G) (j : G.Cell) : ℝ :=
  let z := projectState axis pol wave u
  (1 / 2) * cMinmod (z j - z (j - 1)) (z (j + 1) - z j)

def leftTrace {G : PeriodicGrid} (axis : Axis) (u : State G) (j : G.Cell) : Fields :=
  decode axis fun pol wave => project axis pol wave (u j) - halfSlope axis pol wave u j

def rightTrace {G : PeriodicGrid} (axis : Axis) (u : State G) (j : G.Cell) : Fields :=
  decode axis fun pol wave => project axis pol wave (u j) + halfSlope axis pol wave u j

def fluctuationMinus (axis : Axis) (left right : Fields) : Fields :=
  let jump := sub right left
  scaleField (-(1 / 2)) (sub jump (flux axis jump))

def fluctuationPlus (axis : Axis) (left right : Fields) : Fields :=
  let jump := sub right left
  scaleField (1 / 2) (add jump (flux axis jump))

def volume (axis : Axis) (left right : Fields) : Fields :=
  sub (flux axis right) (flux axis left)

/-- One directional Euler stage, with the incoming plus wave first, then the
outgoing-interface minus wave, then the within-cell flux change. -/
def euler {G : PeriodicGrid} (axis : Axis) (scale : ℝ) (u : State G) : State G :=
  fun j =>
    let left := leftTrace axis u j
    let right := rightTrace axis u j
    let incoming := fluctuationPlus axis (rightTrace axis u (j - 1)) left
    let outgoing := fluctuationMinus axis right (leftTrace axis u (j + 1))
    sub (u j) (scaleField scale (add (add incoming outgoing) (volume axis left right)))

def ssprk2 {G : PeriodicGrid} (axis : Axis) (scale : ℝ) (u : State G) : State G :=
  fun j =>
    add (scaleField (1 / 2) (u j))
      (scaleField (1 / 2) (euler axis scale (euler axis scale u) j))

def midpoint {G : PeriodicGrid} (u v : PeriodicGrid.State G) : PeriodicGrid.State G :=
  fun j => (1 / 2) * u j + (1 / 2) * v j

def scalarSSPRK2 {G : PeriodicGrid} (a dt dx : ℝ) (u : PeriodicGrid.State G) : PeriodicGrid.State G :=
  midpoint u (Minmod.update a dt dx (Minmod.update a dt dx u))

private theorem project_add (axis : Axis) (pol : Polarization) (wave : Wave) (q r : Fields) :
    project axis pol wave (add q r) = project axis pol wave q + project axis pol wave r := by
  cases axis <;> cases pol <;> simp [project, pair, add] <;> ring

private theorem project_sub (axis : Axis) (pol : Polarization) (wave : Wave) (q r : Fields) :
    project axis pol wave (sub q r) = project axis pol wave q - project axis pol wave r := by
  cases axis <;> cases pol <;> simp [project, pair, sub] <;> ring

private theorem project_scale (axis : Axis) (pol : Polarization) (wave : Wave) (c : ℝ) (q : Fields) :
    project axis pol wave (scaleField c q) = c * project axis pol wave q := by
  cases axis <;> cases pol <;> simp [project, pair, scaleField] <;> ring

private theorem project_flux (axis : Axis) (pol : Polarization) (wave : Wave) (q : Fields) :
    project axis pol wave (flux axis q) = speed wave * project axis pol wave q := by
  cases axis <;> cases pol <;> cases wave <;> norm_num [project, pair, speed, sign, flux] <;> ring

private theorem project_decode (axis : Axis) (pol : Polarization) (wave : Wave)
    (z : Polarization → Wave → ℝ) : project axis pol wave (decode axis z) = z pol wave := by
  cases axis <;> cases pol <;> cases wave <;> norm_num [project, pair, speed, sign, decode] <;> ring

private theorem project_leftTrace {G : PeriodicGrid}
    (axis : Axis) (pol : Polarization) (wave : Wave) (u : State G) (j : G.Cell) :
    project axis pol wave (leftTrace axis u j) =
      Minmod.leftReconstruction (projectState axis pol wave u) j := by
  rw [leftTrace, project_decode, Minmod.leftReconstruction_eq_slope]
  rfl

private theorem project_rightTrace {G : PeriodicGrid}
    (axis : Axis) (pol : Polarization) (wave : Wave) (u : State G) (j : G.Cell) :
    project axis pol wave (rightTrace axis u j) =
      Minmod.rightReconstruction (projectState axis pol wave u) j := by
  rw [rightTrace, project_decode, Minmod.rightReconstruction_eq_slope]
  rfl

/-- The independently defined physical Euler stage projects to the signed scalar update. -/
theorem project_euler_eq_minmod {G : PeriodicGrid}
    (axis : Axis) (pol : Polarization) (wave : Wave) (dt dx : ℝ)
    (hstep : SignedUpwind.StepAdmissible dt dx) (u : State G) :
    projectState axis pol wave (euler axis (dt / dx) u) =
      Minmod.update (speed wave) dt dx (projectState axis pol wave u) := by
  funext j
  cases wave with
  | plus =>
    rw [Minmod.update_of_nonnegativeVelocity _ _ _ (by norm_num [speed]) hstep]
    simp only [projectState, euler, fluctuationPlus, fluctuationMinus, volume,
      project_sub, project_add, project_scale, project_flux, project_leftTrace, project_rightTrace]
    norm_num [speed, SignedUpwind.courant]
    ring_nf
    simp
  | minus =>
    rw [Minmod.update_of_negativeVelocity _ _ _ (by norm_num [speed]) hstep]
    simp only [projectState, euler, fluctuationPlus, fluctuationMinus, volume,
      project_sub, project_add, project_scale, project_flux, project_leftTrace, project_rightTrace]
    norm_num [speed, SignedUpwind.courant]
    ring

/-- Projection commutes with the two Euler stages and final half blend. -/
theorem project_ssprk2_eq_minmod {G : PeriodicGrid}
    (axis : Axis) (pol : Polarization) (wave : Wave) (dt dx : ℝ)
    (hstep : SignedUpwind.StepAdmissible dt dx) (u : State G) :
    projectState axis pol wave (ssprk2 axis (dt / dx) u) =
      scalarSSPRK2 (speed wave) dt dx (projectState axis pol wave u) := by
  funext j
  change project axis pol wave (add (scaleField (1 / 2) (u j))
    (scaleField (1 / 2) (euler axis (dt / dx) (euler axis (dt / dx) u) j))) = _
  rw [project_add, project_scale, project_scale]
  change (1 / 2) * projectState axis pol wave u j +
    (1 / 2) * projectState axis pol wave (euler axis (dt / dx) (euler axis (dt / dx) u)) j = _
  rw [project_euler_eq_minmod axis pol wave dt dx hstep,
      project_euler_eq_minmod axis pol wave dt dx hstep]
  rfl

private theorem midpoint_tv {G : PeriodicGrid} (u v : PeriodicGrid.State G) :
    PeriodicGrid.totalVariation (midpoint u v) ≤
      (1 / 2) * PeriodicGrid.totalVariation u + (1 / 2) * PeriodicGrid.totalVariation v := by
  simp only [PeriodicGrid.totalVariation, Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro j _
  change |(1 / 2) * u (j + 1) + (1 / 2) * v (j + 1) -
    ((1 / 2) * u j + (1 / 2) * v j)| ≤
    (1 / 2) * |u (j + 1) - u j| + (1 / 2) * |v (j + 1) - v j|
  rw [show (1 / 2) * u (j + 1) + (1 / 2) * v (j + 1) - ((1 / 2) * u j + (1 / 2) * v j) =
    (1 / 2) * (u (j + 1) - u j) + (1 / 2) * (v (j + 1) - v j) by ring]
  simpa only [abs_mul, abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 1 / 2)] using
    abs_add_le ((1 / 2) * (u (j + 1) - u j)) ((1 / 2) * (v (j + 1) - v j))

/-- Each characteristic has nonincreasing periodic line variation under the
scalar minmod CFL hypothesis. -/
theorem ssprk2_characteristic_tvd {G : PeriodicGrid}
    (axis : Axis) (pol : Polarization) (wave : Wave) (dt dx : ℝ)
    (hCFL : Minmod.CFL (speed wave) dt dx) (u : State G) :
    PeriodicGrid.totalVariation (projectState axis pol wave (ssprk2 axis (dt / dx) u)) ≤
      PeriodicGrid.totalVariation (projectState axis pol wave u) := by
  rw [project_ssprk2_eq_minmod axis pol wave dt dx hCFL.1]
  let z := projectState axis pol wave u
  let U := Minmod.update (G := G) (speed wave) dt dx
  have hU : Harten.TVD U := Minmod.update_tvd _ _ _ hCFL
  have htwo : PeriodicGrid.totalVariation (U (U z)) ≤ PeriodicGrid.totalVariation z :=
    (hU (U z)).trans (hU z)
  exact (midpoint_tv z (U (U z))).trans (by linarith)

private theorem scalarSSPRK2_mass {G : PeriodicGrid} (a dt dx : ℝ)
    (hstep : SignedUpwind.StepAdmissible dt dx) :
    GridOperator.MassPreserving (scalarSSPRK2 (G := G) a dt dx) := by
  intro u
  let U := Minmod.update (G := G) a dt dx
  have hU : GridOperator.MassPreserving U := Minmod.update_massPreserving _ _ _ hstep
  have htwo : GridOperator.mass (U (U u)) = GridOperator.mass u := (hU (U u)).trans (hU u)
  change (∑ j, ((1 / 2) * u j + (1 / 2) * U (U u) j)) = ∑ j, u j
  rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
  change (1 / 2) * GridOperator.mass u + (1 / 2) * GridOperator.mass (U (U u)) = GridOperator.mass u
  rw [htwo]
  ring

private theorem electric_of_project (axis : Axis) (pol : Polarization) (q : Fields) :
    (pair axis pol q).1 = (1 / 2) * project axis pol .plus q + (1 / 2) * project axis pol .minus q := by
  cases axis <;> cases pol <;> norm_num [project, pair, speed, sign] <;> ring

private theorem magnetic_of_project (axis : Axis) (pol : Polarization) (q : Fields) :
    (pair axis pol q).2 = (sign axis pol / 2) * (project axis pol .plus q - project axis pol .minus q) := by
  cases axis <;> cases pol <;> norm_num [project, pair, speed, sign] <;> ring

/-- Both physical component sums of a transverse pair are conserved on the
periodic line. Conservation needs no CFL upper bound. -/
theorem ssprk2_pair_mass {G : PeriodicGrid}
    (axis : Axis) (pol : Polarization) (dt dx : ℝ)
    (hstep : SignedUpwind.StepAdmissible dt dx) (u : State G) :
    GridOperator.mass (fun j => (pair axis pol (ssprk2 axis (dt / dx) u j)).1) =
      GridOperator.mass (fun j => (pair axis pol (u j)).1) ∧
    GridOperator.mass (fun j => (pair axis pol (ssprk2 axis (dt / dx) u j)).2) =
      GridOperator.mass (fun j => (pair axis pol (u j)).2) := by
  have hmass (wave : Wave) :
      GridOperator.mass (projectState axis pol wave (ssprk2 axis (dt / dx) u)) =
        GridOperator.mass (projectState axis pol wave u) := by
    rw [project_ssprk2_eq_minmod axis pol wave dt dx hstep]
    exact scalarSSPRK2_mass _ _ _ hstep _
  have hp := hmass .plus
  have hm := hmass .minus
  simp only [GridOperator.mass, projectState] at hp hm
  constructor
  · simp only [GridOperator.mass, electric_of_project, Finset.sum_add_distrib, ← Finset.mul_sum, hp, hm]
  · simp only [GridOperator.mass, magnetic_of_project, ← Finset.mul_sum, Finset.sum_sub_distrib, hp, hm]

private theorem euler_longitudinal {G : PeriodicGrid} (axis : Axis) (scale : ℝ)
    (u : State G) (j : G.Cell) :
    longitudinal axis (euler axis scale u j) = longitudinal axis (u j) := by
  cases axis <;> simp [longitudinal, euler, fluctuationPlus, fluctuationMinus, volume,
    flux, leftTrace, rightTrace, decode, add, sub, scaleField]

private theorem longitudinal_midpoint (axis : Axis) (q r : Fields) :
    longitudinal axis (add (scaleField (1 / 2) q) (scaleField (1 / 2) r)) =
      ((1 / 2) * (longitudinal axis q).1 + (1 / 2) * (longitudinal axis r).1,
       (1 / 2) * (longitudinal axis q).2 + (1 / 2) * (longitudinal axis r).2) := by
  cases axis <;> rfl

/-- Both longitudinal components are unchanged in every cell after the line step. -/
theorem ssprk2_longitudinal {G : PeriodicGrid}
    (axis : Axis) (scale : ℝ) (u : State G) (j : G.Cell) :
    longitudinal axis (ssprk2 axis scale u j) = longitudinal axis (u j) := by
  rw [ssprk2, longitudinal_midpoint, euler_longitudinal, euler_longitudinal]
  apply Prod.ext <;> simp <;> ring

end

end CourantKernel.MaxwellLine
