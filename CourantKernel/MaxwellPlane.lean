import CourantKernel.MaxwellLine

/-!
# Exact conservation and directional reductions of the Maxwell plane update

Each Euler stage reconstructs both directions from the same input state.
It subtracts the x change and then the y change. The proofs concern real
arithmetic on the periodic square grid.
-/

namespace CourantKernel.MaxwellPlane

noncomputable section

open MaxwellLine (Axis Polarization Wave Fields add sub scaleField)

/-- The first coordinate is x and the second coordinate is y. -/
abbrev State (G : PeriodicGrid) := G.Cell → G.Cell → Fields

inductive Component where
  | ex | ey | ez | bx | byField | bz

def component : Component → Fields → ℝ
  | .ex, q => q.ex
  | .ey, q => q.ey
  | .ez, q => q.ez
  | .bx, q => q.bx
  | .byField, q => q.byField
  | .bz, q => q.bz

def componentSum {G : PeriodicGrid} (c : Component) (u : State G) : ℝ :=
  ∑ y, ∑ x, component c (u x y)

/-- Extract the line in the chosen direction at the transverse index. -/
def slice {G : PeriodicGrid} : Axis → State G → G.Cell → MaxwellLine.State G
  | .x, u, y => fun x => u x y
  | .y, u, x => fun y => u x y

/-- Embed a line in the chosen direction by repeating it at every transverse index. -/
def embed {G : PeriodicGrid} : Axis → MaxwellLine.State G → State G
  | .x, u => fun x _ => u x
  | .y, u => fun _ y => u y

def ConstantAcross {G : PeriodicGrid} (axis : Axis) (u : State G) : Prop :=
  ∀ j k, slice axis u j = slice axis u k

def lineChange {G : PeriodicGrid} (axis : Axis) (u : MaxwellLine.State G) (j : G.Cell) : Fields :=
  let left := MaxwellLine.leftTrace axis u j
  let right := MaxwellLine.rightTrace axis u j
  let incoming := MaxwellLine.fluctuationPlus axis (MaxwellLine.rightTrace axis u (j - 1)) left
  let outgoing := MaxwellLine.fluctuationMinus axis right (MaxwellLine.leftTrace axis u (j + 1))
  add (add incoming outgoing) (MaxwellLine.volume axis left right)

/-- Subtract the y change from the x-updated cell. Both changes use the
original stage input for reconstruction. -/
def euler {G : PeriodicGrid} (scale : ℝ) (u : State G) : State G :=
  fun x y =>
    sub (MaxwellLine.euler .x scale (slice .x u y) x)
      (scaleField scale (lineChange .y (slice .y u x) y))

def ssprk2 {G : PeriodicGrid} (scale : ℝ) (u : State G) : State G :=
  fun x y =>
    add (scaleField (1 / 2) (u x y))
      (scaleField (1 / 2) (euler scale (euler scale u) x y))

private theorem component_add (c : Component) (q r : Fields) :
    component c (add q r) = component c q + component c r := by
  cases c <;> rfl

private theorem component_sub (c : Component) (q r : Fields) :
    component c (sub q r) = component c q - component c r := by
  cases c <;> rfl

private theorem component_scale (c : Component) (scale : ℝ) (q : Fields) :
    component c (scaleField scale q) = scale * component c q := by
  cases c <;> rfl

private theorem line_euler_eq {G : PeriodicGrid} (axis : Axis) (scale : ℝ)
    (u : MaxwellLine.State G) (j : G.Cell) :
    MaxwellLine.euler axis scale u j = sub (u j) (scaleField scale (lineChange axis u j)) := rfl

/-- The longitudinal fields have zero change in every directional Euler stage. -/
theorem line_euler_longitudinal {G : PeriodicGrid} (axis : Axis) (scale : ℝ)
    (u : MaxwellLine.State G) (j : G.Cell) :
    MaxwellLine.longitudinal axis (MaxwellLine.euler axis scale u j) =
      MaxwellLine.longitudinal axis (u j) := by
  cases axis <;> simp [line_euler_eq, lineChange, MaxwellLine.longitudinal, MaxwellLine.fluctuationPlus,
    MaxwellLine.fluctuationMinus, MaxwellLine.volume, MaxwellLine.flux, MaxwellLine.leftTrace,
    MaxwellLine.rightTrace, MaxwellLine.decode, add, sub, scaleField]

private theorem electric_of_project (axis : Axis) (pol : Polarization) (q : Fields) :
    (MaxwellLine.pair axis pol q).1 =
      (1 / 2) * MaxwellLine.project axis pol .plus q + (1 / 2) * MaxwellLine.project axis pol .minus q := by
  cases axis <;> cases pol <;>
    norm_num [MaxwellLine.project, MaxwellLine.pair, MaxwellLine.speed, MaxwellLine.sign] <;> ring

private theorem magnetic_of_project (axis : Axis) (pol : Polarization) (q : Fields) :
    (MaxwellLine.pair axis pol q).2 =
      (MaxwellLine.sign axis pol / 2) * (MaxwellLine.project axis pol .plus q - MaxwellLine.project axis pol .minus q) := by
  cases axis <;> cases pol <;>
    norm_num [MaxwellLine.project, MaxwellLine.pair, MaxwellLine.speed, MaxwellLine.sign] <;> ring

private theorem line_euler_pair_mass_one {G : PeriodicGrid}
    (axis : Axis) (pol : Polarization) (u : MaxwellLine.State G) :
    GridOperator.mass (fun j => (MaxwellLine.pair axis pol (MaxwellLine.euler axis 1 u j)).1) =
      GridOperator.mass (fun j => (MaxwellLine.pair axis pol (u j)).1) ∧
    GridOperator.mass (fun j => (MaxwellLine.pair axis pol (MaxwellLine.euler axis 1 u j)).2) =
      GridOperator.mass (fun j => (MaxwellLine.pair axis pol (u j)).2) := by
  have hstep : SignedUpwind.StepAdmissible 1 1 := by norm_num [SignedUpwind.StepAdmissible]
  have hmass (wave : Wave) :
      GridOperator.mass (MaxwellLine.projectState axis pol wave (MaxwellLine.euler axis 1 u)) =
        GridOperator.mass (MaxwellLine.projectState axis pol wave u) := by
    have hprojection := MaxwellLine.project_euler_eq_minmod axis pol wave 1 1 hstep u
    rw [div_one] at hprojection
    rw [hprojection]
    exact Minmod.update_massPreserving _ _ _ hstep _
  have hp := hmass .plus
  have hm := hmass .minus
  simp only [GridOperator.mass, MaxwellLine.projectState] at hp hm
  constructor
  · simp only [GridOperator.mass, electric_of_project, Finset.sum_add_distrib, ← Finset.mul_sum, hp, hm]
  · simp only [GridOperator.mass, magnetic_of_project, ← Finset.mul_sum, Finset.sum_sub_distrib, hp, hm]

private theorem line_euler_component_sum_one {G : PeriodicGrid} (axis : Axis) (c : Component)
    (u : MaxwellLine.State G) :
    GridOperator.mass (fun j => component c (MaxwellLine.euler axis 1 u j)) =
      GridOperator.mass (fun j => component c (u j)) := by
  have hfirst := line_euler_pair_mass_one axis .first u
  have hsecond := line_euler_pair_mass_one axis .second u
  have hlong (j : G.Cell) := line_euler_longitudinal axis 1 u j
  cases axis <;> cases c
  all_goals first
    | simpa only [component, MaxwellLine.pair] using hfirst.1
    | simpa only [component, MaxwellLine.pair] using hfirst.2
    | simpa only [component, MaxwellLine.pair] using hsecond.1
    | simpa only [component, MaxwellLine.pair] using hsecond.2
    | exact Finset.sum_congr rfl fun j _ => congrArg Prod.fst (hlong j)
    | exact Finset.sum_congr rfl fun j _ => congrArg Prod.snd (hlong j)

private theorem line_change_sum_zero {G : PeriodicGrid} (axis : Axis) (c : Component)
    (u : MaxwellLine.State G) :
    (∑ j, component c (lineChange axis u j)) = 0 := by
  have hsum := line_euler_component_sum_one axis c u
  simp only [GridOperator.mass, line_euler_eq, component_sub,
    component_scale, one_mul, Finset.sum_sub_distrib] at hsum
  linarith

/-- Each of the six component sums is conserved by a directional Euler stage. -/
theorem line_euler_component_sum {G : PeriodicGrid} (axis : Axis) (c : Component) (scale : ℝ)
    (u : MaxwellLine.State G) :
    GridOperator.mass (fun j => component c (MaxwellLine.euler axis scale u j)) =
      GridOperator.mass (fun j => component c (u j)) := by
  simp only [GridOperator.mass, line_euler_eq, component_sub, component_scale,
    Finset.sum_sub_distrib, ← Finset.mul_sum, line_change_sum_zero, mul_zero, sub_zero]

/-- The unsplit Euler stage conserves every periodic plane component sum. -/
theorem euler_component_sum {G : PeriodicGrid} (c : Component) (scale : ℝ) (u : State G) :
    componentSum c (euler scale u) = componentSum c u := by
  have hY : (∑ y, ∑ x, component c (lineChange .y (slice .y u x) y)) = 0 := by
    rw [Finset.sum_comm]
    simp only [line_change_sum_zero, Finset.sum_const_zero]
  have hX (y : G.Cell) : (∑ x, component c (MaxwellLine.euler .x scale (slice .x u y) x)) =
      ∑ x, component c (u x y) :=
    line_euler_component_sum .x c scale (slice .x u y)
  simp only [componentSum, euler, component_sub, component_scale, Finset.sum_sub_distrib,
    ← Finset.mul_sum, hX, hY, mul_zero, sub_zero]

/-- The full unsplit SSPRK2 step conserves every periodic plane component sum. -/
theorem ssprk2_component_sum {G : PeriodicGrid} (c : Component) (scale : ℝ) (u : State G) :
    componentSum c (ssprk2 scale u) = componentSum c u := by
  have hblend : componentSum c (ssprk2 scale u) =
      (1 / 2) * componentSum c u + (1 / 2) * componentSum c (euler scale (euler scale u)) := by
    simp only [componentSum, ssprk2, component_add, component_scale, Finset.sum_add_distrib, Finset.mul_sum]
  rw [hblend, euler_component_sum, euler_component_sum]
  ring

/-- Conservation holds after any number of identical unsplit steps. -/
theorem iterate_component_sum {G : PeriodicGrid} (c : Component) (scale : ℝ) (steps : ℕ)
    (u : State G) : componentSum c ((ssprk2 scale)^[steps] u) = componentSum c u := by
  induction steps with
  | zero => rfl
  | succ k ih => rw [Function.iterate_succ_apply', ssprk2_component_sum, ih]

private theorem slice_embed {G : PeriodicGrid} (axis : Axis) (u : MaxwellLine.State G) (j : G.Cell) :
    slice axis (embed axis u) j = u := by
  cases axis <;> rfl

/-- Constancy across a direction is equivalent to embedding a single line
that varies along that direction. -/
theorem constantAcross_iff_embed {G : PeriodicGrid} (axis : Axis) (u : State G) :
    ConstantAcross axis u ↔ ∃ line : MaxwellLine.State G, u = embed axis line := by
  constructor
  · intro h
    refine ⟨slice axis u 0, ?_⟩
    funext x y
    cases axis
    · exact congrFun (h y 0) x
    · exact congrFun (h x 0) y
  · rintro ⟨line, rfl⟩ j k
    simp only [slice_embed]

private def zeroField : Fields := ⟨0, 0, 0, 0, 0, 0⟩

private theorem constant_line_change {G : PeriodicGrid} (axis : Axis) (q : Fields) (j : G.Cell) :
    lineChange axis (fun _ => q) j = zeroField := by
  cases axis <;> simp [lineChange, MaxwellLine.fluctuationPlus, MaxwellLine.fluctuationMinus,
    MaxwellLine.volume, MaxwellLine.flux, MaxwellLine.leftTrace, MaxwellLine.rightTrace,
    MaxwellLine.decode, MaxwellLine.halfSlope, MaxwellLine.projectState, MaxwellLine.cMinmod,
    add, sub, scaleField, zeroField]

private theorem sub_scaled_zero (q : Fields) (scale : ℝ) :
    sub q (scaleField scale zeroField) = q := by
  cases q
  simp [sub, scaleField, zeroField]

/-- An Euler stage on an embedded line preserves the embedding and applies
the line Euler stage in its varying direction. -/
theorem euler_embed {G : PeriodicGrid} (axis : Axis) (scale : ℝ) (u : MaxwellLine.State G) :
    euler scale (embed axis u) = embed axis (MaxwellLine.euler axis scale u) := by
  funext x y
  cases axis
  · change sub (MaxwellLine.euler .x scale u x)
      (scaleField scale (lineChange .y (fun _ => u x) y)) = MaxwellLine.euler .x scale u x
    rw [constant_line_change, sub_scaled_zero]
  · change sub (MaxwellLine.euler .x scale (fun _ => u y) x)
      (scaleField scale (lineChange .y u y)) = MaxwellLine.euler .y scale u y
    rw [line_euler_eq .x, constant_line_change, sub_scaled_zero, line_euler_eq .y]

/-- Both Euler stages preserve the embedding, as does their final half blend. -/
theorem ssprk2_embed {G : PeriodicGrid} (axis : Axis) (scale : ℝ) (u : MaxwellLine.State G) :
    ssprk2 scale (embed axis u) = embed axis (MaxwellLine.ssprk2 axis scale u) := by
  funext x y
  simp only [ssprk2, euler_embed]
  cases axis <;> rfl

/-- Repeated unsplit steps remain embedded one-dimensional steps. -/
theorem iterate_embed {G : PeriodicGrid} (axis : Axis) (scale : ℝ) (steps : ℕ)
    (u : MaxwellLine.State G) :
    (ssprk2 scale)^[steps] (embed axis u) = embed axis ((MaxwellLine.ssprk2 axis scale)^[steps] u) := by
  induction steps with
  | zero => rfl
  | succ k ih => simp only [Function.iterate_succ_apply', ih, ssprk2_embed]

/-- The real planner bound implies the scalar minmod CFL bound for either speed. -/
theorem plan_cfl (wave : Wave) (scale : ℝ) (hscale : 0 ≤ scale)
    (hsum : 2 * scale ≤ 2 / 5) : Minmod.CFL (MaxwellLine.speed wave) scale 1 := by
  refine ⟨⟨hscale, by norm_num⟩, ?_⟩
  cases wave <;> norm_num [SignedUpwind.courant, MaxwellLine.speed] <;> linarith

/-- Every characteristic of an embedded line has nonincreasing variation
under the scalar minmod CFL bound, after arbitrarily many plane steps. -/
theorem iterate_embed_characteristic_tvd {G : PeriodicGrid}
    (axis : Axis) (pol : Polarization) (wave : Wave) (dt dx : ℝ)
    (hCFL : Minmod.CFL (MaxwellLine.speed wave) dt dx) (steps : ℕ)
    (u : MaxwellLine.State G) (j : G.Cell) :
    PeriodicGrid.totalVariation
        (MaxwellLine.projectState axis pol wave (slice axis ((ssprk2 (dt / dx))^[steps] (embed axis u)) j)) ≤
      PeriodicGrid.totalVariation (MaxwellLine.projectState axis pol wave u) := by
  rw [iterate_embed, slice_embed]
  induction steps with
  | zero => exact le_rfl
  | succ k ih =>
    rw [Function.iterate_succ_apply']
    exact (MaxwellLine.ssprk2_characteristic_tvd axis pol wave dt dx hCFL _).trans ih

end

end CourantKernel.MaxwellPlane
