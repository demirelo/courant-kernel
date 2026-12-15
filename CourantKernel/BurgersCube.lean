import CourantKernel.BurgersPlane

/-! Exact real stages for periodic three-dimensional inviscid Burgers flow.

Each directional change uses the same cell averages. The wave identities
apply to the guarded public expressions over the reals.
-/
namespace CourantKernel.BurgersCube

open scoped BigOperators

noncomputable section

inductive Axis where
  | x | y | z

/-- Cell averages indexed by `x`, then `y`, then `z`. -/
abbrev State (G : PeriodicGrid) := G.Cell → G.Cell → G.Cell → ℝ

variable {G : PeriodicGrid}

/-- A line with the other two coordinates fixed in their original order. -/
def line (axis : Axis) (u : State G) (a b : G.Cell) : G.State :=
  match axis with
  | .x => fun i => u i a b
  | .y => fun i => u a i b
  | .z => fun i => u a b i

/-- The two reconstructed traces at the face between `i` and `i + 1`. -/
def faceTraces (axis : Axis) (u : State G) (a b i : G.Cell) : ℝ × ℝ :=
  (BurgersLine.rightTrace .periodic (line axis u a b) i,
   BurgersLine.leftTrace .periodic (line axis u a b) (i + 1))

/-- The pinned LF wave denominator vanishes precisely when both traces vanish. -/
theorem localSpeed_eq_zero_iff {G : PeriodicGrid} (axis : Axis) (u : State G) (a b i : G.Cell) :
    BurgersLine.localSpeed (faceTraces axis u a b i).1 (faceTraces axis u a b i).2 = 0 ↔
      (faceTraces axis u a b i).1 = 0 ∧ (faceTraces axis u a b i).2 = 0 :=
  BurgersPlane.localSpeed_eq_zero_iff _ _

/-- In every direction the guarded waves agree with the division-free stencil terms. -/
theorem guarded_public_waves_eq_native {G : PeriodicGrid} (axis : Axis) (u : State G) (a b i : G.Cell) :
    BurgersLine.guardedPublicMinus (faceTraces axis u a b i).1 (faceTraces axis u a b i).2 =
      BurgersLine.fluctuationMinus .periodic (line axis u a b) i ∧
    BurgersLine.guardedPublicPlus (faceTraces axis u a b i).1 (faceTraces axis u a b i).2 =
      BurgersLine.fluctuationPlus .periodic (line axis u a b) i := by
  simpa only [faceTraces, BurgersLine.fluctuationMinus, BurgersLine.fluctuationPlus,
    BurgersLine.activeFace, true_or, if_true] using
    BurgersLine.guarded_public_waves_eq_native (faceTraces axis u a b i).1 (faceTraces axis u a b i).2

/-- The unsplit Euler step at the common scale `Δt / Δx`. -/
def euler (scale : ℝ) (u : State G) : State G := fun x y z =>
  u x y z - scale * (BurgersPlane.lineChange .periodic (line .x u y z) x +
    BurgersPlane.lineChange .periodic (line .y u x z) y +
    BurgersPlane.lineChange .periodic (line .z u x y) z)

def ssprk2 (scale : ℝ) (u : State G) : State G := fun x y z =>
  (1 / 2) * u x y z + (1 / 2) * euler scale (euler scale u) x y z

/-- Evolve through a list of supplied scales in chronological order. -/
def advance (scales : List ℝ) (u : State G) : State G :=
  scales.foldl (fun v scale => ssprk2 scale v) u

/-- The unsplit stage is the mean of three line stages at triple scale. -/
theorem euler_eq_mean {G : PeriodicGrid} (scale : ℝ) (u : State G) (x y z : G.Cell) :
    euler scale u x y z =
      (1 / 3) * BurgersLine.euler .periodic (3 * scale) (line .x u y z) x +
      (1 / 3) * BurgersLine.euler .periodic (3 * scale) (line .y u x z) y +
      (1 / 3) * BurgersLine.euler .periodic (3 * scale) (line .z u x y) z := by
  unfold euler BurgersLine.euler BurgersPlane.lineChange
  change u x y z - scale * _ =
    (1 / 3) * (u x y z - _) + (1 / 3) * (u x y z - _) + (1 / 3) * (u x y z - _)
  ring

def bounded (M : ℝ) (u : State G) : Prop := ∀ x y z, |u x y z| ≤ M

def inRange (lower upper : ℝ) (u : State G) : Prop :=
  ∀ x y z, lower ≤ u x y z ∧ u x y z ≤ upper

theorem euler_inRange {G : PeriodicGrid} {scale M lower upper : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : 3 * scale * M ≤ 1 / 3) (hu : bounded M u) (hrange : inRange lower upper u) :
    inRange lower upper (euler scale u) := by
  intro x y z
  have hscale₃ : 0 ≤ 3 * scale := mul_nonneg (by norm_num) hscale
  have hx : BurgersLine.bounded M (line .x u y z) := fun i => hu i y z
  have hy : BurgersLine.bounded M (line .y u x z) := fun i => hu x i z
  have hz : BurgersLine.bounded M (line .z u x y) := fun i => hu x y i
  obtain ⟨hxl, hxu⟩ := BurgersEvolution.euler_inRange .periodic hscale₃ hcfl hx (fun i => hrange i y z) x
  obtain ⟨hyl, hyu⟩ := BurgersEvolution.euler_inRange .periodic hscale₃ hcfl hy (fun i => hrange x i z) y
  obtain ⟨hzl, hzu⟩ := BurgersEvolution.euler_inRange .periodic hscale₃ hcfl hz (fun i => hrange x y i) z
  rw [euler_eq_mean]
  constructor <;> linarith

private theorem euler_bounded {scale M : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : 3 * scale * M ≤ 1 / 3) (hu : bounded M u) : bounded M (euler scale u) := by
  intro x y z
  exact abs_le.mpr (euler_inRange hscale hcfl hu (fun i j k => abs_le.mp (hu i j k)) x y z)

theorem ssprk2_inRange {G : PeriodicGrid} {scale M lower upper : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : 3 * scale * M ≤ 1 / 3) (hu : bounded M u) (hrange : inRange lower upper u) :
    inRange lower upper (ssprk2 scale u) := by
  have hStage := euler_inRange hscale hcfl hu hrange
  have hNext := euler_inRange hscale hcfl (euler_bounded hscale hcfl hu) hStage
  intro x y z
  unfold ssprk2
  constructor <;> linarith [(hrange x y z).1, (hrange x y z).2, (hNext x y z).1, (hNext x y z).2]

theorem advance_inRange {G : PeriodicGrid} {M lower upper : ℝ} {u : State G} (scales : List ℝ)
    (hscales : ∀ scale ∈ scales, 0 ≤ scale ∧ 3 * scale * M ≤ 1 / 3)
    (hu : bounded M u) (hrange : inRange lower upper u) : inRange lower upper (advance scales u) := by
  induction scales generalizing u with
  | nil => exact hrange
  | cons scale rest ih =>
    have h := hscales scale List.mem_cons_self
    have hRest : ∀ s ∈ rest, 0 ≤ s ∧ 3 * s * M ≤ 1 / 3 := fun s hs => hscales s (List.mem_cons_of_mem _ hs)
    have hBound : bounded M (ssprk2 scale u) := fun x y z =>
      abs_le.mpr (ssprk2_inRange h.1 h.2 hu (fun i j k => abs_le.mp (hu i j k)) x y z)
    exact ih hRest hBound (ssprk2_inRange h.1 h.2 hu hrange)

theorem advance_bounded {G : PeriodicGrid} {M : ℝ} {u : State G} (scales : List ℝ)
    (hscales : ∀ scale ∈ scales, 0 ≤ scale ∧ 3 * scale * M ≤ 1 / 3)
    (hu : bounded M u) : bounded M (advance scales u) := fun x y z =>
  abs_le.mpr (advance_inRange scales hscales hu (fun i j k => abs_le.mp (hu i j k)) x y z)

/-- Integrate the cell averages with the common cell volume `dx³`. -/
def mass (dx : ℝ) (u : State G) : ℝ := dx ^ 3 * ∑ z, ∑ y, ∑ x, u x y z

private theorem sum_line_euler (scale : ℝ) (u : G.State) :
    (∑ j, BurgersLine.euler .periodic scale u j) = ∑ j, u j := by
  simpa [BurgersEvolution.mass] using BurgersEvolution.euler_periodic_mass scale 1 (by norm_num) u

private theorem sum_euler_x (scale : ℝ) (u : State G) :
    (∑ z, ∑ y, ∑ x, BurgersLine.euler .periodic scale (line .x u y z) x) = ∑ z, ∑ y, ∑ x, u x y z := by
  simp only [sum_line_euler, line]

private theorem sum_euler_y (scale : ℝ) (u : State G) :
    (∑ z, ∑ y, ∑ x, BurgersLine.euler .periodic scale (line .y u x z) y) = ∑ z, ∑ y, ∑ x, u x y z := by
  apply Finset.sum_congr rfl
  intro z _
  rw [Finset.sum_comm]
  simp only [sum_line_euler, line]
  exact Finset.sum_comm

private theorem sum_euler_z (scale : ℝ) (u : State G) :
    (∑ z, ∑ y, ∑ x, BurgersLine.euler .periodic scale (line .z u x y) z) = ∑ z, ∑ y, ∑ x, u x y z := by
  calc
    (∑ z, ∑ y, ∑ x, BurgersLine.euler .periodic scale (line .z u x y) z) =
        ∑ y, ∑ x, ∑ z, BurgersLine.euler .periodic scale (line .z u x y) z := by
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl
      intro y _
      exact Finset.sum_comm
    _ = ∑ y, ∑ x, ∑ z, u x y z := by simp only [sum_line_euler, line]
    _ = ∑ z, ∑ y, ∑ x, u x y z := by
      rw [Finset.sum_comm (f := fun z y => ∑ x, u x y z)]
      apply Finset.sum_congr rfl
      intro y _
      exact Finset.sum_comm

theorem euler_periodic_sum {G : PeriodicGrid} (scale : ℝ) (u : State G) :
    (∑ z, ∑ y, ∑ x, euler scale u x y z) = ∑ z, ∑ y, ∑ x, u x y z := by
  simp only [euler_eq_mean, Finset.sum_add_distrib, ← Finset.mul_sum, sum_euler_x, sum_euler_y, sum_euler_z]
  ring

theorem ssprk2_periodic_sum {G : PeriodicGrid} (scale : ℝ) (u : State G) :
    (∑ z, ∑ y, ∑ x, ssprk2 scale u x y z) = ∑ z, ∑ y, ∑ x, u x y z := by
  simp only [ssprk2, Finset.sum_add_distrib, ← Finset.mul_sum, euler_periodic_sum]
  ring

theorem advance_periodic_mass {G : PeriodicGrid} (dx : ℝ) (scales : List ℝ) (u : State G) :
    mass dx (advance scales u) = mass dx u := by
  induction scales generalizing u with
  | nil => rfl
  | cons scale rest ih =>
    change mass dx (advance rest (ssprk2 scale u)) = mass dx u
    rw [ih]
    simp only [mass, ssprk2_periodic_sum]

/-- Extend a line to a cube with no variation in either transverse direction. -/
def lift (axis : Axis) (u : G.State) : State G := fun x y z =>
  match axis with
  | .x => u x
  | .y => u y
  | .z => u z

private theorem constant_lineChange (q : ℝ) (i : G.Cell) :
    BurgersPlane.lineChange .periodic (fun _ : G.Cell => q) i = 0 := by
  simp [BurgersPlane.lineChange, BurgersLine.fluctuationPlus, BurgersLine.fluctuationMinus, BurgersLine.volume,
    BurgersLine.rightTrace, BurgersLine.leftTrace, BurgersLine.slope, BurgersLine.difference, BurgersLine.nativeMinmod,
    BurgersLine.nativePlus, BurgersLine.nativeMinus]

theorem euler_reduce {G : PeriodicGrid} (axis : Axis) (scale : ℝ) (u : G.State) :
    euler scale (lift axis u) = lift axis (BurgersLine.euler .periodic scale u) := by
  funext x y z
  cases axis <;> simp only [euler, lift, line, constant_lineChange, add_zero, zero_add] <;> rfl

theorem ssprk2_reduce {G : PeriodicGrid} (axis : Axis) (scale : ℝ) (u : G.State) :
    ssprk2 scale (lift axis u) = lift axis (BurgersLine.ssprk2 .periodic scale u) := by
  unfold ssprk2
  rw [euler_reduce, euler_reduce]
  cases axis <;> rfl

theorem advance_reduce {G : PeriodicGrid} (axis : Axis) (scales : List ℝ) (u : G.State) :
    advance scales (lift axis u) = lift axis (scales.foldl (fun v scale => BurgersLine.ssprk2 .periodic scale v) u) := by
  induction scales generalizing u with
  | nil => rfl
  | cons scale rest ih =>
    change advance rest (ssprk2 scale (lift axis u)) = _
    rw [ssprk2_reduce, ih]
    rfl

end
end CourantKernel.BurgersCube
