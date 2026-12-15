import CourantKernel.BurgersEvolution

/-!
# Unsplit finite-volume Burgers update on a square grid

The directional changes use the same Euler stage input. Each direction
uses the line reconstruction and its own boundary condition.
-/
namespace CourantKernel.BurgersPlane

open BurgersLine (Boundary)
open scoped BigOperators

noncomputable section

/-- Cell averages indexed by `x` and then `y`. -/
abbrev State (G : PeriodicGrid) := G.Cell → G.Cell → ℝ

variable {G : PeriodicGrid}

/-- The line in the x direction at a fixed y coordinate. -/
def row (u : State G) (y : G.Cell) : G.State := fun x => u x y

/-- The line in the y direction at a fixed x coordinate. -/
def column (u : State G) (x : G.Cell) : G.State := u x

/-- Incoming signed fluctuations and the flux change within the cell. -/
def lineChange (boundary : Boundary) (u : G.State) (i : G.Cell) : ℝ :=
  (BurgersLine.fluctuationPlus boundary u (i - 1) + BurgersLine.fluctuationMinus boundary u i) +
    BurgersLine.volume boundary u i

/-- Unsplit Euler stage at the square-grid scale `Δt / Δx`. -/
def euler (boundaryX boundaryY : Boundary) (scale : ℝ) (u : State G) : State G :=
  fun x y => u x y - scale * (lineChange boundaryX (row u y) x + lineChange boundaryY (column u x) y)

/-- Two unsplit Euler stages with the SSPRK2 half blend. -/
def ssprk2 (boundaryX boundaryY : Boundary) (scale : ℝ) (u : State G) : State G :=
  fun x y => (1 / 2) * u x y + (1 / 2) * euler boundaryX boundaryY scale (euler boundaryX boundaryY scale u) x y

/-- Repeated SSPRK2 steps at fixed scale. -/
def iterate (boundaryX boundaryY : Boundary) (scale : ℝ) (steps : ℕ) (u : State G) : State G :=
  match steps with
  | 0 => u
  | k + 1 => ssprk2 boundaryX boundaryY scale (iterate boundaryX boundaryY scale k u)

/-- The square-grid stage is the mean of two independent line stages at twice the scale. -/
theorem euler_eq_mean (boundaryX boundaryY : Boundary) (scale : ℝ) (u : State G) (x y : G.Cell) :
    euler boundaryX boundaryY scale u x y =
      (1 / 2) * BurgersLine.euler boundaryX (2 * scale) (row u y) x +
      (1 / 2) * BurgersLine.euler boundaryY (2 * scale) (column u x) y := by
  unfold euler BurgersLine.euler lineChange
  change u x y - scale * _ = (1 / 2) * (u x y - _) + (1 / 2) * (u x y - _)
  ring

/-- The local LF denominator vanishes exactly on the pair of zero traces. -/
theorem localSpeed_eq_zero_iff (left right : ℝ) :
    BurgersLine.localSpeed left right = 0 ↔ left = 0 ∧ right = 0 := by
  unfold BurgersLine.localSpeed
  constructor
  · intro h
    have hl : |left| ≤ 0 := h ▸ le_max_left |left| |right|
    have hr : |right| ≤ 0 := h ▸ le_max_right |left| |right|
    exact ⟨abs_nonpos_iff.mp hl, abs_nonpos_iff.mp hr⟩
  · rintro ⟨rfl, rfl⟩
    simp

/-- A bound on the absolute value of every planar cell average. -/
def bounded (M : ℝ) (u : State G) : Prop := ∀ x y, |u x y| ≤ M

/-- Every cell average belongs to the closed interval `[lower, upper]`. -/
def inRange (lower upper : ℝ) (u : State G) : Prop :=
  ∀ x y, lower ≤ u x y ∧ u x y ≤ upper

/-- The Euler stage preserves any initial interval under the doubled line CFL bound. -/
theorem euler_inRange (boundaryX boundaryY : Boundary) {scale M lower upper : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : 2 * scale * M ≤ 1 / 3) (hu : bounded M u) (hrange : inRange lower upper u) :
    inRange lower upper (euler boundaryX boundaryY scale u) := by
  intro x y
  have hscale₂ : 0 ≤ 2 * scale := mul_nonneg (by norm_num) hscale
  have hRow : BurgersLine.bounded M (row u y) := fun i => hu i y
  have hCol : BurgersLine.bounded M (column u x) := fun i => hu x i
  obtain ⟨hxl, hxu⟩ := BurgersEvolution.euler_inRange boundaryX hscale₂ hcfl hRow (fun i => hrange i y) x
  obtain ⟨hyl, hyu⟩ := BurgersEvolution.euler_inRange boundaryY hscale₂ hcfl hCol (fun i => hrange x i) y
  rw [euler_eq_mean]
  constructor <;> linarith

theorem euler_bounded (boundaryX boundaryY : Boundary) {scale M : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : 2 * scale * M ≤ 1 / 3) (hu : bounded M u) :
    bounded M (euler boundaryX boundaryY scale u) := by
  intro x y
  exact abs_le.mpr (euler_inRange boundaryX boundaryY hscale hcfl hu (fun i j => abs_le.mp (hu i j)) x y)

/-- The first stage retains the speed bound used for the second stage. -/
theorem ssprk2_inRange (boundaryX boundaryY : Boundary) {scale M lower upper : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : 2 * scale * M ≤ 1 / 3) (hu : bounded M u) (hrange : inRange lower upper u) :
    inRange lower upper (ssprk2 boundaryX boundaryY scale u) := by
  have hStage := euler_inRange boundaryX boundaryY hscale hcfl hu hrange
  have hNext := euler_inRange boundaryX boundaryY hscale hcfl (euler_bounded boundaryX boundaryY hscale hcfl hu) hStage
  intro x y
  unfold ssprk2
  constructor <;> linarith [(hrange x y).1, (hrange x y).2, (hNext x y).1, (hNext x y).2]

theorem ssprk2_bounded (boundaryX boundaryY : Boundary) {scale M : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : 2 * scale * M ≤ 1 / 3) (hu : bounded M u) :
    bounded M (ssprk2 boundaryX boundaryY scale u) := by
  intro x y
  exact abs_le.mpr (ssprk2_inRange boundaryX boundaryY hscale hcfl hu (fun i j => abs_le.mp (hu i j)) x y)

theorem iterate_bounded (boundaryX boundaryY : Boundary) {scale M : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : 2 * scale * M ≤ 1 / 3) (hu : bounded M u) (steps : ℕ) :
    bounded M (iterate boundaryX boundaryY scale steps u) := by
  induction steps with
  | zero => exact hu
  | succ k ih => exact ssprk2_bounded boundaryX boundaryY hscale hcfl ih

theorem iterate_inRange (boundaryX boundaryY : Boundary) {scale M lower upper : ℝ} {u : State G}
    (hscale : 0 ≤ scale) (hcfl : 2 * scale * M ≤ 1 / 3) (hu : bounded M u)
    (hrange : inRange lower upper u) (steps : ℕ) : inRange lower upper (iterate boundaryX boundaryY scale steps u) := by
  induction steps with
  | zero => exact hrange
  | succ k ih =>
    exact ssprk2_inRange boundaryX boundaryY hscale hcfl (iterate_bounded boundaryX boundaryY hscale hcfl hu k) ih

/-- The integral of the cell averages using the common cell area `dx²`. -/
def mass (dx : ℝ) (u : State G) : ℝ :=
  dx ^ 2 * ∑ y, ∑ x, u x y

/-- The sum of the physical inflow minus outflow across all open rows and columns. -/
def netTransfer (boundaryX boundaryY : Boundary) (u : State G) : ℝ :=
  (∑ y, BurgersLine.transfer boundaryX (row u y)) + (∑ x, BurgersLine.transfer boundaryY (column u x))

private theorem sum_line_euler (boundary : Boundary) (scale : ℝ) (u : G.State) :
    (∑ j, BurgersLine.euler boundary scale u j) = (∑ j, u j) + scale * BurgersLine.transfer boundary u := by
  simpa [BurgersEvolution.mass] using BurgersEvolution.euler_mass_balance boundary scale 1 (by norm_num) u

private theorem sum_euler_rows (boundary : Boundary) (scale : ℝ) (u : State G) :
    (∑ y, ∑ x, BurgersLine.euler boundary scale (row u y) x) =
      (∑ y, ∑ x, u x y) + scale * ∑ y, BurgersLine.transfer boundary (row u y) := by
  simp only [sum_line_euler, row, Finset.sum_add_distrib, ← Finset.mul_sum]

private theorem sum_euler_columns (boundary : Boundary) (scale : ℝ) (u : State G) :
    (∑ y, ∑ x, BurgersLine.euler boundary scale (column u x) y) =
      (∑ y, ∑ x, u x y) + scale * ∑ x, BurgersLine.transfer boundary (column u x) := by
  rw [Finset.sum_comm]
  simp only [sum_line_euler, column, Finset.sum_add_distrib, ← Finset.mul_sum]
  rw [Finset.sum_comm (f := u)]

/-- The Euler mass balance weights net endpoint flux by face width and time. -/
theorem euler_mass_balance (boundaryX boundaryY : Boundary) (dt dx : ℝ) (hdx : 0 < dx) (u : State G) :
    mass dx (euler boundaryX boundaryY (dt / dx) u) = mass dx u + dx * dt * netTransfer boundaryX boundaryY u := by
  unfold mass netTransfer
  simp only [euler_eq_mean, Finset.sum_add_distrib, ← Finset.mul_sum, sum_euler_rows, sum_euler_columns]
  field_simp [ne_of_gt hdx]
  ring

/-- Time-integrated net endpoint flux with equal SSPRK2 stage weights. -/
def transferIncrement (boundaryX boundaryY : Boundary) (dt dx : ℝ) (u : State G) : ℝ :=
  (dx * dt / 2) * (netTransfer boundaryX boundaryY u +
    netTransfer boundaryX boundaryY (euler boundaryX boundaryY (dt / dx) u))

theorem ssprk2_mass_balance (boundaryX boundaryY : Boundary) (dt dx : ℝ) (hdx : 0 < dx) (u : State G) :
    mass dx (ssprk2 boundaryX boundaryY (dt / dx) u) = mass dx u + transferIncrement boundaryX boundaryY dt dx u := by
  have hblend (v w : State G) : mass dx (fun x y => (1 / 2) * v x y + (1 / 2) * w x y) =
      (1 / 2) * mass dx v + (1 / 2) * mass dx w := by
    simp only [mass, Finset.sum_add_distrib, ← Finset.mul_sum]
    ring
  unfold ssprk2
  rw [hblend, euler_mass_balance boundaryX boundaryY dt dx hdx, euler_mass_balance boundaryX boundaryY dt dx hdx]
  unfold transferIncrement
  ring

theorem iterate_mass_balance (boundaryX boundaryY : Boundary) (dt dx : ℝ) (hdx : 0 < dx) (u : State G) (steps : ℕ) :
    mass dx (iterate boundaryX boundaryY (dt / dx) steps u) = mass dx u +
      ∑ k ∈ Finset.range steps,
        transferIncrement boundaryX boundaryY dt dx (iterate boundaryX boundaryY (dt / dx) k u) := by
  induction steps with
  | zero => simp [iterate]
  | succ k ih =>
    rw [iterate, ssprk2_mass_balance boundaryX boundaryY dt dx hdx, ih, Finset.sum_range_succ, add_assoc]

theorem euler_periodic_sum (scale : ℝ) (u : State G) :
    (∑ y, ∑ x, euler .periodic .periodic scale u x y) = ∑ y, ∑ x, u x y := by
  simpa [mass, netTransfer, BurgersLine.transfer] using euler_mass_balance .periodic .periodic scale 1 (by norm_num) u

theorem ssprk2_periodic_sum (scale : ℝ) (u : State G) :
    (∑ y, ∑ x, ssprk2 .periodic .periodic scale u x y) = ∑ y, ∑ x, u x y := by
  simpa [mass, transferIncrement, netTransfer, BurgersLine.transfer] using
    ssprk2_mass_balance .periodic .periodic scale 1 (by norm_num) u

theorem iterate_periodic_sum (scale : ℝ) (steps : ℕ) (u : State G) :
    (∑ y, ∑ x, iterate .periodic .periodic scale steps u x y) = ∑ y, ∑ x, u x y := by
  simpa [mass, transferIncrement, netTransfer, BurgersLine.transfer] using
    iterate_mass_balance .periodic .periodic scale 1 (by norm_num) u steps

/-- Extend a line that varies in x to the full square grid. -/
def liftX (u : G.State) : State G := fun x _ => u x

/-- Extend a line that varies in y to the full square grid. -/
def liftY (u : G.State) : State G := fun _ y => u y

private theorem lineChange_const (boundary : Boundary) (q : ℝ) (i : G.Cell) :
    lineChange boundary (fun _ : G.Cell => q) i = 0 := by
  classical
  simp [lineChange, BurgersLine.fluctuationPlus, BurgersLine.fluctuationMinus, BurgersLine.volume,
    BurgersLine.rightTrace, BurgersLine.leftTrace, BurgersLine.slope, BurgersLine.difference, BurgersLine.nativeMinmod,
    BurgersLine.nativePlus, BurgersLine.nativeMinus]

theorem euler_reduce_x (boundaryX boundaryY : Boundary) (scale : ℝ) (u : G.State) :
    euler boundaryX boundaryY scale (liftX u) = liftX (BurgersLine.euler boundaryX scale u) := by
  funext x y
  change u x - scale * (lineChange boundaryX u x + lineChange boundaryY (fun _ => u x) y) =
    BurgersLine.euler boundaryX scale u x
  rw [lineChange_const, add_zero]
  rfl

theorem euler_reduce_y (boundaryX boundaryY : Boundary) (scale : ℝ) (u : G.State) :
    euler boundaryX boundaryY scale (liftY u) = liftY (BurgersLine.euler boundaryY scale u) := by
  funext x y
  change u y - scale * (lineChange boundaryX (fun _ => u y) x + lineChange boundaryY u y) =
    BurgersLine.euler boundaryY scale u y
  rw [lineChange_const, zero_add]
  rfl

theorem ssprk2_reduce_x (boundaryX boundaryY : Boundary) (scale : ℝ) (u : G.State) :
    ssprk2 boundaryX boundaryY scale (liftX u) = liftX (BurgersLine.ssprk2 boundaryX scale u) := by
  unfold ssprk2
  rw [euler_reduce_x, euler_reduce_x]
  rfl

theorem ssprk2_reduce_y (boundaryX boundaryY : Boundary) (scale : ℝ) (u : G.State) :
    ssprk2 boundaryX boundaryY scale (liftY u) = liftY (BurgersLine.ssprk2 boundaryY scale u) := by
  unfold ssprk2
  rw [euler_reduce_y, euler_reduce_y]
  rfl

theorem iterate_reduce_x (boundaryX boundaryY : Boundary) (scale : ℝ) (steps : ℕ) (u : G.State) :
    iterate boundaryX boundaryY scale steps (liftX u) = liftX (BurgersEvolution.iterate boundaryX scale steps u) := by
  induction steps with
  | zero => rfl
  | succ k ih => rw [iterate, ih, ssprk2_reduce_x, BurgersEvolution.iterate]

theorem iterate_reduce_y (boundaryX boundaryY : Boundary) (scale : ℝ) (steps : ℕ) (u : G.State) :
    iterate boundaryX boundaryY scale steps (liftY u) = liftY (BurgersEvolution.iterate boundaryY scale steps u) := by
  induction steps with
  | zero => rfl
  | succ k ih => rw [iterate, ih, ssprk2_reduce_y, BurgersEvolution.iterate]

end
end CourantKernel.BurgersPlane
