import CourantKernel.Minmod

/-!
# Local identities for the Burgers finite-volume line

Periodic indices also represent an open line, by cutting the face after
the last cell. Reconstruct with the copied endpoint value across that cut.
The Euler formula uses the two signed LF fluctuations and the within-cell
flux change.
-/

namespace CourantKernel.BurgersLine

noncomputable section

open scoped Classical

inductive Boundary where
  | periodic
  | openEnds
  deriving DecidableEq

/-- Cells are periodic indices. Only the open line's last face is cut. -/
def activeFace {G : PeriodicGrid} (boundary : Boundary) (j : G.Cell) : Prop :=
  boundary = .periodic ∨ j ≠ -1

def difference {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) : ℝ :=
  if activeFace boundary j then u (j + 1) - u j else 0

def nativeMinmod (a b : ℝ) : ℝ :=
  let lo := min a b
  let hi := max a b
  (if 0 < lo then lo else 0) + (if hi < 0 then hi else 0)

def slope {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) : ℝ :=
  nativeMinmod (difference boundary u (j - 1)) (difference boundary u j)

def leftTrace {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) : ℝ :=
  u j - (1 / 2) * slope boundary u j

def rightTrace {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) : ℝ :=
  u j + (1 / 2) * slope boundary u j

def physicalFlux (q : ℝ) : ℝ :=
  (1 / 2) * q * q

def localSpeed (left right : ℝ) : ℝ :=
  max |left| |right|

def nativeMinus (left right : ℝ) : ℝ :=
  (1 / 2) * ((physicalFlux right - physicalFlux left) - localSpeed left right * (right - left))

def nativePlus (left right : ℝ) : ℝ :=
  (1 / 2) * ((physicalFlux right - physicalFlux left) + localSpeed left right * (right - left))

def guardedPublicMinus (left right : ℝ) : ℝ :=
  let α := localSpeed left right
  if α = 0 then 0 else (-α) * ((right - left - (physicalFlux right - physicalFlux left) / α) / 2)

def guardedPublicPlus (left right : ℝ) : ℝ :=
  let α := localSpeed left right
  if α = 0 then 0 else α * ((right - left + (physicalFlux right - physicalFlux left) / α) / 2)

def speed {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) : ℝ :=
  localSpeed (rightTrace boundary u j) (leftTrace boundary u (j + 1))

def secant {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) : ℝ :=
  (rightTrace boundary u j + leftTrace boundary u (j + 1)) / 2

def fluctuationMinus {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) : ℝ :=
  if activeFace boundary j then
    nativeMinus (rightTrace boundary u j) (leftTrace boundary u (j + 1))
  else 0

def fluctuationPlus {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) : ℝ :=
  if activeFace boundary j then
    nativePlus (rightTrace boundary u j) (leftTrace boundary u (j + 1))
  else 0

def volume {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) : ℝ :=
  physicalFlux (rightTrace boundary u j) - physicalFlux (leftTrace boundary u j)

def euler {G : PeriodicGrid} (boundary : Boundary) (scale : ℝ) : GridOperator G :=
  fun u j => u j - scale *
    ((fluctuationPlus boundary u (j - 1) + fluctuationMinus boundary u j) + volume boundary u j)

def ssprk2 {G : PeriodicGrid} (boundary : Boundary) (scale : ℝ) : GridOperator G :=
  fun u j => (1 / 2) * u j + (1 / 2) * euler boundary scale (euler boundary scale u) j

def numericalFlux {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) : ℝ :=
  physicalFlux (rightTrace boundary u j) + fluctuationMinus boundary u j

/-- Net physical influx through the two copied endpoint states. -/
def transfer {G : PeriodicGrid} (boundary : Boundary) (u : G.State) : ℝ :=
  match boundary with
  | .periodic => 0
  | .openEnds => physicalFlux (u 0) - physicalFlux (u (-1))

def bounded {G : PeriodicGrid} (M : ℝ) (u : G.State) : Prop :=
  ∀ j, |u j| ≤ M

private def ratio (s d : ℝ) : ℝ :=
  if d = 0 then 0 else s / d

def leftRatio {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) : ℝ :=
  ratio (slope boundary u j) (difference boundary u j)

def rightRatio {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) : ℝ :=
  ratio (slope boundary u (j + 1)) (difference boundary u j)

def jumpFactor {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) : ℝ :=
  1 - (leftRatio boundary u j + rightRatio boundary u j) / 2

private def negativeWaveCoefficient {G : PeriodicGrid} (boundary : Boundary) (u : G.State)
    (j : G.Cell) : ℝ :=
  (speed boundary u j - secant boundary u j) * jumpFactor boundary u j / 2

private def positiveWaveCoefficient {G : PeriodicGrid} (boundary : Boundary) (u : G.State)
    (j : G.Cell) : ℝ :=
  (speed boundary u j + secant boundary u j) * jumpFactor boundary u j / 2

/-- The coefficient multiplying the difference to the next cell in the stage. -/
def negativeCoefficient {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) : ℝ :=
  if activeFace boundary j then
    negativeWaveCoefficient boundary u j + max (-u j) 0 * leftRatio boundary u j
  else 0

/-- The coefficient multiplying the difference from the previous cell in
the next cell's stage. -/
def positiveCoefficient {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) : ℝ :=
  if activeFace boundary j then
    positiveWaveCoefficient boundary u j + max (u (j + 1)) 0 * rightRatio boundary u j
  else 0

theorem difference_eq_zero_at_cut {G : PeriodicGrid} (boundary : Boundary) (u : G.State)
    (j : G.Cell) (hj : ¬activeFace boundary j) : difference boundary u j = 0 := by
  simp [difference, hj]

theorem coefficients_eq_zero_at_cut {G : PeriodicGrid} (boundary : Boundary) (u : G.State)
    (j : G.Cell) (hj : ¬activeFace boundary j) :
    negativeCoefficient boundary u j = 0 ∧ positiveCoefficient boundary u j = 0 := by
  simp [negativeCoefficient, positiveCoefficient, hj]

/-- The public LF formulas with a zero-speed guard give the two native waves over the reals. -/
theorem guarded_public_waves_eq_native (left right : ℝ) :
    guardedPublicMinus left right = nativeMinus left right ∧
    guardedPublicPlus left right = nativePlus left right := by
  by_cases h : localSpeed left right = 0
  · have hl : |left| ≤ 0 := (le_max_left |left| |right|).trans_eq h
    have hr : |right| ≤ 0 := (le_max_right |left| |right|).trans_eq h
    have hl0 := abs_eq_zero.mp (le_antisymm hl (abs_nonneg _))
    have hr0 := abs_eq_zero.mp (le_antisymm hr (abs_nonneg _))
    simp [hl0, hr0, guardedPublicMinus, guardedPublicPlus, nativeMinus, nativePlus, physicalFlux, localSpeed]
  · simp only [guardedPublicMinus, guardedPublicPlus, nativeMinus, nativePlus, if_neg h]
    constructor <;> field_simp <;> ring

theorem nativeMinmod_eq_source (a b : ℝ) : nativeMinmod a b = Minmod.sourceMinmod a b := by
  change (if 0 < min a b then min a b else 0) + (if max a b < 0 then max a b else 0) =
    max 0 (min a b) + min 0 (max a b)
  have hlo : (if 0 < min a b then min a b else 0) = max 0 (min a b) := by
    by_cases h : 0 < min a b
    · simp [h, max_eq_right h.le]
    · simp [h, max_eq_left (le_of_not_gt h)]
  have hhi : (if max a b < 0 then max a b else 0) = min 0 (max a b) := by
    by_cases h : max a b < 0
    · simp [h, min_eq_right h.le]
    · simp [h, min_eq_left (le_of_not_gt h)]
  rw [hlo, hhi]

private theorem slope_between_forward {G : PeriodicGrid} (boundary : Boundary) (u : G.State)
    (j : G.Cell) :
    min 0 (difference boundary u j) ≤ slope boundary u j ∧
      slope boundary u j ≤ max 0 (difference boundary u j) := by
  simp only [slope, nativeMinmod_eq_source]
  exact Minmod.sourceMinmod_between_zero_right _ _

private theorem slope_between_backward {G : PeriodicGrid} (boundary : Boundary) (u : G.State)
    (j : G.Cell) :
    min 0 (difference boundary u (j - 1)) ≤ slope boundary u j ∧
      slope boundary u j ≤ max 0 (difference boundary u (j - 1)) := by
  simp only [slope, nativeMinmod_eq_source]
  exact Minmod.sourceMinmod_between_zero_left _ _

private theorem slope_between_next {G : PeriodicGrid} (boundary : Boundary) (u : G.State)
    (j : G.Cell) :
    min 0 (difference boundary u j) ≤ slope boundary u (j + 1) ∧
      slope boundary u (j + 1) ≤ max 0 (difference boundary u j) := by
  simpa only [add_sub_cancel_right] using slope_between_backward boundary u (j + 1)

private theorem slope_zero_of_zero {s d : ℝ} (h₀ : min 0 d ≤ s) (h₁ : s ≤ max 0 d) (hd : d = 0) :
    s = 0 := by
  subst d
  simp only [min_self, max_self] at h₀ h₁
  exact le_antisymm h₁ h₀

private theorem ratio_mul {s d : ℝ} (h₀ : min 0 d ≤ s) (h₁ : s ≤ max 0 d) :
    ratio s d * d = s := by
  by_cases hd : d = 0
  · simp [ratio, hd, slope_zero_of_zero h₀ h₁ hd]
  · simp [ratio, hd]

private theorem ratio_bounds {s d : ℝ} (h₀ : min 0 d ≤ s) (h₁ : s ≤ max 0 d) :
    0 ≤ ratio s d ∧ ratio s d ≤ 1 := by
  by_cases hd : d = 0
  · norm_num [ratio, hd]
  rw [ratio, if_neg hd]
  rcases lt_or_gt_of_ne hd with hn | hp
  · have hs : s ≤ 0 := by simpa only [max_eq_left hn.le] using h₁
    have hds : d ≤ s := by simpa only [min_eq_right hn.le] using h₀
    constructor
    · apply (le_div_iff_of_neg hn).2
      simpa using hs
    · apply (div_le_iff_of_neg hn).2
      simpa using hds
  · have hs : 0 ≤ s := by simpa only [min_eq_left hp.le] using h₀
    have hsd : s ≤ d := by simpa only [max_eq_right hp.le] using h₁
    exact ⟨div_nonneg hs hp.le, (div_le_iff₀ hp).2 (by simpa using hsd)⟩

theorem leftRatio_mul_difference {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) :
    leftRatio boundary u j * difference boundary u j = slope boundary u j :=
  ratio_mul (slope_between_forward boundary u j).1 (slope_between_forward boundary u j).2

theorem rightRatio_mul_difference {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) :
    rightRatio boundary u j * difference boundary u j = slope boundary u (j + 1) :=
  ratio_mul (slope_between_next boundary u j).1 (slope_between_next boundary u j).2

theorem face_ratio_bounds {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) :
    (0 ≤ leftRatio boundary u j ∧ leftRatio boundary u j ≤ 1) ∧
      (0 ≤ rightRatio boundary u j ∧ rightRatio boundary u j ≤ 1) :=
  ⟨ratio_bounds (slope_between_forward boundary u j).1 (slope_between_forward boundary u j).2,
    ratio_bounds (slope_between_next boundary u j).1 (slope_between_next boundary u j).2⟩

private theorem jumpFactor_bounds {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) :
    0 ≤ jumpFactor boundary u j ∧ jumpFactor boundary u j ≤ 1 := by
  rcases face_ratio_bounds boundary u j with ⟨⟨ha₀, ha₁⟩, ⟨hb₀, hb₁⟩⟩
  unfold jumpFactor
  constructor <;> linarith

theorem reconstructed_jump {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell)
    (hj : activeFace boundary j) :
    leftTrace boundary u (j + 1) - rightTrace boundary u j =
      jumpFactor boundary u j * difference boundary u j := by
  unfold leftTrace rightTrace
  rw [← leftRatio_mul_difference boundary u j, ← rightRatio_mul_difference boundary u j]
  simp only [jumpFactor, difference, if_pos hj]
  ring

/-- The physical flux change within a cell couples its average and slope. -/
theorem volume_eq_cell_times_slope {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) :
    volume boundary u j = u j * slope boundary u j := by
  simp only [volume, physicalFlux, rightTrace, leftTrace]
  ring

private theorem cut_slopes_zero {G : PeriodicGrid} (boundary : Boundary) (u : G.State)
    (j : G.Cell) (hj : ¬activeFace boundary j) :
    slope boundary u j = 0 ∧ slope boundary u (j + 1) = 0 := by
  have hd := difference_eq_zero_at_cut boundary u j hj
  have ha := slope_between_forward boundary u j
  have hb := slope_between_next boundary u j
  exact ⟨slope_zero_of_zero ha.1 ha.2 hd, slope_zero_of_zero hb.1 hb.2 hd⟩

/-- The open reconstruction has copied endpoint traces. -/
theorem open_endpoint_slopes {G : PeriodicGrid} (u : G.State) :
    slope .openEnds u 0 = 0 ∧ slope .openEnds u (-1) = 0 := by
  have h := cut_slopes_zero .openEnds u (-1) (by simp [activeFace])
  exact ⟨by simpa only [neg_add_cancel] using h.2, h.1⟩

private theorem physicalFlux_difference (l r : ℝ) :
    physicalFlux r - physicalFlux l = (l + r) / 2 * (r - l) := by
  unfold physicalFlux
  ring

private theorem negativeCoefficient_mul {G : PeriodicGrid} (boundary : Boundary) (u : G.State)
    (j : G.Cell) :
    negativeCoefficient boundary u j * difference boundary u j =
      -fluctuationMinus boundary u j + max (-u j) 0 * slope boundary u j := by
  by_cases hj : activeFace boundary j
  · simp only [negativeCoefficient, fluctuationMinus, if_pos hj, nativeMinus]
    rw [physicalFlux_difference, reconstructed_jump boundary u j hj, ← leftRatio_mul_difference boundary u j]
    unfold negativeWaveCoefficient secant speed
    ring
  · simp [negativeCoefficient, fluctuationMinus, hj, (cut_slopes_zero boundary u j hj).1]

private theorem positiveCoefficient_mul {G : PeriodicGrid} (boundary : Boundary) (u : G.State)
    (j : G.Cell) :
    positiveCoefficient boundary u j * difference boundary u j =
      fluctuationPlus boundary u j + max (u (j + 1)) 0 * slope boundary u (j + 1) := by
  by_cases hj : activeFace boundary j
  · simp only [positiveCoefficient, fluctuationPlus, if_pos hj, nativePlus]
    rw [physicalFlux_difference, reconstructed_jump boundary u j hj, ← rightRatio_mul_difference boundary u j]
    unfold positiveWaveCoefficient secant speed
    ring
  · simp [positiveCoefficient, fluctuationPlus, hj, (cut_slopes_zero boundary u j hj).2]

private theorem positive_parts_difference (x : ℝ) : max (-x) 0 - max x 0 = -x := by
  rcases le_total 0 x with hx | hx
  · rw [max_eq_right (neg_nonpos.mpr hx), max_eq_left hx, zero_sub]
  · rw [max_eq_left (neg_nonneg.mpr hx), max_eq_right hx, sub_zero]

/-- The physical stage realizes the two incremental coefficients, including
the contribution of the volume change. -/
theorem euler_eq_incremental {G : PeriodicGrid} (boundary : Boundary) (scale : ℝ)
    (u : G.State) (j : G.Cell) :
    euler boundary scale u j = u j + scale *
      (negativeCoefficient boundary u j * difference boundary u j -
        positiveCoefficient boundary u (j - 1) * difference boundary u (j - 1)) := by
  rw [euler, volume_eq_cell_times_slope, negativeCoefficient_mul, positiveCoefficient_mul, sub_add_cancel]
  calc
    _ = u j + scale * (-fluctuationMinus boundary u j - fluctuationPlus boundary u (j - 1) +
         (max (-u j) 0 - max (u j) 0) * slope boundary u j) := by
      rw [positive_parts_difference]
      ring
    _ = _ := by ring

private theorem face_flux_balance {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) :
    fluctuationPlus boundary u j + fluctuationMinus boundary u j =
      physicalFlux (leftTrace boundary u (j + 1)) - physicalFlux (rightTrace boundary u j) -
        (if j = -1 then transfer boundary u else 0) := by
  cases boundary with
  | periodic =>
    simp [fluctuationPlus, fluctuationMinus, nativePlus, nativeMinus, activeFace, transfer]
    ring
  | openEnds =>
    by_cases hj : j = -1
    · subst j
      have hs := open_endpoint_slopes u
      simp [fluctuationPlus, fluctuationMinus, activeFace, transfer, leftTrace, rightTrace, hs.1, hs.2]
    · simp [fluctuationPlus, fluctuationMinus, nativePlus, nativeMinus, activeFace, hj]
      ring

/-- A conservative flux difference plus the net open influx, attached to
the first cell so the artificial cyclic face cancels in the global sum. -/
theorem euler_eq_flux_difference {G : PeriodicGrid} (boundary : Boundary) (scale : ℝ)
    (u : G.State) (j : G.Cell) :
    euler boundary scale u j = u j -
      scale * (numericalFlux boundary u j - numericalFlux boundary u (j - 1)) +
      scale * (if j = 0 then transfer boundary u else 0) := by
  have h := face_flux_balance boundary u (j - 1)
  have hcut : j - 1 = -1 ↔ j = 0 := by simp [sub_eq_add_neg]
  simp only [sub_add_cancel, hcut] at h
  simp only [euler, volume, numericalFlux]
  rw [show fluctuationPlus boundary u (j - 1) =
       physicalFlux (leftTrace boundary u j) - physicalFlux (rightTrace boundary u (j - 1)) -
       (if j = 0 then transfer boundary u else 0) - fluctuationMinus boundary u (j - 1) by linarith]
  ring

private theorem abs_convex {x y t M : ℝ} (hx : |x| ≤ M) (hy : |y| ≤ M)
    (ht : 0 ≤ t) (ht₁ : t ≤ 1) :
    |(1 - t) * x + t * y| ≤ M := by
  have hc : 0 ≤ 1 - t := sub_nonneg.mpr ht₁
  calc
    _ ≤ |(1 - t) * x| + |t * y| := abs_add_le _ _
    _ = (1 - t) * |x| + t * |y| := by rw [abs_mul, abs_mul, abs_of_nonneg hc, abs_of_nonneg ht]
    _ ≤ (1 - t) * M + t * M :=
      add_le_add (mul_le_mul_of_nonneg_left hx hc) (mul_le_mul_of_nonneg_left hy ht)
    _ = M := by ring

private theorem rightTrace_convex {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell)
    (hj : activeFace boundary j) :
    rightTrace boundary u j =
      (1 - leftRatio boundary u j / 2) * u j + (leftRatio boundary u j / 2) * u (j + 1) := by
  rw [rightTrace, ← leftRatio_mul_difference boundary u j]
  simp only [difference, if_pos hj]
  ring

private theorem next_leftTrace_convex {G : PeriodicGrid} (boundary : Boundary) (u : G.State)
    (j : G.Cell) (hj : activeFace boundary j) :
    leftTrace boundary u (j + 1) =
      (1 - rightRatio boundary u j / 2) * u (j + 1) + (rightRatio boundary u j / 2) * u j := by
  rw [leftTrace, ← rightRatio_mul_difference boundary u j]
  simp only [difference, if_pos hj]
  ring

theorem reconstructed_speed_le_bound {G : PeriodicGrid} (boundary : Boundary) {M : ℝ}
    {u : G.State} (hbound : bounded M u) (j : G.Cell) : speed boundary u j ≤ M := by
  by_cases hj : activeFace boundary j
  · rcases face_ratio_bounds boundary u j with ⟨⟨ha₀, ha₁⟩, ⟨hb₀, hb₁⟩⟩
    unfold speed localSpeed
    rw [rightTrace_convex boundary u j hj, next_leftTrace_convex boundary u j hj]
    exact max_le
      (abs_convex (hbound j) (hbound (j + 1)) (by linarith) (by linarith))
      (abs_convex (hbound (j + 1)) (hbound j) (by linarith) (by linarith))
  · rcases cut_slopes_zero boundary u j hj with ⟨ha, hb⟩
    simpa only [speed, localSpeed, leftTrace, rightTrace, ha, hb, mul_zero, sub_zero, add_zero] using
      (max_le (hbound j) (hbound (j + 1)))

theorem abs_secant_le_speed {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) :
    |secant boundary u j| ≤ speed boundary u j := by
  have hl : |rightTrace boundary u j| ≤ speed boundary u j := le_max_left _ _
  have hr : |leftTrace boundary u (j + 1)| ≤ speed boundary u j := le_max_right _ _
  rw [secant, abs_div, abs_of_nonneg (by norm_num : (0 : ℝ) ≤ 2)]
  apply (div_le_iff₀ (by norm_num : (0 : ℝ) < 2)).2
  exact (abs_add_le _ _).trans (by linarith)

private theorem wave_coefficient_bounds {G : PeriodicGrid} (boundary : Boundary) (u : G.State)
    (j : G.Cell) {M : ℝ} (hM : speed boundary u j ≤ M) :
    (0 ≤ negativeWaveCoefficient boundary u j ∧ negativeWaveCoefficient boundary u j ≤ M) ∧
      (0 ≤ positiveWaveCoefficient boundary u j ∧ positiveWaveCoefficient boundary u j ≤ M) := by
  have hz := abs_le.mp (abs_secant_le_speed boundary u j)
  have hh := jumpFactor_bounds boundary u j
  have hprod (x : ℝ) (hx : 0 ≤ x) (hxM : x ≤ 2 * M) :
      0 ≤ x * jumpFactor boundary u j / 2 ∧ x * jumpFactor boundary u j / 2 ≤ M := by
    refine ⟨div_nonneg (mul_nonneg hx hh.1) (by norm_num), ?_⟩
    apply (div_le_iff₀ (by norm_num : (0 : ℝ) < 2)).2
    have hhx := mul_le_mul_of_nonneg_left hh.2 hx
    linarith
  exact ⟨hprod _ (by linarith [hz.2]) (by linarith [hz.1]),
    hprod _ (by linarith [hz.1]) (by linarith [hz.2])⟩

theorem coefficient_nonnegative {G : PeriodicGrid} (boundary : Boundary) (u : G.State) (j : G.Cell) :
    0 ≤ negativeCoefficient boundary u j ∧ 0 ≤ positiveCoefficient boundary u j := by
  by_cases hj : activeFace boundary j
  · have hw := wave_coefficient_bounds boundary u j le_rfl
    have hr := face_ratio_bounds boundary u j
    simp only [negativeCoefficient, positiveCoefficient, if_pos hj]
    exact ⟨add_nonneg hw.1.1 (mul_nonneg (le_max_right _ _) hr.1.1),
      add_nonneg hw.2.1 (mul_nonneg (le_max_right _ _) hr.2.1)⟩
  · simp [negativeCoefficient, positiveCoefficient, hj]

/-- The sum of the two coefficients at a single face controls variation. -/
theorem face_coefficient_sum_le {G : PeriodicGrid} (boundary : Boundary) {M : ℝ}
    {u : G.State} (hbound : bounded M u) (j : G.Cell) :
    negativeCoefficient boundary u j + positiveCoefficient boundary u j ≤ 2 * M := by
  have hM : 0 ≤ M := (abs_nonneg (u j)).trans (hbound j)
  by_cases hj : activeFace boundary j
  · rcases face_ratio_bounds boundary u j with ⟨⟨ha₀, ha₁⟩, ⟨hb₀, hb₁⟩⟩
    have hwa := mul_le_mul_of_nonneg_right (reconstructed_speed_le_bound boundary hbound j)
      (jumpFactor_bounds boundary u j).1
    have hua : max (-u j) 0 ≤ M := max_le ((neg_le_abs _).trans (hbound j)) hM
    have hub : max (u (j + 1)) 0 ≤ M := max_le ((le_abs_self _).trans (hbound (j + 1))) hM
    have hva := mul_le_mul_of_nonneg_right hua ha₀
    have hvb := mul_le_mul_of_nonneg_right hub hb₀
    have hsum : M * jumpFactor boundary u j + M * leftRatio boundary u j + M * rightRatio boundary u j ≤ 2 * M := by
      have haM := mul_le_mul_of_nonneg_left ha₁ hM
      have hbM := mul_le_mul_of_nonneg_left hb₁ hM
      unfold jumpFactor
      nlinarith
    calc
      _ = speed boundary u j * jumpFactor boundary u j +
          max (-u j) 0 * leftRatio boundary u j + max (u (j + 1)) 0 * rightRatio boundary u j := by
        simp only [negativeCoefficient, positiveCoefficient, if_pos hj,
          negativeWaveCoefficient, positiveWaveCoefficient]
        ring
      _ ≤ _ := (add_le_add (add_le_add hwa hva) hvb).trans hsum
  · simp [negativeCoefficient, positiveCoefficient, hj, hM]

private theorem negativeCoefficient_le {G : PeriodicGrid} (boundary : Boundary) {M : ℝ}
    {u : G.State} (hbound : bounded M u) (j : G.Cell) :
    negativeCoefficient boundary u j ≤ M + max (-u j) 0 := by
  by_cases hj : activeFace boundary j
  · have hw := wave_coefficient_bounds boundary u j (reconstructed_speed_le_bound boundary hbound j)
    have hr := (face_ratio_bounds boundary u j).1.2
    rw [negativeCoefficient, if_pos hj]
    exact add_le_add hw.1.2 (by simpa using mul_le_mul_of_nonneg_left hr (le_max_right (-u j) 0))
  · have hM := (abs_nonneg (u j)).trans (hbound j)
    simpa only [negativeCoefficient, if_neg hj] using add_nonneg hM (le_max_right (-u j) 0)

private theorem positiveCoefficient_le {G : PeriodicGrid} (boundary : Boundary) {M : ℝ}
    {u : G.State} (hbound : bounded M u) (j : G.Cell) :
    positiveCoefficient boundary u j ≤ M + max (u (j + 1)) 0 := by
  by_cases hj : activeFace boundary j
  · have hw := wave_coefficient_bounds boundary u j (reconstructed_speed_le_bound boundary hbound j)
    have hr := (face_ratio_bounds boundary u j).2.2
    rw [positiveCoefficient, if_pos hj]
    exact add_le_add hw.2.2 (by simpa using mul_le_mul_of_nonneg_left hr (le_max_right (u (j + 1)) 0))
  · have hM := (abs_nonneg (u j)).trans (hbound j)
    simpa only [positiveCoefficient, if_neg hj] using add_nonneg hM (le_max_right (u (j + 1)) 0)

private theorem positive_parts_sum (x : ℝ) : max (-x) 0 + max x 0 = |x| := by
  rcases le_total 0 x with hx | hx
  · rw [max_eq_right (neg_nonpos.mpr hx), max_eq_left hx, zero_add, abs_of_nonneg hx]
  · rw [max_eq_left (neg_nonneg.mpr hx), max_eq_right hx, add_zero, abs_of_nonpos hx]

/-- The incoming coefficients at one cell control its convex update. -/
theorem row_coefficient_sum_le {G : PeriodicGrid} (boundary : Boundary) {M : ℝ}
    {u : G.State} (hbound : bounded M u) (j : G.Cell) :
    negativeCoefficient boundary u j + positiveCoefficient boundary u (j - 1) ≤ 3 * M := by
  have hC := negativeCoefficient_le boundary hbound j
  have hD := positiveCoefficient_le boundary hbound (j - 1)
  rw [sub_add_cancel] at hD
  linarith [positive_parts_sum (u j), hbound j]

end

end CourantKernel.BurgersLine
