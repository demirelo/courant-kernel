import CourantKernel.MHDState

/-! Real GLM MHD pressure, wave speeds and shared numerical fluxes. -/
namespace CourantKernel.MHD
noncomputable section

private def momentumSquare (q : Cell) : ℝ :=
  q .mx ^ 2 + q .my ^ 2 + q .mz ^ 2

private def magneticSquare (q : Cell) : ℝ :=
  q .bx ^ 2 + q .by' ^ 2 + q .bz ^ 2

def pressure (g : ℝ) (q : Cell) : ℝ :=
  (g - 1) * (q .energy - (momentumSquare q / q .rho / 2 + magneticSquare q / 2))

def admissible (g : ℝ) (q : Cell) : Prop :=
  0 < q .rho ∧ 0 < pressure g q

private def normalMomentum (y : Bool) : Component := if y then .my else .mx
private def normalMagnetic (y : Bool) : Component := if y then .by' else .bx
private def transverseMagnetic (y : Bool) : Component := if y then .bx else .by'

private def velocity (q : Cell) (k : Component) : ℝ := q k / q .rho

private def totalPressure (g : ℝ) (q : Cell) : ℝ := pressure g q + magneticSquare q / 2

private def velocityDotMagnetic (q : Cell) : ℝ :=
  q .bx * velocity q .mx + q .by' * velocity q .my + q .bz * velocity q .mz

def speed (g c : ℝ) (y : Bool) (q : Cell) : ℝ :=
  let a2 := g * pressure g q / q .rho
  let va2 := magneticSquare q / q .rho
  let transverse := (q (transverseMagnetic y) ^ 2 + q .bz ^ 2) / q .rho
  let discriminant := (a2 - va2) ^ 2 + 4 * a2 * transverse
  let fast := Real.sqrt ((a2 + va2 + Real.sqrt discriminant) / 2)
  max c (|velocity q (normalMomentum y)| + fast)

def flux (g c : ℝ) (y : Bool) (q : Cell) : Cell :=
  let mn := q (normalMomentum y)
  let bn := q (normalMagnetic y)
  let un := velocity q (normalMomentum y)
  let p := totalPressure g q
  fun
  | .rho => mn
  | .mx => q .mx * un - bn * q .bx + if y then 0 else p
  | .my => q .my * un - bn * q .by' + if y then p else 0
  | .mz => q .mz * un - bn * q .bz
  | .bx => if y then q .bx * un - bn * velocity q .mx else q .psi
  | .by' => if y then q .psi else q .by' * un - bn * velocity q .my
  | .bz => q .bz * un - bn * velocity q .mz
  | .energy => (q .energy + p) * un - bn * velocityDotMagnetic q
  | .psi => c ^ 2 * bn

def face (g c : ℝ) (y : Bool) (l r : Cell) : Cell :=
  fun k => (flux g c y l k + flux g c y r k -
    max (speed g c y l) (speed g c y r) * (r k - l k)) / 2

private theorem turn_apply (q : Cell) (k : Component) : turn q k = parity k * q k := rfl

private theorem momentumSquare_turn (q : Cell) : momentumSquare (turn q) = momentumSquare q := by
  simp [momentumSquare, turn_apply, parity]

private theorem magneticSquare_turn (q : Cell) : magneticSquare (turn q) = magneticSquare q := by
  simp [magneticSquare, turn_apply, parity]

theorem pressure_turn (g : ℝ) (q : Cell) : pressure g (turn q) = pressure g q := by
  simp [pressure, momentumSquare_turn, magneticSquare_turn, turn_apply, parity]

theorem admissible_turn (g : ℝ) (q : Cell) : admissible g (turn q) ↔ admissible g q := by
  simp [admissible, pressure_turn, turn_apply, parity]

private theorem velocity_turn (q : Cell) (k : Component) :
    velocity (turn q) k = parity k * velocity q k := by
  simp [velocity, turn_apply, parity, mul_div_assoc]

private theorem totalPressure_turn (g : ℝ) (q : Cell) :
    totalPressure g (turn q) = totalPressure g q := by
  simp [totalPressure, pressure_turn, magneticSquare_turn]

private theorem velocityDotMagnetic_turn (q : Cell) :
    velocityDotMagnetic (turn q) = velocityDotMagnetic q := by
  simp [velocityDotMagnetic, velocity_turn, turn_apply, parity]

theorem speed_turn (g c : ℝ) (y : Bool) (q : Cell) : speed g c y (turn q) = speed g c y q := by
  cases y <;> simp [speed, pressure_turn, magneticSquare_turn, velocity_turn,
    turn_apply, parity, normalMomentum, transverseMagnetic]

theorem flux_turn (g c : ℝ) (y : Bool) (q : Cell) (k : Component) :
    flux g c y (turn q) k = -(parity k * flux g c y q k) := by
  cases y <;> cases k <;> simp [flux, normalMomentum, normalMagnetic, velocity_turn,
    totalPressure_turn, velocityDotMagnetic_turn, turn_apply, parity] <;> ring

theorem face_turn (g c : ℝ) (y : Bool) (l r : Cell) (k : Component) :
    face g c y (turn r) (turn l) k = -(parity k * face g c y l r k) := by
  simp only [face, flux_turn, speed_turn, turn_apply]
  rw [max_comm (speed g c y r) (speed g c y l)]
  ring

/-- Exact data supplied to the fast-wave tests by one directional face state. -/
def endpoint (g : ℝ) (y : Bool) (q : Cell) : FastWave.Endpoint where
  u := velocity q (normalMomentum y)
  aSq := g * pressure g q / q .rho
  bSq := magneticSquare q / q .rho
  bNormalSq := q (normalMagnetic y) ^ 2 / q .rho

private theorem transverse_eq_alfven_sub_normal (g : ℝ) (y : Bool) (q : Cell) :
    (q (transverseMagnetic y) ^ 2 + q .bz ^ 2) / q .rho =
      (endpoint g y q).bSq - (endpoint g y q).bNormalSq := by
  simp only [endpoint, ← sub_div]
  congr 1
  cases y <;> simp only [normalMagnetic, transverseMagnetic, Bool.false_eq_true,
    if_false, if_true, magneticSquare] <;> ring

theorem endpoint_admissible (g : ℝ) (y : Bool) (q : Cell)
    (hg : 1 < g) (hq : admissible g q) : (endpoint g y q).admissible := by
  refine ⟨div_nonneg (mul_nonneg (by linarith) hq.2.le) hq.1.le,
    div_nonneg (sq_nonneg _) hq.1.le, sub_nonneg.mp ?_⟩
  rw [← transverse_eq_alfven_sub_normal]
  exact div_nonneg (add_nonneg (sq_nonneg _) (sq_nonneg _)) hq.1.le

/-- The transverse sum-of-squares formula has the same real root as the endpoint test. -/
theorem speed_eq_max_endpoint (g c : ℝ) (y : Bool) (q : Cell) :
    speed g c y q = max (endpoint g y q).speed c := by
  let e := endpoint g y q
  have hd : (e.aSq - e.bSq) ^ 2 +
      4 * e.aSq * ((q (transverseMagnetic y) ^ 2 + q .bz ^ 2) / q .rho) =
        FastWave.discriminant e.aSq e.bSq e.bNormalSq := by
    rw [transverse_eq_alfven_sub_normal g y q, FastWave.discriminant]
    change _ + 4 * e.aSq * (e.bSq - e.bNormalSq) = _
    ring
  change max c (|e.u| + Real.sqrt ((e.aSq + e.bSq +
    Real.sqrt ((e.aSq - e.bSq) ^ 2 + 4 * e.aSq *
      ((q (transverseMagnetic y) ^ 2 + q .bz ^ 2) / q .rho))) / 2)) = max e.speed c
  rw [hd, max_comm]
  rfl

/-- The certificate bounds the shared speed for the two supplied face states.
The hypotheses refer to those states, including when they are reconstructed traces. -/
theorem faceSpeed_le_iff (g c : ℝ) (y : Bool) (l r : Cell) (s : ℝ)
    (hg : 1 < g) (hl : admissible g l) (hr : admissible g r) :
    max (speed g c y l) (speed g c y r) ≤ s ↔
      0 ≤ s ∧ (endpoint g y l).tests s ∧ (endpoint g y r).tests s ∧ c ≤ s := by
  rw [max_le_iff, speed_eq_max_endpoint, speed_eq_max_endpoint,
    FastWave.cleanedEndpointSpeed_le_iff (endpoint_admissible g y l hg hl),
    FastWave.cleanedEndpointSpeed_le_iff (endpoint_admissible g y r hg hr)]
  tauto

end
end CourantKernel.MHD
