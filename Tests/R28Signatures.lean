import CourantKernel.MHDPlane

namespace CourantKernel.MHD
open scoped Classical

example : ∀ (q : Cell), turn (turn q) = q :=
  @turn_turn

example : ∀ (g : ℝ) (q : Cell), pressure g (turn q) = pressure g q :=
  @pressure_turn

example : ∀ (g : ℝ) (q : Cell), admissible g (turn q) ↔ admissible g q :=
  @admissible_turn

example : ∀ (g c : ℝ) (y : Bool) (q : Cell), speed g c y (turn q) = speed g c y q :=
  @speed_turn

example : ∀ (g c : ℝ) (y : Bool) (q : Cell) (k : Component),
    flux g c y (turn q) k = -(parity k * flux g c y q k) :=
  @flux_turn

example : ∀ (g c : ℝ) (y : Bool) (l r : Cell) (k : Component),
    face g c y (turn r) (turn l) k = -(parity k * face g c y l r k) :=
  @face_turn

example : ∀ (g : ℝ) (y : Bool) (q : Cell)
    (_hg : 1 < g) (_hq : admissible g q), (endpoint g y q).admissible :=
  @endpoint_admissible

example : ∀ (g c : ℝ) (y : Bool) (q : Cell),
    speed g c y q = max (endpoint g y q).speed c :=
  @speed_eq_max_endpoint

example : ∀ (g c : ℝ) (y : Bool) (l r : Cell) (s : ℝ)
    (_hg : 1 < g) (_hl : admissible g l) (_hr : admissible g r),
    max (speed g c y l) (speed g c y r) ≤ s ↔
      0 ≤ s ∧ (endpoint g y l).tests s ∧ (endpoint g y r).tests s ∧ c ≤ s :=
  @faceSpeed_le_iff

example : ∀ (ok : Cell → Prop) (l m r : Cell) (_hm : ok m),
    ok (traces ok l m r).1 ∧ ok (traces ok l m r).2 :=
  @traces_ok

example : ∀ (ok : Cell → Prop) (_h : ∀ q, ok (turn q) ↔ ok q) (l m r : Cell),
    traces ok (turn r) (turn m) (turn l) = (turn (traces ok l m r).2, turn (traces ok l m r).1) :=
  @traces_turn

example : ∀ {G : PeriodicGrid} (u : Plane G), rotate (rotate u) = u :=
  @rotate_rotate

example : ∀ (g c : ℝ) (y : Bool) (a b d e : Cell) (k : Component),
    boundary g c y (turn e) (turn d) (turn b) (turn a) k =
      -(parity k * boundary g c y a b d e k) :=
  @boundary_turn

example : ∀ (g c : ℝ) (y : Bool) (a b d e f : Cell) (k : Component),
    balance g c y (turn f) (turn e) (turn d) (turn b) (turn a) k =
      parity k * balance g c y a b d e f k :=
  @balance_turn

example : ∀ {G : PeriodicGrid} (g c r : ℝ) (u : Plane G),
    euler g c r (rotate u) = rotate (euler g c r u) :=
  @euler_rotate

example : ∀ {G : PeriodicGrid} (g c r : ℝ) (u : Plane G),
    rk g c r (rotate u) = rotate (rk g c r u) :=
  @rk_rotate

example : ∀ {G : PeriodicGrid} (g c : ℝ) (scales : List ℝ) (u : Plane G),
    advance g c scales (rotate u) = rotate (advance g c scales u) :=
  @advance_rotate

example : ∀ {G : PeriodicGrid} (g c : ℝ) (scales : List ℝ) (u : Plane G)
    (_h : rotate u = u), rotate (advance g c scales u) = advance g c scales u :=
  @half_turn_preserved

-- A cleaning scalar is even. An odd sign would change this nonzero state.
example (u : Cell) (h : u .psi = 1) : turn u .psi ≠ -(u .psi) := by
  norm_num [turn, parity, h]

-- The in-plane normal magnetic field changes sign.
example (u : Cell) (h : u .bx = 1) : turn u .bx ≠ u .bx := by
  norm_num [turn, parity, h]

end CourantKernel.MHD
