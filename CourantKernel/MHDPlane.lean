import CourantKernel.MHDFlux
import CourantKernel.MHDTraces

/-! Equivariance under a half turn for an unsplit periodic MHD step.
The step list is supplied, so this statement does not model step rejection.
The formulas use total real arithmetic. A physical comparison with the native
step requires finite states with positive density and pressure at the stages.
This theorem establishes neither positivity nor floating-point equivalence. -/
namespace CourantKernel.MHD
noncomputable section
open scoped Classical

variable {G : PeriodicGrid}

abbrev Plane (G : PeriodicGrid) := G.Cell → G.Cell → Cell

def flipIndex (G : PeriodicGrid) (i : G.Cell) : G.Cell := -1 - i

def rotate (u : Plane G) : Plane G :=
  fun i j => turn (u (flipIndex G i) (flipIndex G j))

theorem rotate_rotate (u : Plane G) : rotate (rotate u) = u := by
  funext i j
  simp [rotate, turn_turn, flipIndex]

/-- Numerical flux at the face between the middle two cells. -/
def boundary (g c : ℝ) (y : Bool) (a b d e : Cell) : Cell :=
  face g c y (traces (admissible g) a b d).2 (traces (admissible g) b d e).1

theorem boundary_turn (g c : ℝ) (y : Bool) (a b d e : Cell) (k : Component) :
    boundary g c y (turn e) (turn d) (turn b) (turn a) k =
      -(parity k * boundary g c y a b d e k) := by
  unfold boundary
  rw [traces_turn _ (admissible_turn g), traces_turn _ (admissible_turn g)]
  exact face_turn _ _ _ _ _ _

def balance (g c : ℝ) (y : Bool) (a b d e f : Cell) : Cell :=
  fun k => boundary g c y a b d e k - boundary g c y b d e f k

theorem balance_turn (g c : ℝ) (y : Bool) (a b d e f : Cell) (k : Component) :
    balance g c y (turn f) (turn e) (turn d) (turn b) (turn a) k =
      parity k * balance g c y a b d e f k := by
  unfold balance
  rw [boundary_turn, boundary_turn]
  ring

def euler (g c r : ℝ) (u : Plane G) : Plane G :=
  fun i j k => u i j k + r *
    (balance g c false (u (i-2) j) (u (i-1) j) (u i j) (u (i+1) j) (u (i+2) j) k +
     balance g c true (u i (j-2)) (u i (j-1)) (u i j) (u i (j+1)) (u i (j+2)) k)

theorem euler_rotate (g c r : ℝ) (u : Plane G) :
    euler g c r (rotate u) = rotate (euler g c r u) := by
  have sub (i a : G.Cell) : flipIndex G (i-a) = flipIndex G i + a := by
    unfold flipIndex
    ring
  have add (i a : G.Cell) : flipIndex G (i+a) = flipIndex G i - a := by
    unfold flipIndex
    ring
  funext i j k
  simp only [euler, rotate, sub, add, balance_turn]
  unfold turn euler
  ring

def rk (g c r : ℝ) (u : Plane G) : Plane G :=
  fun i j k => (u i j k + euler g c r (euler g c r u) i j k) / 2

theorem rk_rotate (g c r : ℝ) (u : Plane G) :
    rk g c r (rotate u) = rotate (rk g c r u) := by
  unfold rk
  rw [euler_rotate, euler_rotate]
  funext i j k
  simp only [rotate, turn]
  ring

def advance (g c : ℝ) (scales : List ℝ) (u : Plane G) : Plane G :=
  scales.foldl (fun v r => rk g c r v) u

theorem advance_rotate (g c : ℝ) (scales : List ℝ) (u : Plane G) :
    advance g c scales (rotate u) = rotate (advance g c scales u) := by
  induction scales generalizing u with
  | nil => rfl
  | cons r rs ih =>
    change advance g c rs (rk g c r (rotate u)) = rotate (advance g c rs (rk g c r u))
    rw [rk_rotate, ih]

theorem half_turn_preserved (g c : ℝ) (scales : List ℝ) (u : Plane G)
    (h : rotate u = u) : rotate (advance g c scales u) = advance g c scales u := by
  rw [← advance_rotate, h]

end
end CourantKernel.MHD
