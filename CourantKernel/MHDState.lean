import CourantKernel.FastWave

/-! A cell and its proper rotation through π around the z axis. -/
namespace CourantKernel.MHD
noncomputable section

inductive Component where
  | rho | mx | my | mz | bx | by' | bz | energy | psi
  deriving DecidableEq

abbrev Cell := Component → ℝ

def parity : Component → ℝ
  | .mx | .my | .bx | .by' => -1
  | _ => 1

def turn (q : Cell) : Cell := fun k => parity k * q k

theorem turn_turn (q : Cell) : turn (turn q) = q := by
  funext k
  cases k <;> simp [turn, parity]

end
end CourantKernel.MHD
