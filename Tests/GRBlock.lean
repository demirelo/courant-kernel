import Mathlib.Tactic.NormNum
import Mathlib.Data.Rat.Defs

/-! Local algebraic witness for the frozen zero-shift cleaning block.
At c = γ = χ = 1 the two component formulas return (φ, αD).
The identities below check the arithmetic only. The compiled probe
separately checks the correspondence with the public C source. -/

namespace Tests.GRBlock

private def block (α d φ : ℚ) := (φ, α*d)
private def scaled (s d φ : ℚ) := (s*d, s*φ)

example : block (1/4) 1 (1/2) = scaled (1/2) 1 (1/2) := by
  norm_num [block, scaled]

example : block (1/4) 1 (1/2) ≠ scaled (1/4) 1 (1/2) := by
  norm_num [block, scaled]

example : block (1/4) 1 (1/2) ≠ scaled (-(1/4)) 1 (1/2) := by
  norm_num [block, scaled]

end Tests.GRBlock
