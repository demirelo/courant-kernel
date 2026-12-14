import CourantKernel.Binary64

open CourantKernel.Binary64

-- Half of the least subnormal ties to even zero. Preserve the nonzero sign.
example : rounds (scale / 2) false 0 = true := by decide +kernel
example : rounds (scale / 2) false 1 = false := by decide +kernel
example : rounds (-(scale / 2)) false signBit = true := by decide +kernel
example : rounds (-(scale / 2)) false 0 = false := by decide +kernel
-- The largest subnormal is odd. The least normal is even.
example : rounds ((2^53 - 1) * (scale / 2)) false (2^52) = true := by decide +kernel
example : rounds ((2^53 - 1) * (scale / 2)) false (2^52 - 1) = false := by decide +kernel
-- Magnitude 1 has two different gaps to its neighbors.
example : units 0x3ff0000000000000 = scale := by decide +kernel
example : rounds ((scale + 2^1021) * scale) false 0x3ff0000000000000 = true := by decide +kernel
example : rounds ((scale - 2^1020) * scale) false 0x3ff0000000000000 = true := by decide +kernel
example : rounds ((scale - 2^1020 - 1) * scale) false 0x3ff0000000000000 = false := by decide +kernel
-- Reject overflow at the midpoint and exclude nonfinite encodings.
example : rounds ((magnitude (infinity-1) + 2^2044) * scale) false (infinity-1) = false :=
  by decide +kernel
example : finite infinity = false ∧ finite (infinity+1) = false ∧ finite (2^64) = false :=
  by decide +kernel
-- Negative zero times one, added to positive and negative zero respectively.
example : check 0 [⟨0x3ff0000000000000, signBit, signBit, 0⟩] = true := by decide +kernel
example : check signBit [⟨0x3ff0000000000000, signBit, signBit, signBit⟩] = true :=
  by decide +kernel
example : check 0 [⟨0x3ff0000000000000, signBit, 0, 0⟩] = false := by decide +kernel
example : check 0x3ff0000000000000
    [⟨0x3ff0000000000000, 0xbff0000000000000, 0xbff0000000000000, 0⟩] = true :=
  by decide +kernel
-- Reject a nonfinite weight or sample even when the other operand is zero.
example : check 0 [⟨infinity, 0, 0, 0⟩] = false := by decide +kernel
example : check 0 [⟨0, 0x7ff8000000000000, 0, 0⟩] = false := by decide +kernel
