import CourantKernel.Binary64Bounds

open CourantKernel.Binary64

-- The negative zero selected at half of the least subnormal is a nearest value.
example (c : ℕ) :
    |units signBit * scale - (-(scale / 2))| ≤ |units c * scale - (-(scale / 2))| :=
  rounds_nearest (negZero := false) (by decide +kernel) c

-- At the subnormal-to-normal boundary, the lower midpoint selects an even result.
example : (2 ^ 52) % signBit % 2 = 0 :=
  rounds_even_at_lower_midpoint (x := (2 ^ 53 - 1) * (scale / 2))
    (negZero := false) (by decide +kernel) (by decide +kernel) (by decide +kernel)

-- The nearest-value theorem also covers values in the largest finite bin.
example (c : ℕ) :
    |units (infinity - 1) * scale - magnitude (infinity - 1) * scale| ≤
      |units c * scale - magnitude (infinity - 1) * scale| :=
  rounds_nearest (negZero := false) (by decide +kernel) c
