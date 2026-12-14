import CourantKernel.Trace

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

-- The proposition itself rules out saturation above the overflow midpoint.
example : ¬ Nearest ((magnitude (infinity - 1) + 2^2044 + 1) * scale) false
    (infinity - 1) := by
  intro h
  have bound := h.2.2.2.1
  exact (by decide +kernel : ¬ (2 * |(magnitude (infinity - 1) + 2^2044 + 1) * scale| ≤
    (magnitude ((infinity - 1) % signBit) + magnitude ((infinity - 1) % signBit + 1)) * scale)) bound
