import CourantKernel.Binary64
import Mathlib.Tactic.Positivity

/-!
# Nearest-value guarantees for accepted binary64 roundings

The finite magnitudes are ordered by the magnitude bits. The checker uses the
midpoints to the adjacent magnitudes. The proof also uses the extra upper
endpoint of `magnitude` at the largest finite bit pattern.
-/

namespace CourantKernel.Binary64

private abbrev radix : ℕ := 2 ^ 52

private theorem scale_pos : 0 < scale := by
  unfold scale
  positivity

private theorem magnitude_of_parts (e f : ℕ) (hf : f < radix) :
    magnitude (f + radix * e) =
      if e = 0 then (f : ℤ) else (↑(radix + f : ℕ) : ℤ) * 2 ^ (e - 1) := by
  have hr : 0 < radix := by decide
  unfold magnitude
  rw [Nat.add_mul_div_left _ _ hr, Nat.div_eq_of_lt hf, zero_add,
    Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt hf]

/-- Increasing the magnitude bits strictly increases the decoded magnitude. -/
theorem magnitude_strictMono : StrictMono magnitude := by
  apply strictMono_nat_of_lt_succ
  intro m
  let e := m / radix
  let f := m % radix
  have hr : 0 < radix := by decide
  have hf : f < radix := Nat.mod_lt m hr
  have hm : f + radix * e = m := Nat.mod_add_div _ _
  rw [← hm]
  by_cases h : f + 1 < radix
  · have hright : f + radix * e + 1 = (f + 1) + radix * e := by omega
    rw [hright, magnitude_of_parts _ _ hf, magnitude_of_parts _ _ h]
    split
    · exact_mod_cast Nat.lt_succ_self f
    · exact mul_lt_mul_of_pos_right
        (Int.ofNat_lt.mpr (Nat.add_lt_add_left (Nat.lt_succ_self f) radix))
        (by positivity)
  · have hfr : f + 1 = radix := by omega
    have hright : f + radix * e + 1 = 0 + radix * (e + 1) := by
      rw [Nat.mul_succ]
      omega
    rw [hright, magnitude_of_parts _ _ hf, magnitude_of_parts _ _ hr]
    cases e with
    | zero => simpa using (Int.ofNat_lt.mpr hf)
    | succ e =>
        change (↑(radix + f : ℕ) : ℤ) * 2 ^ e < (radix : ℤ) * 2 ^ (e + 1)
        calc
          _ < (↑(radix + radix : ℕ) : ℤ) * 2 ^ e :=
            mul_lt_mul_of_pos_right (Int.ofNat_lt.mpr (Nat.add_lt_add_left hf radix))
              (by positivity)
          _ = _ := by push_cast; rw [pow_succ]; ring

theorem magnitude_nonneg (m : ℕ) : 0 ≤ magnitude m := by
  have h := magnitude_strictMono.monotone (Nat.zero_le m)
  simpa only [show magnitude 0 = 0 by decide] using h

private theorem rounds_conditions {x : ℤ} {negZero : Bool} {b : ℕ}
    (h : rounds x negZero b = true) :
    let m := b % signBit
    let t := 2 * |x|
    let lo := (magnitude (m - 1) + magnitude m) * scale
    let hi := (magnitude m + magnitude (m + 1)) * scale
    finite b = true ∧ (signBit ≤ b ↔ x < 0 ∨ (x = 0 ∧ negZero = true)) ∧
      (m = 0 ∨ lo < t ∨ (m % 2 = 0 ∧ lo = t)) ∧
      (t < hi ∨ (m % 2 = 0 ∧ hi = t)) := by
  simp only [rounds, Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq,
    decide_eq_true_eq, and_assoc] at h
  obtain ⟨hf, hs, hlo, hhi⟩ := h
  rw [Bool.eq_iff_iff] at hs
  simp only [Bool.or_eq_true, Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq] at hs
  exact ⟨hf, hs, or_assoc.mp hlo, hhi⟩

/-- A checked result is finite. -/
theorem rounds_finite {x : ℤ} {negZero : Bool} {b : ℕ}
    (h : rounds x negZero b = true) : finite b = true :=
  (rounds_conditions h).1

/-- The sign is the sign of the exact value, with an explicit rule for zero. -/
theorem rounds_sign {x : ℤ} {negZero : Bool} {b : ℕ}
    (h : rounds x negZero b = true) :
    signBit ≤ b ↔ x < 0 ∨ (x = 0 ∧ negZero = true) :=
  (rounds_conditions h).2.1

/-- A result on its upper midpoint has an even significand. -/
theorem rounds_even_at_upper_midpoint {x : ℤ} {negZero : Bool} {b : ℕ}
    (h : rounds x negZero b = true)
    (hmid : (magnitude (b % signBit) + magnitude (b % signBit + 1)) * scale = 2 * |x|) :
    b % signBit % 2 = 0 := by
  rcases (rounds_conditions h).2.2.2 with hlt | heven
  · rw [hmid] at hlt
    exact (lt_irrefl _ hlt).elim
  · exact heven.1

/-- A result on its lower midpoint has an even significand. -/
theorem rounds_even_at_lower_midpoint {x : ℤ} {negZero : Bool} {b : ℕ}
    (h : rounds x negZero b = true) (hnonzero : b % signBit ≠ 0)
    (hmid : (magnitude (b % signBit - 1) + magnitude (b % signBit)) * scale = 2 * |x|) :
    b % signBit % 2 = 0 := by
  rcases (rounds_conditions h).2.2.1 with hzero | hlt | heven
  · exact (hnonzero hzero).elim
  · rw [hmid] at hlt
    exact (lt_irrefl _ hlt).elim
  · exact heven.1

/-- A checked magnitude is within the adjacent midpoints.
At zero, the omitted lower comparison follows from nonnegativity. -/
theorem rounds_midpoints {x : ℤ} {negZero : Bool} {b : ℕ}
    (h : rounds x negZero b = true) :
    let m := b % signBit
    (magnitude (m - 1) + magnitude m) * scale ≤ 2 * |x| ∧
      2 * |x| ≤ (magnitude m + magnitude (m + 1)) * scale := by
  dsimp only
  obtain ⟨hlo, hhi⟩ := (rounds_conditions h).2.2
  constructor
  · rcases hlo with hzero | hlt | heven
    · rw [hzero]
      have hmag : magnitude 0 = 0 := by decide
      simp only [Nat.zero_sub, hmag, add_zero, zero_mul]
      positivity
    · exact hlt.le
    · exact heven.2.le
  · rcases hhi with hlt | heven
    · exact hlt.le
    · exact heven.2.ge

/-- The signed magnitude error lies between the two local half-gap bounds.
The factor of two keeps all quantities in integer units. -/
theorem rounds_local_error {x : ℤ} {negZero : Bool} {b : ℕ}
    (h : rounds x negZero b = true) :
    let m := b % signBit
    let err := magnitude m * scale - |x|
    (-((magnitude (m + 1) - magnitude m) * scale) ≤ 2 * err) ∧
      2 * err ≤ (magnitude m - magnitude (m - 1)) * scale := by
  have ⟨hlo, hhi⟩ := rounds_midpoints h
  dsimp only
  simp only [add_mul] at hlo hhi
  constructor <;> simp only [sub_mul, mul_sub] <;> omega

private theorem closer_right {a b t : ℤ} (hab : a ≤ b) (ht : a + b ≤ 2 * t) :
    |b - t| ≤ |a - t| := by
  apply abs_le.mpr
  have hneg := neg_le_abs (a - t)
  constructor <;> omega

private theorem closer_left {a b t : ℤ} (hab : a ≤ b) (ht : 2 * t ≤ a + b) :
    |a - t| ≤ |b - t| := by
  apply abs_le.mpr
  have hpos := le_abs_self (b - t)
  constructor <;> omega

private theorem magnitude_nearest {x : ℤ} {negZero : Bool} {b : ℕ}
    (h : rounds x negZero b = true) (n : ℕ) :
    abs (magnitude (b % signBit) * scale - abs x) ≤ abs (magnitude n * scale - abs x) := by
  have ⟨hlo, hhi⟩ := rounds_midpoints h
  simp only [add_mul] at hlo hhi
  rcases lt_trichotomy n (b % signBit) with hlt | heq | hgt
  · apply closer_right
    · exact mul_le_mul_of_nonneg_right (magnitude_strictMono.monotone hlt.le) scale_pos.le
    · have hn : n ≤ b % signBit - 1 := by omega
      have hmag := mul_le_mul_of_nonneg_right (magnitude_strictMono.monotone hn) scale_pos.le
      omega
  · rw [heq]
  · apply closer_left
    · exact mul_le_mul_of_nonneg_right (magnitude_strictMono.monotone hgt.le) scale_pos.le
    · have hmag : magnitude (b % signBit + 1) * scale ≤ magnitude n * scale :=
        mul_le_mul_of_nonneg_right (magnitude_strictMono.monotone hgt) scale_pos.le
      omega

private theorem abs_units_mul (b : ℕ) :
    |units b * scale| = magnitude (b % signBit) * scale := by
  rw [units, abs_mul, abs_of_pos scale_pos]
  split <;> simp [abs_of_nonneg (magnitude_nonneg (b % signBit))]

private theorem error_eq_magnitude_error {x : ℤ} {negZero : Bool} {b : ℕ}
    (h : rounds x negZero b = true) :
    |units b * scale - x| = abs (magnitude (b % signBit) * scale - abs x) := by
  by_cases hx : x < 0
  · have hs := (rounds_sign h).mpr (Or.inl hx)
    rw [units, if_neg (not_lt.mpr hs), abs_of_neg hx, neg_mul]
    rw [show -(magnitude (b % signBit) * scale) - x =
      -(magnitude (b % signBit) * scale - -x) by ring, abs_neg]
  by_cases hz : x = 0
  · rw [hz, abs_zero, sub_zero, sub_zero, abs_units_mul,
      abs_of_nonneg (mul_nonneg (magnitude_nonneg _) scale_pos.le)]
  · have hs := lt_of_not_ge (fun hs => (rounds_sign h).mp hs |>.elim hx (fun hz' => hz hz'.1))
    rw [units, if_pos hs, abs_of_nonneg (le_of_not_gt hx)]

/-- No other binary64 bit pattern represents a closer finite value.
The inequality compares decoded integers in the exact-product units. -/
theorem rounds_nearest {x : ℤ} {negZero : Bool} {b : ℕ}
    (h : rounds x negZero b = true) (c : ℕ) :
    |units b * scale - x| ≤ |units c * scale - x| := by
  rw [error_eq_magnitude_error h]
  exact (magnitude_nearest h (c % signBit)).trans (by
    simpa only [abs_units_mul] using abs_abs_sub_abs_le_abs_sub (units c * scale) x)

end CourantKernel.Binary64
