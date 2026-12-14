import CourantKernel.Binary64Bounds
import CourantKernel.Stencil

namespace CourantKernel.Binary64

/-- Nearest finite value with the operation-specific sign and even ties.
The extra endpoint above the largest finite value sets the overflow threshold. -/
def Nearest (x : ℤ) (negZero : Bool) (b : ℕ) : Prop :=
  let m := b % signBit
  finite b = true ∧
  (signBit ≤ b ↔ x < 0 ∨ (x = 0 ∧ negZero = true)) ∧
  (∀ c : ℕ, finite c = true → |units b * scale - x| ≤ |units c * scale - x|) ∧
  2 * |x| ≤ (magnitude m + magnitude (m + 1)) * scale ∧
  (m ≠ 0 → (magnitude (m - 1) + magnitude m) * scale = 2 * |x| → m % 2 = 0) ∧
  ((magnitude m + magnitude (m + 1)) * scale = 2 * |x| → m % 2 = 0)

private theorem nearest_of_rounds {x : ℤ} {z : Bool} {b : ℕ} (h : rounds x z b = true) :
    Nearest x z b :=
  ⟨rounds_finite h, rounds_sign h, fun c _ => rounds_nearest h c,
    (rounds_midpoints h).2, rounds_even_at_lower_midpoint h, rounds_even_at_upper_midpoint h⟩

/-- Every recorded product and addition is nearest to its exact input.
The addition consumes the rounded product and preceding rounded accumulator. -/
def NearestTrace (acc : ℕ) : List Term → Prop
  | [] => finite acc = true
  | r :: rs => finite acc = true ∧ finite r.weight = true ∧ finite r.sample = true ∧
      Nearest r.exact ((r.weight >= signBit) != (r.sample >= signBit)) r.product ∧
      Nearest ((units acc + units r.product) * scale)
        (acc >= signBit && r.product >= signBit) r.total ∧ NearestTrace r.total rs

theorem check_nearest (acc : ℕ) (rs : List Term) (h : check acc rs = true) :
    NearestTrace acc rs := by
  induction rs generalizing acc with
  | nil => exact h
  | cons r rs ih =>
    obtain ⟨hr, ht⟩ := Bool.and_eq_true_iff.mp h
    simp only [Term.check, Bool.and_eq_true] at hr
    obtain ⟨⟨⟨⟨hacc, hw⟩, hs⟩, hm⟩, ha⟩ := hr
    exact ⟨hacc, hw, hs, nearest_of_rounds hm, nearest_of_rounds ha, ih _ ht⟩

/-- Exact value of a finite encoding. Always check finiteness separately. -/
def decode (b : ℕ) : ℚ := (units b : ℚ) / scale

/-- Each multiply must use the specified weight and the specified shifted
input. List equality enforces the number of taps and their order. -/
def operands (rs : List Term) : List (ℚ × ℚ) :=
  rs.map fun t => (decode t.weight, decode t.sample)

def samples {I : Type*} [Add I] (s : List (ℚ × I)) (u : I → ℚ) (i : I) :
    List (ℚ × ℚ) := s.map fun t => (t.1, u (i + t.2))

private theorem exact_operands (rs : List Term) :
    ((operands rs).map fun p => p.1 * p.2).sum = (exactDot rs : ℚ) / (scale : ℚ)^2 := by
  induction rs with
  | nil => simp [operands, exactDot]
  | cons r rs ih =>
    have e : exactDot (r :: rs) = r.exact + exactDot rs := by simp [exactDot]
    rw [e, Int.cast_add, add_div, ← ih]
    change decode r.weight * decode r.sample + _ = _
    rw [decode, decode, div_mul_div_comm, Term.exact, Int.cast_mul, sq]
    rfl

/-- The recorded arithmetic is compared with the mathematical stencil, with
no relative rounding hypothesis. The bound uses the actual local defects.
Use `check_nearest` separately to establish finiteness and rounding. -/
theorem trace_error_le {I : Type*} [Add I] (s : List (ℚ × I)) (u : I → ℚ) (i : I)
    (rs : List Term) (h : operands rs = samples s u i) :
    |decode (result 0 rs) - Stencil.step s u i| ≤ (budget 0 rs : ℚ) / (scale : ℚ)^2 := by
  have he := exact_operands rs
  rw [h] at he
  simp only [samples, List.map_map, Function.comp_def] at he
  have hz : units 0 = 0 := by decide +kernel
  have hbound := dot_error_le rs 0
  rw [hz, zero_mul, zero_add] at hbound
  have hp : 0 < (scale : ℚ) := by
    unfold scale
    positivity
  unfold Stencil.step
  rw [he, decode, show (units (result 0 rs) : ℚ) / scale =
    (units (result 0 rs) : ℚ) * scale / (scale : ℚ)^2 by field_simp, ← sub_div,
    abs_div, abs_of_pos (pow_pos hp 2)]
  exact div_le_div_of_nonneg_right (by exact_mod_cast hbound) (sq_nonneg _)

end CourantKernel.Binary64
