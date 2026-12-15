import CourantKernel.MHDState

/-! Componentwise minmod traces and the symmetric admissibility fallback. -/
namespace CourantKernel.MHD
noncomputable section
open scoped Classical

private def minmod (a b : ℝ) : ℝ :=
  max 0 (min a b) + min 0 (max a b)

private theorem minmod_comm (a b : ℝ) : minmod b a = minmod a b := by
  simp only [minmod, min_comm b a, max_comm b a]

private theorem minmod_neg_swap (a b : ℝ) : minmod (-b) (-a) = -minmod a b := by
  have h₁ : max 0 (-max a b) = -min 0 (max a b) := by
    simpa only [neg_zero] using max_neg_neg (0 : ℝ) (max a b)
  have h₂ : min 0 (-min a b) = -max 0 (min a b) := by
    simpa only [neg_zero] using min_neg_neg (0 : ℝ) (min a b)
  simp only [minmod, min_neg_neg, max_neg_neg, min_comm b a, max_comm b a, h₁, h₂]
  ring

private def offset (l m r : Cell) (k : Component) : ℝ :=
  (1 / 2) * minmod (m k - l k) (r k - m k)

private theorem offset_turn (l m r : Cell) (k : Component) :
    offset (turn r) (turn m) (turn l) k = -(parity k * offset l m r k) := by
  have sign : parity k = 1 ∨ parity k = -1 := by
    cases k <;> simp [parity]
  rcases sign with h | h
  · simp only [offset, turn, h, one_mul]
    rw [show m k - r k = -(r k - m k) by ring,
        show l k - m k = -(m k - l k) by ring, minmod_neg_swap]
    ring
  · simp only [offset, turn, h, neg_one_mul, neg_sub_neg, neg_neg, minmod_comm (m k - l k)]

private def lower (l m r : Cell) : Cell := fun k => m k - offset l m r k
private def upper (l m r : Cell) : Cell := fun k => m k + offset l m r k

/-- Use both reconstructed traces only if both satisfy the admissibility predicate. -/
def traces (ok : Cell → Prop) (l m r : Cell) : Cell × Cell :=
  if ok (lower l m r) ∧ ok (upper l m r) then (lower l m r, upper l m r)
  else (m, m)

/-- An admissible center guarantees that both returned traces are admissible. -/
theorem traces_ok (ok : Cell → Prop) (l m r : Cell) (hm : ok m) :
    ok (traces ok l m r).1 ∧ ok (traces ok l m r).2 := by
  unfold traces
  split
  · assumption
  · exact ⟨hm, hm⟩

/-- Reversing the stencil and turning its cells swaps the two turned traces. -/
theorem traces_turn (ok : Cell → Prop) (h : ∀ q, ok (turn q) ↔ ok q) (l m r : Cell) :
    traces ok (turn r) (turn m) (turn l) = (turn (traces ok l m r).2, turn (traces ok l m r).1) := by
  have hlow : lower (turn r) (turn m) (turn l) = turn (upper l m r) := by
    funext k
    simp only [lower, upper, offset_turn, turn]
    ring
  have hhigh : upper (turn r) (turn m) (turn l) = turn (lower l m r) := by
    funext k
    simp only [lower, upper, offset_turn, turn]
    ring
  have both : (ok (upper l m r) ∧ ok (lower l m r)) ↔
      ok (lower l m r) ∧ ok (upper l m r) := and_comm
  simp only [traces, hlow, hhigh, h, both]
  split <;> rfl

end
end CourantKernel.MHD
