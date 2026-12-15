import CourantKernel.ModalFlux
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic

/-! Exact weak volumes for a scalar quadratic flux on a reference square.
The size of the modal expansion and the two test polynomials are arbitrary.
Each one-dimensional polynomial has degree at most two. -/
namespace CourantKernel.TensorFlux
noncomputable section

abbrev Quad := ℚ × ℚ × ℚ

def poly (p : Quad) (x : ℝ) : ℝ :=
  p.1 + p.2.1*x + p.2.2*x^2

def legendre (k : Fin 3) : Quad :=
  if k = 0 then (1,0,0) else if k = 1 then (0,1,0) else (-1/2,0,3/2)

def grad (p : Quad) : Quad := (p.2.1, 2*p.2.2, 0)

theorem gradient (p : Quad) (x : ℝ) :
    HasDerivAt (poly p) (poly (grad p) x) x := by
  have h := (((hasDerivAt_id' x).const_mul (p.2.1 : ℝ)).const_add (p.1 : ℝ)).add
    (((hasDerivAt_id' x).pow 2).const_mul (p.2.2 : ℝ))
  unfold poly grad
  norm_num at h ⊢
  convert h using 1
  all_goals first | rfl | ring

/-- Odd powers integrate to zero. Retain the even terms through x^6. -/
def triple (p q r : Quad) : ℚ :=
  let a := p.1*q.1
  let b := p.1*q.2.1 + p.2.1*q.1
  let c := p.1*q.2.2 + p.2.1*q.2.1 + p.2.2*q.1
  let d := p.2.1*q.2.2 + p.2.2*q.2.1
  let e := p.2.2*q.2.2
  2*a*r.1 + 2*(c*r.1+b*r.2.1+a*r.2.2)/3 +
    2*(e*r.1+d*r.2.1+c*r.2.2)/5 + 2*e*r.2.2/7

theorem moment_six (a b c d e f g : ℝ) :
    (∫ x in (-1 : ℝ)..1, a + b*x + c*x^2 + d*x^3 + e*x^4 + f*x^5 + g*x^6) =
      2*a + 2*c/3 + 2*e/5 + 2*g/7 := by
  rw [intervalIntegral.integral_add, ModalFlux.moment, intervalIntegral.integral_const_mul,
    integral_pow]
  · norm_num
    ring
  all_goals
    apply Continuous.intervalIntegrable
    fun_prop

theorem triple_integral (p q r : Quad) :
    (∫ x in (-1 : ℝ)..1, poly p x * poly q x * poly r x) = (triple p q r : ℝ) := by
  let a : ℝ := (p.1 : ℝ)*q.1
  let b : ℝ := (p.1 : ℝ)*q.2.1 + (p.2.1 : ℝ)*q.1
  let c : ℝ := (p.1 : ℝ)*q.2.2 + (p.2.1 : ℝ)*q.2.1 + (p.2.2 : ℝ)*q.1
  let d : ℝ := (p.2.1 : ℝ)*q.2.2 + (p.2.2 : ℝ)*q.2.1
  let e : ℝ := (p.2.2 : ℝ)*q.2.2
  have h := moment_six (a*r.1) (b*r.1+a*r.2.1) (c*r.1+b*r.2.1+a*r.2.2)
    (d*r.1+c*r.2.1+b*r.2.2) (e*r.1+d*r.2.1+c*r.2.2) (e*r.2.1+d*r.2.2) (e*r.2.2)
  convert h using 1
  · apply intervalIntegral.integral_congr
    intro x _
    unfold poly a b c d e
    ring
  · dsimp [triple, a, b, c, d, e]
    push_cast
    ring

def field (n : ℕ) (a : Fin n → ℝ) (X Y : Fin n → Quad) (x y : ℝ) : ℝ :=
  ∑ i, a i * poly (X i) x * poly (Y i) y

def pair (u v : Quad) (p q r s : Quad) : ℚ :=
  triple u p r * triple v q s / 2

def contract (n : ℕ) (a : Fin n → ℝ) (X Y : Fin n → Quad) (u v : Quad) :=
  ∑ t : Fin n × Fin n, (a t.1 * a t.2) *
    (pair u v (X t.1) (Y t.1) (X t.2) (Y t.2) : ℝ)

private theorem separate {I : Type} [Fintype I] (c : I → ℝ) (f g : I → ℝ → ℝ)
    (hf : ∀ i, Continuous (f i)) (hg : ∀ i, Continuous (g i)) :
    (∫ x in (-1 : ℝ)..1, ∫ y in (-1 : ℝ)..1, ∑ i, c i * f i x * g i y) =
      ∑ i, c i * (∫ x in (-1 : ℝ)..1, f i x) * (∫ y in (-1 : ℝ)..1, g i y) := by
  have h (x : ℝ) :
      (∫ y in (-1 : ℝ)..1, ∑ i, c i * f i x * g i y) =
      ∑ i, c i * f i x * (∫ y in (-1 : ℝ)..1, g i y) := by
    rw [intervalIntegral.integral_finsetSum (f := fun i y => c i * f i x * g i y)]
    · simp only [intervalIntegral.integral_const_mul]
    · exact fun i _ => (continuous_const.mul (hg i)).intervalIntegrable _ _
  simp_rw [h]
  rw [intervalIntegral.integral_finsetSum
    (f := fun i x => c i * f i x * (∫ y in (-1 : ℝ)..1, g i y))]
  · simp only [intervalIntegral.integral_mul_const, intervalIntegral.integral_const_mul]
  · exact fun i _ => ((continuous_const.mul (hf i)).mul continuous_const).intervalIntegrable _ _

theorem weak_volume (n : ℕ) (a : Fin n → ℝ) (X Y : Fin n → Quad) (u v : Quad) :
    (∫ x in (-1 : ℝ)..1, ∫ y in (-1 : ℝ)..1,
      poly u x * poly v y * (field n a X Y x y)^2/2) = contract n a X Y u v := by
  let c := fun t : Fin n × Fin n => a t.1 * a t.2 / 2
  let f := fun (t : Fin n × Fin n) (x : ℝ) => poly u x * poly (X t.1) x * poly (X t.2) x
  let g := fun (t : Fin n × Fin n) (y : ℝ) => poly v y * poly (Y t.1) y * poly (Y t.2) y
  have point (x y : ℝ) :
      poly u x * poly v y * (field n a X Y x y)^2/2 = ∑ i, c i * f i x * g i y := by
    rw [pow_two, field, Finset.sum_mul_sum, Finset.mul_sum, Finset.sum_div,
        Fintype.sum_prod_type]
    apply Finset.sum_congr rfl
    intro i _
    rw [Finset.mul_sum, Finset.sum_div]
    apply Finset.sum_congr rfl
    intro j _
    dsimp [c, f, g]
    ring
  simp_rw [point]
  rw [separate c f g (by intro i; unfold f poly; fun_prop)
    (by intro i; unfold g poly; fun_prop)]
  unfold contract
  apply Finset.sum_congr rfl
  intro t _
  dsimp [c, f, g, pair]
  rw [triple_integral, triple_integral]
  push_cast
  ring

/-- Keep one copy on the diagonal and combine the two orders above it. -/
def merged (i j : ℕ) (forward reverse : ℚ) : ℚ :=
  if i = j then forward else forward + reverse

theorem merged_volume (n : ℕ) (a : Fin n → ℝ) (X Y : Fin n → Quad) (u v : Quad) :
    (∫ x in (-1 : ℝ)..1, ∫ y in (-1 : ℝ)..1,
      poly u x * poly v y * (field n a X Y x y)^2/2) =
    ∑ t : Fin n × Fin n, if t.1 ≤ t.2 then
      (a t.1 * a t.2) * (merged t.1 t.2
        (pair u v (X t.1) (Y t.1) (X t.2) (Y t.2))
        (pair u v (X t.2) (Y t.2) (X t.1) (Y t.1)) : ℝ) else 0 := by
  rw [weak_volume, contract]
  let term := fun t : Fin n × Fin n => (a t.1 * a t.2) *
    (pair u v (X t.1) (Y t.1) (X t.2) (Y t.2) : ℝ)
  let lower := fun t : Fin n × Fin n => if t.2 < t.1 then term t else 0
  have split : ∑ t, term t = ∑ t, (if t.1 ≤ t.2 then term t else 0) + ∑ t, lower t := by
    rw [← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro t _
    rcases le_or_gt t.1 t.2 with h | h
    · simp [lower, h, not_lt.mpr h]
    · simp [lower, h, not_le.mpr h]
  rw [split, ← Equiv.sum_comp (Equiv.prodComm (Fin n) (Fin n)) lower, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  rintro ⟨i, j⟩ _
  rcases lt_trichotomy i j with h | h | h
  · simp [term, lower, merged, h.le, h, Fin.val_ne_of_ne (ne_of_lt h)]
    ring
  · subst j
    simp [term, lower, merged]
  · simp [lower, not_le.mpr h, not_lt.mpr h.le]

end
end CourantKernel.TensorFlux
