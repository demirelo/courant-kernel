import CourantKernel.CenteredAD2
import Mathlib.Analysis.Fourier.FiniteAbelian.PontryaginDuality

/-! Exact diagonalization for a spatially constant centered AD2 row.
The forward coefficient has a negative phase. Reconstruction has a
positive phase. Neither the representation nor the proof assumes sparse data. -/
namespace CourantKernel.Spectral
open CenteredAD2
noncomputable section

variable {I : Type*} [AddCommGroup I] [Fintype I]

def forward (u : I → ℂ) (χ : AddChar I ℂ) : ℂ :=
  (∑ j, u j * χ (-j)) / Fintype.card I

def inverse (a : AddChar I ℂ → ℂ) (i : I) : ℂ :=
  ∑ χ, a χ * χ i

theorem reconstruct (u : I → ℂ) : inverse (forward u) = u := by
  classical
  funext i
  have h : (Fintype.card I : ℂ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  unfold inverse forward
  simp only [div_mul_eq_mul_div, ← Finset.sum_div, Finset.sum_mul]
  rw [Finset.sum_comm]
  simp only [mul_assoc, ← AddChar.map_add_eq_mul, ← Finset.mul_sum,
    AddChar.sum_apply_eq_ite, neg_add_eq_zero, mul_ite, mul_zero]
  simp [h]

def symbol (x y : I) (μ a b : ℚ) (χ : AddChar I ℂ) : ℂ :=
  (1 - 4*μ) + (μ-a)*χ x + (μ+a)*χ (-x) + (μ-b)*χ y + (μ+b)*χ (-y)

def applyRow (x y : I) (μ a b : ℚ) (u : I → ℂ) (i : I) : ℂ :=
  (1 - 4*μ)*u i + (μ-a)*u (i+x) + (μ+a)*u (i + -x) +
    (μ-b)*u (i+y) + (μ+b)*u (i + -y)

theorem diagonal (x y : I) (μ a b : ℚ) (c : AddChar I ℂ → ℂ) :
    applyRow x y μ a b (inverse c) = inverse (fun χ => symbol x y μ a b χ * c χ) := by
  funext i
  simp only [applyRow, inverse, Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro χ _
  simp only [symbol, AddChar.map_add_eq_mul]
  ring

omit [Fintype I] in
theorem centered (x y : I) (μ a b : ℚ) (u : I → ℚ) :
    (fun i => (update x y μ (fun _ => a) (fun _ => b) u i : ℂ)) =
      applyRow x y μ a b (fun i => u i) := by
  funext i
  rw [flux_form]
  simp only [applyRow, flux, sub_eq_add_neg]
  push_cast
  ring

/-- Exact specification of exponentiation by squaring, including 0^0. -/
def binaryPower (z : ℂ) (k : ℕ) : ℂ :=
  if _h : k = 0 then 1
  else (if k%2 = 0 then 1 else z) * binaryPower (z*z) (k/2)
termination_by k
decreasing_by omega

theorem binaryPower_eq (z : ℂ) (k : ℕ) : binaryPower z k = z^k := by
  induction k using Nat.strong_induction_on generalizing z with
  | h k ih =>
    rw [binaryPower]
    split
    · subst k
      simp
    · rw [ih (k/2) (by omega), ← pow_two, ← pow_mul]
      split
      · rw [one_mul]
        congr 1
        omega
      · rw [← pow_succ']
        congr 1
        omega

def synthesize (x y : I) (μ a b : ℚ) (k : ℕ) (u : I → ℚ) : I → ℂ :=
  inverse (fun χ => binaryPower (symbol x y μ a b χ) k *
    forward (fun j => (u j : ℂ)) χ)

theorem synthesize_eq (x y : I) (μ a b : ℚ) (k : ℕ) (u : I → ℚ) :
    synthesize x y μ a b k u =
      fun i => ((update x y μ (fun _ => a) (fun _ => b))^[k] u i : ℂ) := by
  induction k with
  | zero =>
    simpa only [synthesize, binaryPower_eq, pow_zero, one_mul, Function.iterate_zero_apply]
      using reconstruct (fun i => (u i : ℂ))
  | succ k ih =>
    simp only [Function.iterate_succ_apply']
    rw [centered, ← ih]
    unfold synthesize
    rw [diagonal]
    simp only [binaryPower_eq, pow_succ', mul_assoc]

theorem synthesize_mass (x y : I) (μ a b : ℚ) (k : ℕ) (u : I → ℚ) :
    ∑ i, synthesize x y μ a b k u i = ∑ i, (u i : ℂ) := by
  simp only [synthesize_eq]
  exact_mod_cast run_mass x y μ (fun _ => a) (fun _ => b) u k

end
end CourantKernel.Spectral
