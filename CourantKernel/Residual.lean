import CourantKernel.Stencil

/-! Residual bounds for a variable periodic stencil and any proposed path.
All quantities are rational, including the supplied row-sum bound. -/
namespace CourantKernel.Residual
open Stencil
variable {I : Type*} [Add I]

def applyRows (s : I → List (ℚ × I)) (u : I → ℚ) (i : I) := step (s i) u i

def budget (ρ initial : ℚ) (d : ℕ → ℚ) : ℕ → ℚ
  | 0 => initial
  | k+1 => ρ * budget ρ initial d k + d k

theorem row_error (s : List (ℚ × I)) (u v : I → ℚ) (i : I) (e : ℚ)
    (hn : ∀ t ∈ s, 0 ≤ t.1) (h : ∀ j, |u j - v j| ≤ e) :
    |step s u i - step s v i| ≤ weightSum s * e := by
  induction s with
  | nil => simp [step, weightSum]
  | cons t s ih =>
    have a := hn t (by simp)
    have b := ih (fun x hx => hn x (by simp [hx]))
    simp only [step, weightSum, List.map_cons, List.sum_cons] at b ⊢
    rw [add_sub_add_comm, ← mul_sub, add_mul]
    refine (abs_add_le _ _).trans (add_le_add ?_ b)
    rw [abs_mul, abs_of_nonneg a]
    exact mul_le_mul_of_nonneg_left (h _) a

theorem trajectory (s : I → List (ℚ × I)) (ρ e : ℚ) (d : ℕ → ℚ)
    (u : I → ℚ) (v : ℕ → I → ℚ) (n : ℕ)
    (hn : ∀ i, ∀ t ∈ s i, 0 ≤ t.1) (hρ : ∀ i, weightSum (s i) ≤ ρ)
    (h0 : ∀ i, |u i - v 0 i| ≤ e)
    (hd : ∀ k < n, ∀ i, |applyRows s (v k) i - v (k+1) i| ≤ d k) (i : I) :
    |(applyRows s)^[n] u i - v n i| ≤ budget ρ e d n := by
  induction n generalizing i with
  | zero => exact h0 i
  | succ n ih =>
    have b := ih (fun k hk => hd k (by omega))
    have he := le_trans (abs_nonneg _) (b i)
    rw [Function.iterate_succ_apply', budget]
    refine (abs_sub_le _ (applyRows s (v n) i) _).trans (add_le_add ?_ (hd n (by omega) i))
    exact (row_error (s i) _ _ i _ (hn i) b).trans (mul_le_mul_of_nonneg_right (hρ i) he)

theorem verified_output (s : I → List (ℚ × I)) (ρ e r : ℚ) (d : ℕ → ℚ)
    (u out : I → ℚ) (v : ℕ → I → ℚ) (n : ℕ)
    (hn : ∀ i, ∀ t ∈ s i, 0 ≤ t.1) (hρ : ∀ i, weightSum (s i) ≤ ρ)
    (h0 : ∀ i, |u i - v 0 i| ≤ e)
    (hd : ∀ k < n, ∀ i, |applyRows s (v k) i - v (k+1) i| ≤ d k)
    (hr : ∀ i, |v n i - out i| ≤ r) (i : I) :
    |(applyRows s)^[n] u i - out i| ≤ budget ρ e d n + r :=
  (abs_sub_le _ (v n i) _).trans
    (add_le_add (trajectory s ρ e d u v n hn hρ h0 hd i) (hr i))

end CourantKernel.Residual
