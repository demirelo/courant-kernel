import CourantKernel.Chebyshev

/-! Exact absorbing walk and chain to the stored-row error budget. -/
namespace CourantKernel.Walk
open Chebyshev Residual Stencil
variable {I : Type*}

/-- Retain degrees zero through n+1. Discard the outward transition at n+1. -/
def transition (n : ℕ) (c : ℕ → ℚ) : ℕ → ℚ
  | 0 => c 1 / 2
  | j+1 => (if j=0 then c 0 else c j / 2) +
      (if j<n then c (j+2) / 2 else 0)

def weights (n : ℕ) : ℕ → ℕ → ℚ
  | 0 => fun j => if j=0 then 1 else 0
  | k+1 => transition n (weights n k)

theorem step_mix (n : ℕ) (b : ℚ) (c : ℕ → ℚ) (v : ℕ → I → ℚ) (i : I) :
    mix n b (transition n c) v i = transport n b c v i := by
  have left : (∑ j ∈ Finset.range (n+1), (if j=0 then c 0 else c j / 2) * v (j+1) i) =
      (∑ j ∈ Finset.range n, c (j+1)/2 * v (j+2) i) + c 0 * v 1 i := by
    rw [Finset.sum_range_succ']
    simp
  have right : (∑ j ∈ Finset.range (n+1), (if j<n then c (j+2)/2 else 0) * v (j+1) i) =
      ∑ j ∈ Finset.range n, c (j+2)/2 * v (j+1) i := by
    rw [Finset.sum_range_succ]
    simp only [lt_self_iff_false, if_false, zero_mul, add_zero]
    exact Finset.sum_congr rfl (fun j hj => by rw [if_pos (Finset.mem_range.mp hj)])
  have down : (∑ j ∈ Finset.range n, c (j+1)/2 * v j i) + c (n+1)/2 * v n i =
      (∑ j ∈ Finset.range n, c (j+2)/2 * v (j+1) i) + c 1/2 * v 0 i := by
    rw [← Finset.sum_range_succ, Finset.sum_range_succ']
  simp only [mix, Pi.add_apply, Pi.smul_apply, smul_eq_mul, Finset.sum_apply, transition,
    add_mul, Finset.sum_add_distrib, left, right, transport, mul_add]
  linarith only [down]

def errorTerm (A : (I → ℚ) →ₗ[ℚ] (I → ℚ)) (n : ℕ) (b : ℚ)
    (v : ℕ → I → ℚ) (k : ℕ) (i : I) : ℚ :=
  let c := weights n k
  (A (fun _ => b) i - b) + c (n+1) / 2 * v (n+2) i -
    c 0 * (v 1 i - A (v 0) i) -
    ∑ j ∈ Finset.range (n+1), c (j+1) / 2 * localDefect A v j i

theorem walk_bound [Add I] (s : I → List (ℚ × I)) (n K : ℕ) (b ρ e r : ℚ)
    (d : ℕ → ℚ) (u out : I → ℚ) (v : ℕ → I → ℚ)
    (hn : ∀ i, ∀ t ∈ s i, 0 ≤ t.1) (hρ : ∀ i, weightSum (s i) ≤ ρ)
    (h0 : ∀ i, |u i - (b + v 0 i)| ≤ e)
    (hd : ∀ k < K, ∀ i, |errorTerm (operator s) n b v k i| ≤ d k)
    (hr : ∀ i, |mix n b (weights n K) v i - out i| ≤ r) (i : I) :
    |(applyRows s)^[K] u i - out i| ≤ budget ρ e d K + r := by
  refine verified_output s ρ e r d u out (fun k => mix n b (weights n k) v)
    K hn hρ ?_ ?_ hr i
  · intro j
    simpa [weights, mix, Finset.sum_apply] using h0 j
  · intro k hk j
    change |operator s (mix n b (weights n k) v) j - mix n b (weights n (k+1)) v j| ≤ d k
    rw [weights, step_mix, defect]
    exact hd k hk j

end CourantKernel.Walk
