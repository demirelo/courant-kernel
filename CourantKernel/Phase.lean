import CourantKernel.Fluid
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul

/-! Positivity of unsplit upwind transport. Each axis is oriented downwind.
The Hamiltonian statement concerns the continuous characteristic only. -/
namespace CourantKernel.Phase
noncomputable section

def trace (l u r : ℝ) := u + Fluid.branched (u-l) (r-u) / 2

theorem traces (l u r : ℝ) (hl : 0 ≤ l) (hu : 0 ≤ u) (hr : 0 ≤ r) :
    0 ≤ trace l u r ∧ trace l u r ≤ 2*u ∧ trace l u r + trace r u l = 2*u := by
  unfold trace Fluid.branched
  simp only [sub_pos, sub_neg, and_comm (a := u < r), and_comm (a := u < l)]
  simp only [min_def, max_def]
  split_ifs <;> constructor <;> first | linarith | constructor <;> linarith

def update (n : ℕ) (u : ℝ) (c incoming left right : Fin n → ℝ) :=
  u + ∑ i, c i * (incoming i - trace (left i) u (right i))

theorem euler (n : ℕ) (u : ℝ) (c incoming left right : Fin n → ℝ)
    (hu : 0 ≤ u) (hc : ∀ i, 0 ≤ c i) (hs : ∑ i, c i ≤ 1/2)
    (hin : ∀ i, 0 ≤ incoming i) (hl : ∀ i, 0 ≤ left i) (hr : ∀ i, 0 ≤ right i) :
    0 ≤ update n u c incoming left right := by
  have h : ∑ i, c i * (-2*u) ≤ ∑ i, c i * (incoming i - trace (left i) u (right i)) := by
    refine Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left ?_ (hc i)
    linarith only [(traces _ _ _ (hl i) hu (hr i)).2.1, hin i]
  rw [← Finset.sum_mul] at h
  unfold update
  linarith only [h, mul_le_mul_of_nonneg_right hs hu]

theorem rk2 (n : ℕ) (u : ℝ) (c a l r b p q : Fin n → ℝ)
    (hu : 0 ≤ u) (hc : ∀ i, 0 ≤ c i) (hs : ∑ i, c i ≤ 1/2)
    (ha : ∀ i, 0 ≤ a i) (hl : ∀ i, 0 ≤ l i) (hr : ∀ i, 0 ≤ r i)
    (hb : ∀ i, 0 ≤ b i) (hp : ∀ i, 0 ≤ p i) (hq : ∀ i, 0 ≤ q i) :
    0 ≤ update n u c a l r ∧ 0 ≤ (u + update n (update n u c a l r) c b p q)/2 := by
  have h := euler n u c a l r hu hc hs ha hl hr
  exact ⟨h, div_nonneg (add_nonneg hu (euler n _ c b p q h hc hs hb hp hq)) (by norm_num)⟩

theorem continuous_energy (x v : ℝ → ℝ) (t : ℝ) (hx : HasDerivAt x (v t) t)
    (hv : HasDerivAt v (x t - x t ^ 3) t) :
    HasDerivAt (fun s => v s ^ 2 / 2 + (x s ^ 2 - 1)^2 / 4) 0 t := by
  have h := ((hv.pow 2).div_const 2).add ((((hx.pow 2).sub_const 1).pow 2).div_const 4)
  norm_num at h
  convert h using 1
  all_goals first | rfl | ring

end
end CourantKernel.Phase
