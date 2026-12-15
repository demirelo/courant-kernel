import CourantKernel.Phase

namespace CourantKernel.Phase

example : ∀ (l u r : ℝ) (_hl : 0 ≤ l) (_hu : 0 ≤ u) (_hr : 0 ≤ r),
    0 ≤ trace l u r ∧ trace l u r ≤ 2*u ∧ trace l u r + trace r u l = 2*u :=
  @traces

example : ∀ (n : ℕ) (u : ℝ) (c incoming left right : Fin n → ℝ)
    (_hu : 0 ≤ u) (_hc : ∀ i, 0 ≤ c i) (_hs : ∑ i, c i ≤ 1/2)
    (_hin : ∀ i, 0 ≤ incoming i) (_hl : ∀ i, 0 ≤ left i) (_hr : ∀ i, 0 ≤ right i),
    0 ≤ update n u c incoming left right :=
  @euler

example : ∀ (n : ℕ) (u : ℝ) (c a l r b p q : Fin n → ℝ)
    (_hu : 0 ≤ u) (_hc : ∀ i, 0 ≤ c i) (_hs : ∑ i, c i ≤ 1/2)
    (_ha : ∀ i, 0 ≤ a i) (_hl : ∀ i, 0 ≤ l i) (_hr : ∀ i, 0 ≤ r i)
    (_hb : ∀ i, 0 ≤ b i) (_hp : ∀ i, 0 ≤ p i) (_hq : ∀ i, 0 ≤ q i),
    0 ≤ update n u c a l r ∧ 0 ≤ (u + update n (update n u c a l r) c b p q)/2 :=
  @rk2

example : ∀ (x v : ℝ → ℝ) (t : ℝ) (_hx : HasDerivAt x (v t) t)
    (_hv : HasDerivAt v (x t - x t ^ 3) t),
    HasDerivAt (fun s => v s ^ 2 / 2 + (x s ^ 2 - 1)^2 / 4) 0 t :=
  @continuous_energy

end CourantKernel.Phase
