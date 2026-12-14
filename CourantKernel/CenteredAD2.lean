import CourantKernel.Stencil

/-!
Centered finite volumes on two periodic axes. The index type can be a product
of cyclic groups. Each cell stores its east and north shared faces. For
spacing h, X and Y are the signed half Courant numbers dt*v/(2*h), and
μ = D*dt/h². All assertions here concern exact arithmetic.
-/
namespace CourantKernel.CenteredAD2
open Stencil

variable {I : Type*} [AddCommGroup I]

/-- Half the dimensionless divergence. -/
def defect (x y : I) (X Y : I → ℚ) (i : I) : ℚ :=
  X i - X (i - x) + (Y i - Y (i - y))

/-- Flux from the lower to the higher index, scaled by dt/h. -/
def flux (μ a l r : ℚ) : ℚ := a * (l+r) - μ * (r-l)

def row (x y : I) (μ : ℚ) (X Y : I → ℚ) (i : I) : List (ℚ × I) :=
  [(1 - 4*μ - defect x y X Y i, 0),
   (μ - X i, x), (μ + X (i-x), -x), (μ - Y i, y), (μ + Y (i-y), -y)]

def update (x y : I) (μ : ℚ) (X Y u : I → ℚ) (i : I) : ℚ :=
  step (row x y μ X Y i) u i

/-- Compile one local Péclet condition into both neighbor weight signs. -/
theorem face_bounds (D dt invH a : ℚ) (ht : 0 ≤ dt) (hh : 0 ≤ invH)
    (hp : |a| ≤ 2 * D * invH) :
    |a / 2 * invH * dt| ≤ D * invH * invH * dt := by
  rw [abs_mul, abs_mul, abs_div, abs_of_nonneg ht, abs_of_nonneg hh]
  apply mul_le_mul_of_nonneg_right _ ht
  apply mul_le_mul_of_nonneg_right _ hh
  rw [abs_of_pos (by norm_num : (0:ℚ) < 2)]
  linarith

theorem row_sum (x y : I) (μ : ℚ) (X Y : I → ℚ) (i : I) :
    weightSum (row x y μ X Y i) = 1 - 2 * defect x y X Y i := by
  simp [weightSum, row, defect]
  ring

/-- Neighbor weights and the divergence-corrected center are nonnegative. -/
theorem row_nonneg (x y : I) (μ : ℚ) (X Y : I → ℚ) (i : I)
    (hx : ∀ j, |X j| ≤ μ) (hy : ∀ j, |Y j| ≤ μ)
    (hc : 4*μ + defect x y X Y i ≤ 1) :
    ∀ t ∈ row x y μ X Y i, 0 ≤ t.1 := by
  intro t ht
  simp only [row, List.mem_cons, List.not_mem_nil, or_false] at ht
  rcases ht with rfl | rfl | rfl | rfl | rfl
  · dsimp; linarith
  · exact sub_nonneg.mpr (abs_le.mp (hx i)).2
  · dsimp; linarith [(abs_le.mp (hx (i-x))).1]
  · exact sub_nonneg.mpr (abs_le.mp (hy i)).2
  · dsimp; linarith [(abs_le.mp (hy (i-y))).1]

theorem row_valid (x y : I) (μ : ℚ) (X Y : I → ℚ)
    (hx : ∀ j, |X j| ≤ μ) (hy : ∀ j, |Y j| ≤ μ)
    (ht : 4*μ ≤ 1) (hd : ∀ j, defect x y X Y j = 0) (i : I) :
    Valid (row x y μ X Y i) := by
  exact ⟨row_nonneg x y μ X Y i hx hy (by rw [hd i, add_zero]; exact ht),
    by rw [row_sum, hd i, mul_zero, sub_zero]⟩

theorem flux_form (x y : I) (μ : ℚ) (X Y u : I → ℚ) (i : I) :
    update x y μ X Y u i = u i -
      (flux μ (X i) (u i) (u (i+x)) - flux μ (X (i-x)) (u (i-x)) (u i) +
       (flux μ (Y i) (u i) (u (i+y)) - flux μ (Y (i-y)) (u (i-y)) (u i))) := by
  simp [update, step, row, defect, flux, sub_eq_add_neg]
  ring

private theorem sum_shift [Fintype I] (x : I) (g : I → ℚ) :
    (∑ i, (g i - g (i-x))) = 0 := by
  rw [Finset.sum_sub_distrib]
  simpa [sub_eq_add_neg] using sub_eq_zero.mpr (Equiv.sum_comp (Equiv.addRight (-x)) g).symm

/-- Shared faces imply mass conservation even with nonzero divergence. -/
theorem mass [Fintype I] (x y : I) (μ : ℚ) (X Y u : I → ℚ) :
    (∑ i, update x y μ X Y u i) = ∑ i, u i := by
  have h (z : I) (Z : I → ℚ) :
      (∑ i, (flux μ (Z i) (u i) (u (i+z)) - flux μ (Z (i-z)) (u (i-z)) (u i))) = 0 := by
    simpa only [sub_add_cancel] using sum_shift z (fun j => flux μ (Z j) (u j) (u (j+z)))
  simp_rw [flux_form]
  rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, h x X, h y Y, add_zero, sub_zero]

theorem range_preserved (x y : I) (μ : ℚ) (X Y u : I → ℚ)
    (hv : ∀ i, Valid (row x y μ X Y i)) (lo hi : ℚ)
    (hl : ∀ j, lo ≤ u j) (hh : ∀ j, u j ≤ hi) (i : I) :
    lo ≤ update x y μ X Y u i ∧ update x y μ X Y u i ≤ hi := by
  exact step_range (hv i) hl hh i

theorem stable (x y : I) (μ : ℚ) (X Y u v : I → ℚ)
    (hv : ∀ i, Valid (row x y μ X Y i)) (ε : ℚ)
    (h : ∀ j, |u j - v j| ≤ ε) (i : I) :
    |update x y μ X Y u i - update x y μ X Y v i| ≤ ε := by
  exact step_sup_diff (hv i) h i

/-- Upper bound for sup-norm growth with nonzero divergence. Here 2*defect = dt*div. -/
theorem growth (x y : I) (μ : ℚ) (X Y u : I → ℚ) (i : I)
    (hw : ∀ t ∈ row x y μ X Y i, 0 ≤ t.1)
    (M δ : ℚ) (hm : 0 ≤ M) (hu : ∀ j, |u j| ≤ M)
    (hd : |2 * defect x y X Y i| ≤ δ) :
    |update x y μ X Y u i| ≤ (1 + δ) * M := by
  have const_val (a : ℚ) :
      step (row x y μ X Y i) (fun _ => a) i = (1 - 2*defect x y X Y i)*a := by
    rw [step, List.sum_map_mul_right, ← weightSum, row_sum]
  have hl := step_order hw (u := fun _ => -M) (v := u) (fun j => (abs_le.mp (hu j)).1) i
  have hh := step_order hw (u := u) (v := fun _ => M) (fun j => (abs_le.mp (hu j)).2) i
  rw [const_val, mul_neg] at hl
  rw [const_val] at hh
  have b : 1 - 2*defect x y X Y i ≤ 1 + δ := by linarith [(abs_le.mp hd).1]
  have bound := mul_le_mul_of_nonneg_right b hm
  exact abs_le.mpr ⟨le_trans (neg_le_neg bound) hl, le_trans hh bound⟩

/-- The two face differences of a scaled upper-right corner potential commute. -/
theorem stream_zero (x y : I) (ψ : I → ℚ) (i : I) :
    defect x y (fun j => ψ j - ψ (j-y)) (fun j => ψ (j-x) - ψ j) i = 0 := by
  simp only [defect]
  rw [sub_right_comm i x y]
  ring

theorem run_mass [Fintype I] (x y : I) (μ : ℚ) (X Y u : I → ℚ) (k : ℕ) :
    (∑ i, (update x y μ X Y)^[k] u i) = ∑ i, u i := by
  induction k with
  | zero => rfl
  | succ k ih => rw [Function.iterate_succ_apply', mass, ih]

theorem run_stable (x y : I) (μ : ℚ) (X Y u v : I → ℚ)
    (hv : ∀ i, Valid (row x y μ X Y i)) (ε : ℚ)
    (h : ∀ j, |u j - v j| ≤ ε) (k : ℕ) (i : I) :
    |(update x y μ X Y)^[k] u i - (update x y μ X Y)^[k] v i| ≤ ε := by
  induction k generalizing i with
  | zero => exact h i
  | succ k ih =>
    rw [Function.iterate_succ_apply', Function.iterate_succ_apply']
    exact stable x y μ X Y _ _ hv ε ih i

end CourantKernel.CenteredAD2
