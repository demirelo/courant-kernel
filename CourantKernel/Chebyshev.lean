import CourantKernel.Residual
import Mathlib.Algebra.Module.Pi
import Mathlib.Algebra.Module.BigOperators

/-! One-step defect for the actual (possibly rounded) basis, over rationals.
The maximum retained degree is n+1. The last outward half-step is discarded. -/
namespace CourantKernel.Chebyshev
variable {I : Type*}

def operator [Add I] (s : I → List (ℚ × I)) : (I → ℚ) →ₗ[ℚ] (I → ℚ) where
  toFun := Residual.applyRows s
  map_add' u v := by
    funext i
    simp only [Residual.applyRows, Pi.add_apply]
    induction s i with
    | nil => simp [Stencil.step]
    | cons t l ih =>
      simp only [Stencil.step, List.map_cons, List.sum_cons] at ih ⊢
      rw [ih, Pi.add_apply, mul_add]
      ring
  map_smul' c u := by
    funext i
    simp only [Residual.applyRows, RingHom.id_apply, Pi.smul_apply, smul_eq_mul]
    induction s i with
    | nil => simp [Stencil.step]
    | cons t l ih =>
      simp only [Stencil.step, List.map_cons, List.sum_cons] at ih ⊢
      rw [ih, Pi.smul_apply, smul_eq_mul]
      ring

def mix (n : ℕ) (b : ℚ) (c : ℕ → ℚ) (v : ℕ → I → ℚ) : I → ℚ :=
  (fun _ => b) + c 0 • v 0 + ∑ j ∈ Finset.range (n+1), c (j+1) • v (j+1)

def transport (n : ℕ) (b : ℚ) (c : ℕ → ℚ) (v : ℕ → I → ℚ) (i : I) : ℚ :=
  b + c 0 * v 1 i +
    (∑ j ∈ Finset.range n, c (j+1) / 2 * (v j i + v (j+2) i)) +
    c (n+1) / 2 * v n i

def localDefect (A : (I → ℚ) →ₗ[ℚ] (I → ℚ)) (v : ℕ → I → ℚ) (j : ℕ) (i : I) :=
  v (j+2) i - 2 * A (v (j+1)) i + v j i

theorem defect (A : (I → ℚ) →ₗ[ℚ] (I → ℚ)) (n : ℕ) (b : ℚ) (c : ℕ → ℚ)
    (v : ℕ → I → ℚ) (i : I) :
    A (mix n b c v) i - transport n b c v i =
      (A (fun _ => b) i - b) + c (n+1) / 2 * v (n+2) i -
      c 0 * (v 1 i - A (v 0) i) -
      ∑ j ∈ Finset.range (n+1), c (j+1) / 2 * localDefect A v j i := by
  have aux : (∑ j ∈ Finset.range n, c (j+1) / 2 * localDefect A v j i) =
      (∑ j ∈ Finset.range n, c (j+1) / 2 * (v j i + v (j+2) i)) -
      ∑ j ∈ Finset.range n, c (j+1) * A (v (j+1)) i := by
    rw [← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro j _
    unfold localDefect
    ring
  simp only [mix, transport, map_add, map_smul, map_sum, Pi.add_apply,
    Pi.smul_apply, smul_eq_mul, Finset.sum_apply, Finset.sum_range_succ, aux]
  unfold localDefect
  ring

end CourantKernel.Chebyshev
