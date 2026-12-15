import CourantKernel.CenteredAD2

namespace CourantKernel.CenteredAD2
open Stencil

example : ∀ (D dt invH a : ℚ) (_ht : 0 ≤ dt) (_hh : 0 ≤ invH)
    (_hp : |a| ≤ 2 * D * invH),
    |a / 2 * invH * dt| ≤ D * invH * invH * dt :=
  @face_bounds

example : ∀ {I : Type*} [AddCommGroup I] (x y : I) (μ : ℚ) (X Y : I → ℚ) (i : I),
    weightSum (row x y μ X Y i) = 1 - 2 * defect x y X Y i :=
  @row_sum

example : ∀ {I : Type*} [AddCommGroup I] (x y : I) (μ : ℚ) (X Y : I → ℚ) (i : I)
    (_hx : ∀ j, |X j| ≤ μ) (_hy : ∀ j, |Y j| ≤ μ)
    (_hc : 4*μ + defect x y X Y i ≤ 1),
    ∀ t ∈ row x y μ X Y i, 0 ≤ t.1 :=
  @row_nonneg

example : ∀ {I : Type*} [AddCommGroup I] (x y : I) (μ : ℚ) (X Y : I → ℚ)
    (_hx : ∀ j, |X j| ≤ μ) (_hy : ∀ j, |Y j| ≤ μ)
    (_ht : 4*μ ≤ 1) (_hd : ∀ j, defect x y X Y j = 0) (i : I),
    Valid (row x y μ X Y i) :=
  @row_valid

example : ∀ {I : Type*} [AddCommGroup I] (x y : I) (μ : ℚ) (X Y u : I → ℚ) (i : I),
    update x y μ X Y u i = u i -
      (flux μ (X i) (u i) (u (i+x)) - flux μ (X (i-x)) (u (i-x)) (u i) +
       (flux μ (Y i) (u i) (u (i+y)) - flux μ (Y (i-y)) (u (i-y)) (u i))) :=
  @flux_form

example : ∀ {I : Type*} [AddCommGroup I] [Fintype I] (x y : I) (μ : ℚ) (X Y u : I → ℚ),
    (∑ i, update x y μ X Y u i) = ∑ i, u i :=
  @mass

example : ∀ {I : Type*} [AddCommGroup I] (x y : I) (μ : ℚ) (X Y u : I → ℚ)
    (_hv : ∀ i, Valid (row x y μ X Y i)) (lo hi : ℚ)
    (_hl : ∀ j, lo ≤ u j) (_hh : ∀ j, u j ≤ hi) (i : I),
    lo ≤ update x y μ X Y u i ∧ update x y μ X Y u i ≤ hi :=
  @range_preserved

example : ∀ {I : Type*} [AddCommGroup I] (x y : I) (μ : ℚ) (X Y u v : I → ℚ)
    (_hv : ∀ i, Valid (row x y μ X Y i)) (ε : ℚ)
    (_h : ∀ j, |u j - v j| ≤ ε) (i : I),
    |update x y μ X Y u i - update x y μ X Y v i| ≤ ε :=
  @stable

example : ∀ {I : Type*} [AddCommGroup I] (x y : I) (μ : ℚ) (X Y u : I → ℚ) (i : I)
    (_hw : ∀ t ∈ row x y μ X Y i, 0 ≤ t.1)
    (M δ : ℚ) (_hm : 0 ≤ M) (_hu : ∀ j, |u j| ≤ M)
    (_hd : |2 * defect x y X Y i| ≤ δ),
    |update x y μ X Y u i| ≤ (1 + δ) * M :=
  @growth

example : ∀ {I : Type*} [AddCommGroup I] (x y : I) (ψ : I → ℚ) (i : I),
    defect x y (fun j => ψ j - ψ (j-y)) (fun j => ψ (j-x) - ψ j) i = 0 :=
  @stream_zero

example : ∀ {I : Type*} [AddCommGroup I] [Fintype I] (x y : I) (μ : ℚ) (X Y u : I → ℚ) (k : ℕ),
    (∑ i, (update x y μ X Y)^[k] u i) = ∑ i, u i :=
  @run_mass

example : ∀ {I : Type*} [AddCommGroup I] (x y : I) (μ : ℚ) (X Y u v : I → ℚ)
    (_hv : ∀ i, Valid (row x y μ X Y i)) (ε : ℚ)
    (_h : ∀ j, |u j - v j| ≤ ε) (k : ℕ) (i : I),
    |(update x y μ X Y)^[k] u i - (update x y μ X Y)^[k] v i| ≤ ε :=
  @run_stable

end CourantKernel.CenteredAD2
