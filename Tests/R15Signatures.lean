import CourantKernel.LimitedWave
import CourantKernel.Chebyshev

namespace CourantKernel.LimitedWave
open PeriodicGrid

example : ∀ (a T dx f n : ℝ) (_ht : 0 ≤ T) (_hx : 0 < dx)
    (_hf : f ≤ 1) (_hn : 0 < n) (_hs : T * (3/2 * |a| / dx) ≤ n*f),
    Minmod.CFL a (T/n) dx :=
  @plan_cfl

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ),
    Harten.Realizes (advance (G := G) a dt dx)
      (coeff a (SignedUpwind.courant a dt dx)) :=
  @realizes

example : ∀ {G : PeriodicGrid} (a c : ℝ) (_hc : 0 ≤ c) (_hu : c ≤ 1),
    Harten.Admissible (coeff (G := G) a c) :=
  @admissible

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ) (_h : SignedUpwind.CFL a dt dx),
    Harten.TVD (advance (G := G) a dt dx) :=
  @tvd

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ),
    GridOperator.MassPreserving (advance (G := G) a dt dx) :=
  @mass

end CourantKernel.LimitedWave

namespace CourantKernel.Chebyshev

example : ∀ {I : Type*} (A : (I → ℚ) →ₗ[ℚ] (I → ℚ)) (n : ℕ) (b : ℚ) (c : ℕ → ℚ)
    (v : ℕ → I → ℚ) (i : I),
    A (mix n b c v) i - transport n b c v i =
      (A (fun _ => b) i - b) + c (n+1) / 2 * v (n+2) i -
      c 0 * (v 1 i - A (v 0) i) -
      ∑ j ∈ Finset.range (n+1), c (j+1) / 2 * localDefect A v j i :=
  @defect

end CourantKernel.Chebyshev
