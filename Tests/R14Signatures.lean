import CourantKernel.Residual
import CourantKernel.WaveFV

namespace CourantKernel.Residual
open Stencil

example : ∀ {I : Type*} [Add I] (s : List (ℚ × I)) (u v : I → ℚ) (i : I) (e : ℚ)
    (_hn : ∀ t ∈ s, 0 ≤ t.1) (_h : ∀ j, |u j - v j| ≤ e),
    |step s u i - step s v i| ≤ weightSum s * e :=
  @row_error

example : ∀ {I : Type*} [Add I] (s : I → List (ℚ × I)) (ρ e : ℚ) (d : ℕ → ℚ)
    (u : I → ℚ) (v : ℕ → I → ℚ) (n : ℕ)
    (_hn : ∀ i, ∀ t ∈ s i, 0 ≤ t.1) (_hρ : ∀ i, weightSum (s i) ≤ ρ)
    (_h0 : ∀ i, |u i - v 0 i| ≤ e)
    (_hd : ∀ k < n, ∀ i, |applyRows s (v k) i - v (k+1) i| ≤ d k) (i : I),
    |(applyRows s)^[n] u i - v n i| ≤ budget ρ e d n :=
  @trajectory

example : ∀ {I : Type*} [Add I] (s : I → List (ℚ × I)) (ρ e r : ℚ) (d : ℕ → ℚ)
    (u out : I → ℚ) (v : ℕ → I → ℚ) (n : ℕ)
    (_hn : ∀ i, ∀ t ∈ s i, 0 ≤ t.1) (_hρ : ∀ i, weightSum (s i) ≤ ρ)
    (_h0 : ∀ i, |u i - v 0 i| ≤ e)
    (_hd : ∀ k < n, ∀ i, |applyRows s (v k) i - v (k+1) i| ≤ d k)
    (_hr : ∀ i, |v n i - out i| ≤ r) (i : I),
    |(applyRows s)^[n] u i - out i| ≤ budget ρ e d n + r :=
  @verified_output

end CourantKernel.Residual

namespace CourantKernel.WaveFV
open PeriodicGrid

example : ∀ (a l r : ℝ), positive a l r + negative a l r = a * (r-l) :=
  @split_jump

example : ∀ (a prev l r next : ℝ),
    positive a prev l + negative a r next + a*(r-l) =
    SignedUpwind.numericalFlux a r next - SignedUpwind.numericalFlux a prev l :=
  @flux_change

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ) (u : State G),
    euler a 0 dt dx u = Minmod.update a dt dx u :=
  @pure_stage

example : ∀ {G : PeriodicGrid} (u v : State G),
    totalVariation (G := G) (fun i => (u i+v i)/2) ≤
      (totalVariation u + totalVariation v)/2 :=
  @tv_average

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ) (_hc : Minmod.CFL a dt dx),
    Harten.TVD (advance (G := G) a 0 dt dx) :=
  @pure_tvd

end CourantKernel.WaveFV
