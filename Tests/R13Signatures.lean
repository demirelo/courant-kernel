import CourantKernel.Spectral

namespace CourantKernel.Spectral
open CenteredAD2

example : ∀ {I : Type*} [AddCommGroup I] [Fintype I] (u : I → ℂ),
    inverse (forward u) = u :=
  @reconstruct

example : ∀ {I : Type*} [AddCommGroup I] [Fintype I] (x y : I) (μ a b : ℚ) (c : AddChar I ℂ → ℂ),
    applyRow x y μ a b (inverse c) = inverse (fun χ => symbol x y μ a b χ * c χ) :=
  @diagonal

example : ∀ {I : Type*} [AddCommGroup I] (x y : I) (μ a b : ℚ) (u : I → ℚ),
    (fun i => (update x y μ (fun _ => a) (fun _ => b) u i : ℂ)) =
      applyRow x y μ a b (fun i => u i) :=
  @centered

example : ∀ (z : ℂ) (k : ℕ),
    binaryPower z k = z^k :=
  @binaryPower_eq

example : ∀ {I : Type*} [AddCommGroup I] [Fintype I] (x y : I) (μ a b : ℚ) (k : ℕ) (u : I → ℚ),
    synthesize x y μ a b k u =
      fun i => ((update x y μ (fun _ => a) (fun _ => b))^[k] u i : ℂ) :=
  @synthesize_eq

example : ∀ {I : Type*} [AddCommGroup I] [Fintype I] (x y : I) (μ a b : ℚ) (k : ℕ) (u : I → ℚ),
    ∑ i, synthesize x y μ a b k u i = ∑ i, (u i : ℂ) :=
  @synthesize_mass

end CourantKernel.Spectral
