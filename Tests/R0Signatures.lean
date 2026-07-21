import CertifiedNumerics.Lanyon.LinearAdvection1D

open CertifiedNumerics.Lanyon.LinearAdvection1D

noncomputable section

-- The R0 component map is pinned at both type and body level.
example : ℝ → ℝ → ℝ := physicalFlux
example : ℝ → ℝ → ℝ → ℝ := wave1
example : ℝ → ℝ → ℝ → ℝ := wave2
example : ℝ → ℝ := speed1
example : ℝ → ℝ := speed2
example : ℝ → ℝ → ℝ → ℝ := leftFluctuation
example : ℝ → ℝ → ℝ → ℝ := rightFluctuation
example : ℝ → ℝ → ℝ → ℝ := fluxJump
example : ℝ → ℝ → ℝ := minmod
example : ℝ → ℝ → ℝ → ℝ := leftReconstruction
example : ℝ → ℝ → ℝ → ℝ := rightReconstruction

example (a u : ℝ) : physicalFlux a u = a * u := rfl
example (a uL uR : ℝ) :
    wave1 a uL uR = ((1 : ℝ) / 2) * ((uR - uL) - ((a * uR - a * uL) / |a|)) := rfl
example (a uL uR : ℝ) :
    wave2 a uL uR = ((1 : ℝ) / 2) * ((uR - uL) + ((a * uR - a * uL) / |a|)) := rfl
example (a : ℝ) : speed1 a = -|a| := rfl
example (a : ℝ) : speed2 a = |a| := rfl
example (a uL uR : ℝ) : fluxJump a uL uR = physicalFlux a uR - physicalFlux a uL := rfl
example (x y : ℝ) : minmod x y = max 0 (min x y) + min 0 (max x y) := rfl
example (uL u uR : ℝ) :
    leftReconstruction uL u uR = u - ((1 : ℝ) / 2) * minmod (u - uL) (uR - u) := rfl
example (uL u uR : ℝ) :
    rightReconstruction uL u uR = u + ((1 : ℝ) / 2) * minmod (u - uL) (uR - u) := rfl

example : ∀ (a uL uR : ℝ), a ≠ 0 →
    fluxJump a uL uR = leftFluctuation a uL uR + rightFluctuation a uL uR :=
  @fluxJump_eq_fluctuationSum

example : ∀ (u d : ℝ),
    leftReconstruction (u - d) u (u + d) = u - ((1 : ℝ) / 2) * d ∧
      rightReconstruction (u - d) u (u + d) = u + ((1 : ℝ) / 2) * d :=
  @minmod_reconstruction_linearity
