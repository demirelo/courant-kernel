import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-!
# Lanyon linear-advection component calibration

Exact real-valued component transcriptions from `lanyonai/AdvectionDiffusion` commit
`3d19be11e101121d8187230977f5a5aeba0daefe`, `proofs/linear_advection_1d.lean`, blob
`df748b9f7f19c5e66d8ea5f7371ca00609af2ad5`: physical flux lines 24–30, waves
156–172, speeds 240–250, fluctuations 264–278, flux jump/sum 310–332, source conservation
theorem 340–364, reconstructions 377–403, and linearity theorems 429–458.

These declarations prove component identities over `ℝ`. They do not claim a fully discrete
conservation result, generated-driver equivalence, C conformance, or IEEE-754 correspondence.
-/

namespace CourantKernel.Lanyon.LinearAdvection1D

noncomputable section

def physicalFlux (a u : ℝ) : ℝ := a * u

def wave1 (a uL uR : ℝ) : ℝ :=
  ((1 : ℝ) / 2) * ((uR - uL) - ((a * uR - a * uL) / |a|))

def wave2 (a uL uR : ℝ) : ℝ :=
  ((1 : ℝ) / 2) * ((uR - uL) + ((a * uR - a * uL) / |a|))

def speed1 (a : ℝ) : ℝ := -|a|

def speed2 (a : ℝ) : ℝ := |a|

def leftFluctuation (a uL uR : ℝ) : ℝ :=
  wave1 a uL uR * min (speed1 a) 0 + wave2 a uL uR * min (speed2 a) 0

def rightFluctuation (a uL uR : ℝ) : ℝ :=
  wave1 a uL uR * max (speed1 a) 0 + wave2 a uL uR * max (speed2 a) 0

def fluxJump (a uL uR : ℝ) : ℝ := physicalFlux a uR - physicalFlux a uL

def minmod (x y : ℝ) : ℝ := max 0 (min x y) + min 0 (max x y)

def leftReconstruction (uL u uR : ℝ) : ℝ :=
  u - ((1 : ℝ) / 2) * minmod (u - uL) (uR - u)

def rightReconstruction (uL u uR : ℝ) : ℝ :=
  u + ((1 : ℝ) / 2) * minmod (u - uL) (uR - u)

/-- The source flux-jump/fluctuation identity on its published nonzero-speed domain. -/
theorem fluxJump_eq_fluctuationSum (a uL uR : ℝ) (ha : a ≠ 0) :
    fluxJump a uL uR =
      leftFluctuation a uL uR + rightFluctuation a uL uR := by
  have h_abs : 0 < |a| := abs_pos.mpr ha
  simp only [fluxJump, physicalFlux, leftFluctuation, rightFluctuation,
    wave1, wave2, speed1, speed2]
  rw [min_eq_left (le_of_lt (neg_lt_zero.mpr h_abs)),
    min_eq_right (le_of_lt h_abs), max_eq_right (le_of_lt (neg_lt_zero.mpr h_abs)),
    max_eq_left (le_of_lt h_abs)]
  field_simp
  ring

/-- The two published symmetric-linear-data reconstruction identities, retained together. -/
theorem minmod_reconstruction_linearity (u d : ℝ) :
    leftReconstruction (u - d) u (u + d) =
        u - ((1 : ℝ) / 2) * d ∧
      rightReconstruction (u - d) u (u + d) =
        u + ((1 : ℝ) / 2) * d := by
  constructor <;> simp [leftReconstruction, rightReconstruction, minmod]

end

end CourantKernel.Lanyon.LinearAdvection1D
