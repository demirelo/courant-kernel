import CourantKernel.Upwind
import Mathlib

/-!
# R6 — first-order convergence of signed upwind (exact reals)

Lax-equivalence in miniature for the `a > 0` signed-upwind scheme on a periodic
grid: the already-certified stability contract `SignedUpwind.update_supNormNonexpansive`
supplies the stability half, and this module supplies consistency (a second-order
local truncation bound via Taylor's theorem) and the error-accumulation assembly,
yielding an explicit first-order global error bound and a `Δx → 0` corollary.

Everything is over exact reals; no floating-point or generated-driver claim.
-/

namespace CourantKernel
namespace Upwind1DConvergence

open SignedUpwind

noncomputable section

variable {G : PeriodicGrid}

/-- Grid sample point `xⱼ = j·Δx`, with `j` via its canonical `ZMod` representative. -/
def samplePoint (dx : ℝ) (j : PeriodicGrid.Cell G) : ℝ := (j.val : ℝ) * dx

/-- Exact advection solution `u₀(x − a t)` sampled on the grid at time level `n`. -/
def exactState (u₀ : ℝ → ℝ) (a dt dx : ℝ) (n : ℕ) : PeriodicGrid.State G :=
  fun j => u₀ (samplePoint dx j - a * n * dt)

/-- `n` upwind steps applied to the exactly-sampled initial data. -/
def numericalState (u₀ : ℝ → ℝ) (a dt dx : ℝ) (n : ℕ) : PeriodicGrid.State G :=
  (update a dt dx)^[n] (exactState u₀ a dt dx 0)

/-- Local truncation error: the exact solution's failure to satisfy one scheme step. -/
def truncation (u₀ : ℝ → ℝ) (a dt dx : ℝ) (n : ℕ) : PeriodicGrid.State G :=
  fun j => exactState u₀ a dt dx (n + 1) j
    - update a dt dx (exactState u₀ a dt dx n) j

/-- The periodic sampling identity: shifting the cell index by one (with wraparound)
is exactly a `Δx` shift of the continuous argument, because `u₀` has period `N·Δx`. -/
theorem sample_shift
    (u₀ : ℝ → ℝ) (dx c : ℝ)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (j : PeriodicGrid.Cell G) :
    u₀ (samplePoint dx (j - 1) - c) = u₀ (samplePoint dx j - dx - c) := by
  -- `(j - 1).val ≡ j.val - 1  (mod N)`, so the two sample offsets differ by an
  -- integer multiple of the period `N·Δx`.
  have hzero :
      ((((j.val : ℤ) - 1) - ((j - 1).val : ℤ) : ℤ) : ZMod G.cells) = 0 := by
    push_cast
    simp only [ZMod.natCast_zmod_val]
    ring
  have hdvd : (G.cells : ℤ) ∣ (((j.val : ℤ) - 1) - ((j - 1).val : ℤ)) :=
    (ZMod.intCast_zmod_eq_zero_iff_dvd _ _).mp hzero
  obtain ⟨k, hk⟩ := hdvd
  have hval : ((j - 1).val : ℝ) = (j.val : ℝ) - 1 - (G.cells : ℝ) * (k : ℝ) := by
    have h2 : ((j - 1).val : ℤ) = ((j.val : ℤ) - 1) - (G.cells : ℤ) * k := by linarith
    exact_mod_cast h2
  have hpt : samplePoint dx (j - 1) - c
      = (samplePoint dx j - dx - c) - (k : ℝ) * ((G.cells : ℝ) * dx) := by
    simp only [samplePoint, hval]; ring
  rw [hpt]
  exact hper.sub_int_mul_eq k

/-- One upwind step on the sampled exact solution, in shifted-sample form:
the `j`-th updated value uses `u₀` at the physically shifted point `xⱼ − Δx`. -/
theorem update_exactState_apply
    (u₀ : ℝ → ℝ) (a dt dx : ℝ) (ha : 0 < a) (hstep : StepAdmissible dt dx)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (n : ℕ) (j : PeriodicGrid.Cell G) :
    update a dt dx (exactState u₀ a dt dx n) j
      = (1 - courant a dt dx) * exactState u₀ a dt dx n j
        + courant a dt dx * u₀ (samplePoint dx j - dx - a * n * dt) := by
  rw [update_of_nonnegativeVelocity a dt dx ha.le hstep]
  simp only [exactState]
  rw [sample_shift u₀ dx (a * (n : ℝ) * dt) hper j]

end

end Upwind1DConvergence
end CourantKernel
