import CourantKernel.Pulse

namespace CourantKernel.Pulse.Deployment
open PeriodicGrid

private def grid : PeriodicGrid := ⟨64, by decide⟩

private noncomputable def dx : ℝ := 1 / 64
private noncomputable def exactStep : ℝ := 2 / 143

-- This rational equals the stored binary64 step interpreted as a real number.
private noncomputable def storedStep : ℝ := 8062388144103825 / 576460752303423488
private noncomputable def storedCourant : ℝ := 8062388144103825 / 9007199254740992

private theorem exact_cfl (a : ℝ) (ha : a = 1 ∨ a = -1) :
    SignedUpwind.CFL a exactStep dx := by
  rcases ha with rfl | rfl <;>
    norm_num [SignedUpwind.CFL, SignedUpwind.StepAdmissible, SignedUpwind.courant, exactStep, dx]

private theorem stored_courant (a : ℝ) (ha : a = 1 ∨ a = -1) :
    SignedUpwind.courant a storedStep dx = storedCourant := by
  rcases ha with rfl | rfl <;> norm_num [SignedUpwind.courant, storedStep, dx, storedCourant]

private theorem stored_cfl (a : ℝ) (ha : a = 1 ∨ a = -1) :
    SignedUpwind.CFL a storedStep dx := by
  refine ⟨?_, ?_⟩
  · norm_num [SignedUpwind.StepAdmissible, storedStep, dx]
  · rw [stored_courant a ha]
    norm_num [storedCourant]

-- Apply the exact-real update in both directions for the deployment step count.
example (a : ℝ) (ha : a = 1 ∨ a = -1) (u : State grid) :
    GridOperator.mass (iterate a exactStep dx 143 u) = GridOperator.mass u ∧
    totalVariation (iterate a exactStep dx 143 u) ≤ totalVariation u :=
  ⟨iterate_mass a exactStep dx 143 u, iterate_tvd a exactStep dx (exact_cfl a ha) 143 u⟩

-- The stored step also satisfies the real theorem's hypotheses. The Float replay
-- checks the binary64 execution separately.
example (a : ℝ) (ha : a = 1 ∨ a = -1) (u : State grid) :
    GridOperator.mass (iterate a storedStep dx 143 u) = GridOperator.mass u ∧
    totalVariation (iterate a storedStep dx 143 u) ≤ totalVariation u :=
  ⟨iterate_mass a storedStep dx 143 u, iterate_tvd a storedStep dx (stored_cfl a ha) 143 u⟩

end CourantKernel.Pulse.Deployment
