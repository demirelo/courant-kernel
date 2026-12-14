import CourantKernel.Upwind
import Mathlib.Algebra.Group.Fin.Basic
import Mathlib.Algebra.Order.BigOperators.Group.List
import Mathlib.Logic.Equiv.Fin.Basic

/-!
# Exact rational periodic stencils

A tap is a weight and a periodic offset. At cell `i`, the update samples `i + offset`.
Tap lists can repeat offsets. A list is valid when its weights are nonnegative and sum to one.
The same update works on a finite cyclic group or a product of cyclic groups.
-/

namespace CourantKernel.Stencil

variable {I : Type*}

/-- Sum of the tap weights. -/
def weightSum (s : List (ℚ × I)) : ℚ :=
  (s.map Prod.fst).sum

/-- The tap weights form a convex combination. -/
def Valid (s : List (ℚ × I)) : Prop :=
  (∀ t ∈ s, 0 ≤ t.1) ∧ weightSum s = 1

instance (s : List (ℚ × I)) : Decidable (Valid s) := by
  unfold Valid
  letI := List.decidableBAll (fun t : ℚ × I => 0 ≤ t.1) s
  infer_instance

/-- Apply the stencil once with exact rational arithmetic. -/
def step [Add I] (s : List (ℚ × I)) (u : I → ℚ) (i : I) : ℚ :=
  (s.map fun t => t.1 * u (i + t.2)).sum

theorem step_order [Add I] {s : List (ℚ × I)}
    (hweights : ∀ t ∈ s, 0 ≤ t.1) {u v : I → ℚ}
    (huv : ∀ j, u j ≤ v j) (i : I) : step s u i ≤ step s v i :=
  List.sum_le_sum fun t ht => mul_le_mul_of_nonneg_left (huv (i + t.2)) (hweights t ht)

theorem step_const [Add I] {s : List (ℚ × I)} (hs : Valid s) (c : ℚ) (i : I) :
    step s (fun _ => c) i = c := by
  rw [step, List.sum_map_mul_right, ← weightSum, hs.2, one_mul]

theorem step_range [Add I] {s : List (ℚ × I)} (hs : Valid s)
    {u : I → ℚ} {lo hi : ℚ}
    (hlo : ∀ j, lo ≤ u j) (hhi : ∀ j, u j ≤ hi) (i : I) :
    lo ≤ step s u i ∧ step s u i ≤ hi := by
  constructor
  · simpa only [step_const hs lo i] using
      (step_order hs.1 (u := fun _ => lo) hlo i)
  · simpa only [step_const hs hi i] using
      (step_order hs.1 (v := fun _ => hi) hhi i)

theorem step_nonneg [Add I] {s : List (ℚ × I)} (hs : Valid s)
    {u : I → ℚ} (hu : ∀ j, 0 ≤ u j) (i : I) : 0 ≤ step s u i := by
  simpa only [step_const hs 0 i] using (step_order hs.1 (u := fun _ => 0) hu i)

private theorem sum_step [AddGroup I] [Fintype I]
    (s : List (ℚ × I)) (u : I → ℚ) :
    (∑ i, step s u i) = weightSum s * ∑ i, u i := by
  induction s with
  | nil => simp [step, weightSum]
  | cons t s ih =>
      have hshift : (∑ i, u (i + t.2)) = ∑ i, u i :=
        Equiv.sum_comp (Equiv.addRight t.2) u
      change (∑ i, (t.1 * u (i + t.2) + step s u i)) =
        (t.1 + weightSum s) * ∑ i, u i
      rw [Finset.sum_add_distrib, ← Finset.mul_sum, hshift, ih, add_mul]

theorem step_mass [AddGroup I] [Fintype I] {s : List (ℚ × I)}
    (hs : Valid s) (u : I → ℚ) :
    (∑ i, step s u i) = ∑ i, u i := by
  rw [sum_step, hs.2, one_mul]

private theorem step_sub [Add I] (s : List (ℚ × I)) (u v : I → ℚ) (i : I) :
    step s (fun j => u j - v j) i = step s u i - step s v i := by
  induction s with
  | nil => simp [step]
  | cons t s ih =>
      change t.1 * (u (i + t.2) - v (i + t.2)) + step s (fun j => u j - v j) i =
        (t.1 * u (i + t.2) + step s u i) - (t.1 * v (i + t.2) + step s v i)
      rw [mul_sub, ih, add_sub_add_comm]

theorem step_sup_diff [Add I] {s : List (ℚ × I)} (hs : Valid s)
    {u v : I → ℚ} {bound : ℚ} (h : ∀ j, |u j - v j| ≤ bound) (i : I) :
    |step s u i - step s v i| ≤ bound := by
  rw [← step_sub]
  exact abs_le.mpr (step_range hs (fun j => (abs_le.mp (h j)).1)
    (fun j => (abs_le.mp (h j)).2) i)

/-- Apply the same tap list to a real-valued state. -/
noncomputable def stepReal [Add I] (s : List (ℚ × I)) (u : I → ℝ) (i : I) : ℝ :=
  (s.map fun t => (t.1 : ℝ) * u (i + t.2)).sum

theorem step_cast [Add I] (s : List (ℚ × I)) (u : I → ℚ) (i : I) :
    (step s u i : ℝ) = stepReal s (fun j => (u j : ℝ)) i := by
  induction s with
  | nil => simp [step, stepReal]
  | cons t s ih =>
      change (↑(t.1 * u (i + t.2) + step s u i) : ℝ) =
        (t.1 : ℝ) * (u (i + t.2) : ℝ) + stepReal s (fun j => (u j : ℝ)) i
      rw [Rat.cast_add, Rat.cast_mul, ih]

/-- Flatten a rectangular grid. The second coordinate varies fastest. -/
def rowMajor2D (nx ny : ℕ) : (Fin nx × Fin ny) ≃ Fin (nx * ny) :=
  finProdFinEquiv

/-- Flatten a rectangular grid. The third coordinate varies fastest. -/
def rowMajor3D (nx ny nz : ℕ) : (Fin nx × Fin ny × Fin nz) ≃ Fin (nx * (ny * nz)) :=
  (Equiv.prodCongr (Equiv.refl _) (rowMajor2D ny nz)).trans (rowMajor2D nx (ny * nz))

/-- Apply one step to a stored state, using `index` to select the vector layout. -/
def stepVector [Add I] {n : ℕ} (index : I ≃ Fin n)
    (s : List (ℚ × I)) (values : Vector ℚ n) : Vector ℚ n :=
  Vector.ofFn fun k => step s (fun i => values.get (index i)) (index.symm k)

@[simp]
theorem stepVector_get [Add I] {n : ℕ} (index : I ≃ Fin n)
    (s : List (ℚ × I)) (values : Vector ℚ n) (i : I) :
    (stepVector index s values).get (index i) =
      step s (fun j => values.get (index j)) i := by
  simp [stepVector, Vector.get]

/-- Run a fixed stencil for a given number of steps, storing each completed state once. -/
def run [Add I] {n : ℕ} (index : I ≃ Fin n)
    (s : List (ℚ × I)) : ℕ → Vector ℚ n → Vector ℚ n
  | 0, values => values
  | k + 1, values => run index s k (stepVector index s values)

theorem run_get [Add I] {n : ℕ} (index : I ≃ Fin n) (s : List (ℚ × I))
    (steps : ℕ) (values : Vector ℚ n) (i : I) :
    (run index s steps values).get (index i) =
      ((step s)^[steps] (fun j => values.get (index j))) i := by
  induction steps generalizing values with
  | zero => rfl
  | succ steps ih =>
      rw [run, ih, Function.iterate_succ_apply]
      simp only [stepVector_get]

/-- Rational signed-upwind taps with velocity `a`, time step `dt`, and cell width `dx`. -/
def signedUpwindTaps {G : PeriodicGrid} (a dt dx : ℚ) : List (ℚ × G.Cell) :=
  let c := |a| * dt / dx
  [(1 - c, 0), (c, if 0 ≤ a then -1 else 1)]

theorem signedUpwindTaps_cast {G : PeriodicGrid} (a dt dx : ℚ)
    (hstep : SignedUpwind.StepAdmissible (dt : ℝ) (dx : ℝ))
    (u : G.Cell → ℚ) (i : G.Cell) :
    (step (signedUpwindTaps (G := G) a dt dx) u i : ℝ) =
      SignedUpwind.update (a : ℝ) (dt : ℝ) (dx : ℝ) (fun j => (u j : ℝ)) i := by
  rw [step_cast]
  by_cases ha : 0 ≤ a
  · rw [SignedUpwind.update_of_nonnegativeVelocity a dt dx (Rat.cast_nonneg.mpr ha) hstep]
    simp [stepReal, signedUpwindTaps, ha, SignedUpwind.courant, sub_eq_add_neg]
  · have ha' : (a : ℝ) < 0 := lt_of_not_ge (fun h => ha (Rat.cast_nonneg.mp h))
    rw [SignedUpwind.update_of_negativeVelocity a dt dx ha' hstep]
    simp [stepReal, signedUpwindTaps, ha, SignedUpwind.courant]

end CourantKernel.Stencil
