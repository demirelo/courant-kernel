import CourantKernel.Stencil

/-!
# Frozen convolutional surrogates on periodic grids

The activation applies after each convolution. ReLU preserves the contraction
bound. It can change mass for signed data, so the mass theorem states its
extra hypothesis explicitly.
-/

namespace CourantKernel.Surrogate

open Stencil

variable {I : Type*}

structure Layer (I : Type*) where
  taps : List (ℚ × I)
  relu : Bool

def Valid (net : List (Layer I)) : Prop :=
  ∀ layer ∈ net, Stencil.Valid layer.taps

instance (net : List (Layer I)) : Decidable (Valid net) := by
  unfold Valid
  infer_instance

def activate (relu : Bool) (x : ℚ) : ℚ := if relu then max 0 x else x

def predict [Add I] (net : List (Layer I)) (u : I → ℚ) : I → ℚ :=
  net.foldl (fun v layer i => activate layer.relu (step layer.taps v i)) u

/-- Evaluate each convolution once per cell and layer. -/
def evaluate [Add I] {n : ℕ} (layout : I ≃ Fin n) (net : List (Layer I))
    (x : Vector ℚ n) : Vector ℚ n :=
  net.foldl (fun v layer => (stepVector layout layer.taps v).map (activate layer.relu)) x

theorem evaluate_get [Add I] {n : ℕ} (layout : I ≃ Fin n) (net : List (Layer I))
    (x : Vector ℚ n) (i : I) :
    (evaluate layout net x).get (layout i) = predict net (fun j => x.get (layout j)) i := by
  induction net generalizing x with
  | nil => rfl
  | cons l ls ih =>
    simp only [evaluate, predict, List.foldl_cons] at *
    rw [ih]
    simp [Vector.get, stepVector]

private theorem activate_diff (b : Bool) (x y : ℚ) : |activate b x - activate b y| ≤ |x - y| := by
  cases b
  · exact le_rfl
  · simp only [activate, if_true]
    rcases le_total 0 x with hx | hx <;> rcases le_total 0 y with hy | hy <;>
      simp [hx, hy, abs_of_nonneg, abs_of_nonpos] <;>
      grind [abs_le, le_abs_self, neg_le_abs]

/-- A perturbation of size ε cannot grow through any number of valid layers. -/
theorem predict_stable [Add I] {net : List (Layer I)} (h : Valid net)
    {u v : I → ℚ} {ε : ℚ} (huv : ∀ j, |u j - v j| ≤ ε) (i : I) :
    |predict net u i - predict net v i| ≤ ε := by
  induction net generalizing u v with
  | nil => exact huv i
  | cons l ls ih =>
    apply ih (fun t ht => h t (List.mem_cons_of_mem _ ht))
    exact fun j => (activate_diff l.relu _ _).trans
      (step_sup_diff (h l (by simp)) huv j)

/-- All layers preserve any input interval whose upper endpoint is nonnegative. -/
theorem predict_range [Add I] {net : List (Layer I)} (h : Valid net)
    {u : I → ℚ} {lo hi : ℚ} (hz : 0 ≤ hi)
    (hl : ∀ j, lo ≤ u j) (hh : ∀ j, u j ≤ hi) (i : I) :
    lo ≤ predict net u i ∧ predict net u i ≤ hi := by
  induction net generalizing u with
  | nil => exact ⟨hl i, hh i⟩
  | cons l ls ih =>
    have hr := step_range (h l (by simp)) hl hh
    apply ih (fun t ht => h t (List.mem_cons_of_mem _ ht))
    · intro j
      simp only [activate]
      split
      · exact (hr j).1.trans (le_max_right _ _)
      · exact (hr j).1
    · intro j
      simp only [activate]
      split
      · exact max_le hz (hr j).2
      · exact (hr j).2

/-- Linear layers preserve every interval, including strictly negative ones. -/
theorem predict_range_linear [Add I] {net : List (Layer I)} (h : Valid net)
    (linear : ∀ l ∈ net, l.relu = false) {u : I → ℚ} {lo hi : ℚ}
    (hl : ∀ j, lo ≤ u j) (hh : ∀ j, u j ≤ hi) (i : I) :
    lo ≤ predict net u i ∧ predict net u i ≤ hi := by
  induction net generalizing u with
  | nil => exact ⟨hl i, hh i⟩
  | cons l ls ih =>
    have hr := step_range (h l (by simp)) hl hh
    have ht := ih (fun t ht => h t (List.mem_cons_of_mem _ ht))
      (fun t ht => linear t (List.mem_cons_of_mem _ ht)) (fun j => (hr j).1) (fun j => (hr j).2)
    simpa only [predict, List.foldl_cons, linear l (by simp), activate, Bool.false_eq_true,
      if_false] using ht

/-- Without rectification the stack preserves mass for arbitrary signed inputs. -/
theorem predict_mass [AddGroup I] [Fintype I] {net : List (Layer I)} (h : Valid net)
    (linear : ∀ l ∈ net, l.relu = false) (u : I → ℚ) :
    (∑ i, predict net u i) = ∑ i, u i := by
  induction net generalizing u with
  | nil => rfl
  | cons l ls ih =>
    have hl := linear l (by simp)
    have ht := ih (fun t ht => h t (List.mem_cons_of_mem _ ht))
      (fun t ht => linear t (List.mem_cons_of_mem _ ht)) (step l.taps u)
    simpa only [predict, List.foldl_cons, hl, activate, Bool.false_eq_true, if_false] using
      ht.trans (step_mass (h l (by simp)) u)

/-- Nonnegative physical fields retain their mass even through ReLU. -/
theorem predict_mass_nonneg [AddGroup I] [Fintype I] {net : List (Layer I)} (h : Valid net)
    {u : I → ℚ} (hu : ∀ i, 0 ≤ u i) : (∑ i, predict net u i) = ∑ i, u i := by
  induction net generalizing u with
  | nil => rfl
  | cons l ls ih =>
    have hv := h l (by simp)
    have he : (fun i => activate l.relu (step l.taps u i)) = step l.taps u := by
      funext i
      simp [activate, max_eq_right (step_nonneg hv hu i)]
    change (∑ i, predict ls (fun j => activate l.relu (step l.taps u j)) i) = _
    rw [he, ih (fun t ht => h t (List.mem_cons_of_mem _ ht)) (step_nonneg hv hu), step_mass hv]

/-- If a reference trajectory has defect at most δ per prediction, the
rollout error grows by at most nδ above its initial error. -/
theorem rollout_error [Add I] {net : List (Layer I)} (h : Valid net)
    (v : I → ℚ) (w : ℕ → I → ℚ) (ε δ : ℚ)
    (hi : ∀ j, |v j - w 0 j| ≤ ε)
    (hd : ∀ k j, |predict net (w k) j - w (k+1) j| ≤ δ)
    (n : ℕ) (i : I) : |(predict net)^[n] v i - w n i| ≤ ε + n * δ := by
  induction n generalizing i with
  | zero => simpa using hi i
  | succ n ih =>
    rw [Function.iterate_succ_apply', Nat.cast_succ, add_mul, one_mul, ← add_assoc]
    exact (abs_sub_le _ (predict net (w n) i) _).trans (add_le_add (predict_stable h ih i) (hd n i))

end CourantKernel.Surrogate
