import CourantKernel.WaveFV

namespace CourantKernel.LimitedWave
open PeriodicGrid
noncomputable section
variable {G : PeriodicGrid}

theorem plan_cfl (a T dx f n : ℝ) (ht : 0 ≤ T) (hx : 0 < dx)
    (hf : f ≤ 1) (hn : 0 < n) (hs : T * (3/2 * |a| / dx) ≤ n*f) :
    Minmod.CFL a (T/n) dx := by
  refine ⟨⟨div_nonneg ht hn.le,hx⟩, ?_⟩
  have h := hs.trans (mul_le_of_le_one_right hn.le hf)
  unfold SignedUpwind.courant
  field_simp at h ⊢
  linarith

def half (c : ℝ) (u : State G) (i : Cell G) :=
  (1-c)/2 * Minmod.slope u i

def advance (a dt dx : ℝ) (u : State G) (i : Cell G) :=
  let h := half (SignedUpwind.courant a dt dx) u
  let l := fun j => u j - h j
  let r := fun j => u j + h j
  u i - dt/dx * (WaveFV.positive a (r (i-1)) (l i) +
    WaveFV.negative a (r i) (l (i+1)) + a * (r i - l i))

def coeff (a c : ℝ) : Harten.Coefficients G where
  C := fun u j => if 0 ≤ a then 0 else c*(1-(1-c)*Minmod.slopeJumpRatio u j)
  D := fun u j => if 0 ≤ a then c*(1+(1-c)*Minmod.slopeJumpRatio u j) else 0

theorem realizes (a dt dx : ℝ) :
    Harten.Realizes (advance (G := G) a dt dx)
      (coeff a (SignedUpwind.courant a dt dx)) := by
  intro u i
  simp only [advance, WaveFV.flux_change, SignedUpwind.numericalFlux,
    Harten.Coefficients.incrementalUpdate, coeff, half]
  by_cases ha : 0 ≤ a
  · have h := Minmod.slopeJumpRatio_mul_forwardDifference u (i-1)
    simp only [forwardDifference, sub_add_cancel] at h
    simp only [if_pos ha, SignedUpwind.courant, abs_of_nonneg ha, forwardDifference,
      sub_add_cancel]
    rw [mul_assoc (_ * dt / dx) _ (u _ - u _), add_mul, mul_assoc _ (Minmod.slopeJumpRatio _ _) _, h]
    ring
  · have h := Minmod.slopeJumpRatio_mul_forwardDifference u i
    simp only [forwardDifference] at h
    simp only [if_neg ha, SignedUpwind.courant, abs_of_neg (lt_of_not_ge ha), forwardDifference]
    rw [mul_assoc (_ * dt / dx) _ (u _ - u _), sub_mul, mul_assoc _ (Minmod.slopeJumpRatio _ _) _, h]
    ring

private theorem bound (c r : ℝ) (hc : 0 ≤ c) (hu : c ≤ 1)
    (hl : -(1/2) ≤ r) (hr : r ≤ 1/2) :
    0 ≤ c*(1+(1-c)*r) ∧ c*(1+(1-c)*r) ≤ 1 := by
  have t := mul_nonneg hc (sub_nonneg.mpr hu)
  constructor
  · nlinarith [mul_le_mul_of_nonneg_left hl t]
  · nlinarith [mul_le_mul_of_nonneg_left hr t]

theorem admissible (a c : ℝ) (hc : 0 ≤ c) (hu : c ≤ 1) :
    Harten.Admissible (coeff (G := G) a c) := by
  have all (u : State G) (j : Cell G) :
      (0 ≤ c*(1+(1-c)*Minmod.slopeJumpRatio u j) ∧ c*(1+(1-c)*Minmod.slopeJumpRatio u j) ≤ 1) ∧
      (0 ≤ c*(1-(1-c)*Minmod.slopeJumpRatio u j) ∧ c*(1-(1-c)*Minmod.slopeJumpRatio u j) ≤ 1) := by
    obtain ⟨l,r⟩ := Minmod.slopeJumpRatio_bounds u j
    have p := bound c _ hc hu l r
    have m := bound c (-Minmod.slopeJumpRatio u j) hc hu (by linarith) (by linarith)
    simp only [mul_neg, ← sub_eq_add_neg] at m
    exact And.intro p m
  constructor
  · intro u j
    simp only [coeff]
    split
    · exact le_rfl
    · exact (all u j).2.1
  · intro u j
    simp only [coeff]
    split
    · exact (all u j).1.1
    · exact le_rfl
  · intro u j
    by_cases h : 0 ≤ a
    · simpa [coeff,h] using (all u j).1.2
    · simpa [coeff,h] using (all u j).2.2

theorem tvd (a dt dx : ℝ) (h : SignedUpwind.CFL a dt dx) :
    Harten.TVD (advance (G := G) a dt dx) := by
  have cert : Harten.Certificate (advance (G := G) a dt dx) :=
    ⟨_, realizes a dt dx, admissible a _ (SignedUpwind.courant_nonnegative a dt dx h.1) h.2⟩
  exact cert.tvd

theorem mass (a dt dx : ℝ) :
    GridOperator.MassPreserving (advance (G := G) a dt dx) := by
  intro u
  let h := half (SignedUpwind.courant a dt dx) u
  let f := fun i => SignedUpwind.numericalFlux a (u i + h i) (u (i+1) - h (i+1))
  have flux (i : Cell G) : advance a dt dx u i = u i - dt/dx * (f i - f (i-1)) := by
    simp only [advance, WaveFV.flux_change, f, h, sub_add_cancel]
  simp only [GridOperator.mass, flux]
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, Finset.sum_sub_distrib]
  have shift : (∑ j, f (j-1)) = ∑ j, f j := by
    simpa [sub_eq_add_neg] using sum_cyclicShift f (-1 : Cell G)
  rw [shift]
  ring

end
end CourantKernel.LimitedWave
