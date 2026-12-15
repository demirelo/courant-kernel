import CourantKernel.Minmod

/-! Real arithmetic transcription of the periodic scalar wave stages in fv1_spatial.h. -/
namespace CourantKernel.WaveFV
open PeriodicGrid
noncomputable section
variable {G : PeriodicGrid}

def positive (a l r : ℝ) := max a 0 * (r-l)
def negative (a l r : ℝ) := min a 0 * (r-l)

theorem split_jump (a l r : ℝ) : positive a l r + negative a l r = a * (r-l) := by
  rw [positive, negative, ← add_mul, max_add_min, add_zero]

def diffusion (d dx : ℝ) (u : State G) (i : Cell G) :=
  d * ((u (i+1) - u i) / dx)

def euler (a d dt dx : ℝ) (u : State G) (i : Cell G) :=
  let l := Minmod.leftReconstruction u
  let r := Minmod.rightReconstruction u
  u i - dt/dx * (positive a (r (i-1)) (l i) + negative a (r i) (l (i+1)) +
    a * (r i - l i) - (diffusion d dx u i - diffusion d dx u (i-1)))

def advance (a d dt dx : ℝ) (u : State G) (i : Cell G) :=
  (1/2)*u i + (1/2)*euler a d dt dx (euler a d dt dx u) i

theorem flux_change (a prev l r next : ℝ) :
    positive a prev l + negative a r next + a*(r-l) =
    SignedUpwind.numericalFlux a r next - SignedUpwind.numericalFlux a prev l := by
  by_cases ha : 0 ≤ a
  · simp only [positive, negative, SignedUpwind.numericalFlux, max_eq_left ha,
      min_eq_right ha, if_pos ha]
    ring
  · have h := le_of_not_ge ha
    simp only [positive, negative, SignedUpwind.numericalFlux, max_eq_right h,
      min_eq_left h, if_neg ha]
    ring

theorem pure_stage (a dt dx : ℝ) (u : State G) :
    euler a 0 dt dx u = Minmod.update a dt dx u := by
  funext i
  simp only [euler, flux_change, diffusion, zero_mul, Minmod.update, Minmod.spatialOperator,
    Minmod.numericalFlux, Minmod.leftInterfaceState, Minmod.rightInterfaceState,
    sub_add_cancel]
  ring

theorem tv_average (u v : State G) :
    totalVariation (G := G) (fun i => (u i+v i)/2) ≤
      (totalVariation u + totalVariation v)/2 := by
  unfold totalVariation
  rw [← Finset.sum_add_distrib, div_eq_mul_inv, Finset.sum_mul]
  apply Finset.sum_le_sum
  intro i _
  simp only [forwardDifference]
  rw [show (u (i+1)+v (i+1))/2 - (u i+v i)/2 =
      ((u (i+1)-u i)+(v (i+1)-v i))/2 by ring, abs_div, abs_of_pos (by norm_num : (0:ℝ)<2)]
  rw [← div_eq_mul_inv]
  exact div_le_div_of_nonneg_right (abs_add_le _ _) (by norm_num)

theorem pure_tvd (a dt dx : ℝ) (hc : Minmod.CFL a dt dx) :
    Harten.TVD (advance (G := G) a 0 dt dx) := by
  intro u
  unfold advance
  simp only [pure_stage]
  have t := Minmod.update_tvd (G := G) a dt dx hc
  have avg : ∀ (u v : State G), (fun i => (1/2)*u i + (1/2)*v i) =
      fun i => (u i+v i)/2 := by intros; funext; ring
  rw [avg]
  refine (tv_average _ _).trans ?_
  linarith [t u, t (Minmod.update a dt dx u)]

end
end CourantKernel.WaveFV
