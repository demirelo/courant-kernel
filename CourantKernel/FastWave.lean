import CourantKernel.WaveSystems
import Mathlib.Analysis.Real.Sqrt

/-! Exact ordered-arithmetic tests for a bound on the supplied MHD fast root. -/
namespace CourantKernel.FastWave

noncomputable section

/-- `aSq` is the squared sound speed, `bSq` the squared Alfvén speed, and
`bNormalSq` its squared normal component. -/
def discriminant (aSq bSq bNormalSq : ℝ) : ℝ :=
  (aSq + bSq) ^ 2 - 4 * (aSq * bNormalSq)

def fastRoot (aSq bSq bNormalSq : ℝ) : ℝ :=
  Real.sqrt ((aSq + bSq + Real.sqrt (discriminant aSq bSq bNormalSq)) / 2)

/-- The sign, fast-branch and polynomial tests for a candidate `t`. -/
def rootTests (aSq bSq bNormalSq t : ℝ) : Prop :=
  0 ≤ t ∧ aSq + bSq ≤ 2 * t ^ 2 ∧
    0 ≤ t ^ 4 - (aSq + bSq) * t ^ 2 + aSq * bNormalSq

theorem discriminant_nonneg {aSq bSq bNormalSq : ℝ}
    (ha : 0 ≤ aSq) (hNormal : bNormalSq ≤ bSq) :
    0 ≤ discriminant aSq bSq bNormalSq := by
  have h := mul_nonneg ha (sub_nonneg.mpr hNormal)
  unfold discriminant
  nlinarith only [h, sq_nonneg (aSq - bSq)]

private theorem sqrt_le_iff_of_nonneg {x y : ℝ} (hx : 0 ≤ x) :
    Real.sqrt x ≤ y ↔ 0 ≤ y ∧ x ≤ y ^ 2 := by
  have hs := Real.sqrt_nonneg x
  constructor
  · intro h
    have hy := hs.trans h
    exact ⟨hy, Real.sq_sqrt hx ▸ (sq_le_sq₀ hs hy).2 h⟩
  · rintro ⟨hy, h⟩
    exact (Real.sqrt_le_left hy).2 h

/-- Both square-root inequalities reduce to sign tests and a polynomial test. -/
theorem fastRoot_le_iff {aSq bSq bNormalSq t : ℝ}
    (ha : 0 ≤ aSq) (hNormalNonneg : 0 ≤ bNormalSq) (hNormal : bNormalSq ≤ bSq) :
    fastRoot aSq bSq bNormalSq ≤ t ↔ rootTests aSq bSq bNormalSq t := by
  have hRadicand : 0 ≤ (aSq + bSq + Real.sqrt (discriminant aSq bSq bNormalSq)) / 2 := by
    linarith only [ha, hNormalNonneg, hNormal, Real.sqrt_nonneg (discriminant aSq bSq bNormalSq)]
  unfold fastRoot rootTests
  rw [sqrt_le_iff_of_nonneg hRadicand]
  refine and_congr_right fun _ => ?_
  have hShift : (aSq + bSq + Real.sqrt (discriminant aSq bSq bNormalSq)) / 2 ≤ t ^ 2 ↔
      Real.sqrt (discriminant aSq bSq bNormalSq) ≤ 2 * t ^ 2 - (aSq + bSq) := by
    constructor <;> intro h <;> linarith only [h]
  rw [hShift, sqrt_le_iff_of_nonneg (discriminant_nonneg ha hNormal), sub_nonneg]
  refine and_congr_right fun _ => ?_
  unfold discriminant
  constructor <;> intro h <;> nlinarith only [h]

/-- Data used in the fast-wave formula at one endpoint. -/
structure Endpoint where
  u : ℝ
  aSq : ℝ
  bSq : ℝ
  bNormalSq : ℝ

def Endpoint.admissible (q : Endpoint) : Prop :=
  0 ≤ q.aSq ∧ 0 ≤ q.bNormalSq ∧ q.bNormalSq ≤ q.bSq

def Endpoint.speed (q : Endpoint) : ℝ :=
  |q.u| + fastRoot q.aSq q.bSq q.bNormalSq

def Endpoint.tests (q : Endpoint) (s : ℝ) : Prop :=
  rootTests q.aSq q.bSq q.bNormalSq (s - |q.u|)

/-- Tests for the advected fast root at one endpoint. -/
theorem endpointSpeed_le_iff {q : Endpoint} {s : ℝ} (h : q.admissible) :
    q.speed ≤ s ↔ 0 ≤ s ∧ q.tests s := by
  rw [Endpoint.speed, ← le_sub_iff_add_le', Endpoint.tests, fastRoot_le_iff h.1 h.2.1 h.2.2]
  refine ⟨fun ht => ⟨?_, ht⟩, And.right⟩
  exact (abs_nonneg q.u).trans (sub_nonneg.mp ht.1)

theorem cleanedEndpointSpeed_le_iff {q : Endpoint} {s chi : ℝ} (h : q.admissible) :
    max q.speed chi ≤ s ↔ 0 ≤ s ∧ q.tests s ∧ chi ≤ s := by
  rw [max_le_iff, endpointSpeed_le_iff h, and_assoc]

/-- A pair of admissible endpoints shares a speed bound exactly when both tests pass. -/
theorem faceSpeed_le_iff {left right : Endpoint} {s : ℝ} (hl : left.admissible) (hr : right.admissible) :
    max left.speed right.speed ≤ s ↔ 0 ≤ s ∧ left.tests s ∧ right.tests s := by
  rw [max_le_iff, endpointSpeed_le_iff hl, endpointSpeed_le_iff hr]
  tauto

/-- Adding a cleaning speed requires the single additional bound `chi ≤ s`. -/
theorem cleanedFaceSpeed_le_iff {left right : Endpoint} {s chi : ℝ} (hl : left.admissible) (hr : right.admissible) :
    max (max left.speed right.speed) chi ≤ s ↔ 0 ≤ s ∧ left.tests s ∧ right.tests s ∧ chi ≤ s := by
  rw [max_le_iff, faceSpeed_le_iff hl hr]
  tauto

end
end CourantKernel.FastWave
