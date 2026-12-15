import CourantKernel.FastWave

namespace CourantKernel.FastWave

example : ∀ {aSq bSq bNormalSq : ℝ}
    (_ha : 0 ≤ aSq) (_hNormal : bNormalSq ≤ bSq),
    0 ≤ discriminant aSq bSq bNormalSq :=
  @discriminant_nonneg

example : ∀ {aSq bSq bNormalSq t : ℝ}
    (_ha : 0 ≤ aSq) (_hNormalNonneg : 0 ≤ bNormalSq) (_hNormal : bNormalSq ≤ bSq),
    fastRoot aSq bSq bNormalSq ≤ t ↔ rootTests aSq bSq bNormalSq t :=
  @fastRoot_le_iff

example : ∀ {q : Endpoint} {s : ℝ} (_h : q.admissible),
    q.speed ≤ s ↔ 0 ≤ s ∧ q.tests s :=
  @endpointSpeed_le_iff

example : ∀ {q : Endpoint} {s chi : ℝ} (_h : q.admissible),
    max q.speed chi ≤ s ↔ 0 ≤ s ∧ q.tests s ∧ chi ≤ s :=
  @cleanedEndpointSpeed_le_iff

example : ∀ {left right : Endpoint} {s : ℝ} (_hl : left.admissible) (_hr : right.admissible),
    max left.speed right.speed ≤ s ↔ 0 ≤ s ∧ left.tests s ∧ right.tests s :=
  @faceSpeed_le_iff

example : ∀ {left right : Endpoint} {s chi : ℝ} (_hl : left.admissible) (_hr : right.admissible),
    max (max left.speed right.speed) chi ≤ s ↔ 0 ≤ s ∧ left.tests s ∧ right.tests s ∧ chi ≤ s :=
  @cleanedFaceSpeed_le_iff

-- At the slow root the polynomial vanishes, but the branch test fails.
example : ¬ rootTests 4 1 1 1 := by norm_num [rootTests]
example : rootTests 4 1 1 2 := by norm_num [rootTests]

end CourantKernel.FastWave
