import CertifiedNumerics.Harten

open CertifiedNumerics
open CertifiedNumerics.Harten

noncomputable section

-- Exact public definition types from the Operator-approved R4 v1 bundle.
example : ∀ {G : PeriodicGrid}, PeriodicGrid.State G → PeriodicGrid.Cell G → ℝ :=
  @PeriodicGrid.forwardDifference

example : ∀ {G : PeriodicGrid},
    PeriodicGrid.Cell G → PeriodicGrid.State G → PeriodicGrid.State G :=
  @PeriodicGrid.cyclicShift

example : ∀ {G : PeriodicGrid}, PeriodicGrid.State G → ℝ :=
  @PeriodicGrid.totalVariation

example : PeriodicGrid → Type := Coefficients

example : ∀ {G : PeriodicGrid},
    (PeriodicGrid.State G → PeriodicGrid.Cell G → ℝ) →
    (PeriodicGrid.State G → PeriodicGrid.Cell G → ℝ) → Coefficients G :=
  @Coefficients.mk

example : ∀ {G : PeriodicGrid}, Coefficients G → GridOperator G :=
  @Coefficients.incrementalUpdate

example : ∀ {G : PeriodicGrid}, Coefficients G → Prop := @Admissible

example : ∀ {G : PeriodicGrid} {q : Coefficients G},
    (∀ u j, 0 ≤ q.C u j) →
    (∀ u j, 0 ≤ q.D u j) →
    (∀ u j, q.C u j + q.D u j ≤ 1) → Admissible q :=
  @Admissible.mk

example : ∀ {G : PeriodicGrid}, GridOperator G → Coefficients G → Prop := @Realizes

example : ∀ {G : PeriodicGrid}, GridOperator G → Type := @Certificate

example : ∀ {G : PeriodicGrid} {U : GridOperator G}
    (coefficients : Coefficients G),
    Realizes U coefficients → Admissible coefficients → Certificate U :=
  @Certificate.mk

example : ∀ {G : PeriodicGrid}, GridOperator G → Prop := @TVD

example : ∀ {G : PeriodicGrid}, ℝ → ℝ → ℝ → Coefficients G := @upwindCoefficients

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), SignedUpwind.CFL a dt dx →
    Certificate (SignedUpwind.update (G := G) a dt dx) := @upwindCertificate

example : ∀ {G : PeriodicGrid}, ℝ → ℝ → ℝ → ℝ → Coefficients G :=
  @combinedCoefficients

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ),
    AdvectionDiffusion.CombinedCFL a D dt dx →
    Certificate (AdvectionDiffusion.combinedUpdate (G := G) a D dt dx) :=
  @combinedCertificate

example : ∀ G : PeriodicGrid, Coefficients G := switchingCoefficients

example : ∀ G : PeriodicGrid,
    Certificate (switchingCoefficients G).incrementalUpdate := switchingCertificate

example : ∀ G : PeriodicGrid, Coefficients G := antiDiffusiveCoefficients

-- Exact definition bodies and state/index argument placement.
example {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    PeriodicGrid.forwardDifference u j = u (j + 1) - u j := rfl

example {G : PeriodicGrid} (offset : PeriodicGrid.Cell G)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    PeriodicGrid.cyclicShift offset u j = u (j + offset) := rfl

example {G : PeriodicGrid} (u : PeriodicGrid.State G) :
    PeriodicGrid.totalVariation u =
      ∑ j, |PeriodicGrid.forwardDifference u j| := rfl

example {G : PeriodicGrid} (q : Coefficients G)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    q.incrementalUpdate u j =
      u j + q.C u j * PeriodicGrid.forwardDifference u j -
        q.D u (j - 1) * PeriodicGrid.forwardDifference u (j - 1) := rfl

example {G : PeriodicGrid} (U : GridOperator G) (q : Coefficients G) :
    Realizes U q ↔ ∀ u j, U u j = q.incrementalUpdate u j := Iff.rfl

example {G : PeriodicGrid} (U : GridOperator G) :
    TVD U ↔ ∀ u, PeriodicGrid.totalVariation (U u) ≤ PeriodicGrid.totalVariation u := Iff.rfl

example {G : PeriodicGrid} (a dt dx : ℝ)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    (upwindCoefficients a dt dx).C u j =
      if 0 ≤ a then 0 else SignedUpwind.courant a dt dx := rfl

example {G : PeriodicGrid} (a dt dx : ℝ)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    (upwindCoefficients a dt dx).D u j =
      if 0 ≤ a then SignedUpwind.courant a dt dx else 0 := rfl

example {G : PeriodicGrid} (a D dt dx : ℝ)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    (combinedCoefficients a D dt dx).C u j =
      if 0 ≤ a then AdvectionDiffusion.diffusionNumber D dt dx
      else SignedUpwind.courant a dt dx + AdvectionDiffusion.diffusionNumber D dt dx := rfl

example {G : PeriodicGrid} (a D dt dx : ℝ)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    (combinedCoefficients a D dt dx).D u j =
      if 0 ≤ a then
        SignedUpwind.courant a dt dx + AdvectionDiffusion.diffusionNumber D dt dx
      else AdvectionDiffusion.diffusionNumber D dt dx := rfl

example (G : PeriodicGrid) (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    (switchingCoefficients G).C u j = if 0 ≤ u j then 1 else 0 := rfl

example (G : PeriodicGrid) (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    (switchingCoefficients G).D u j = if 0 ≤ u j then 0 else 1 := rfl

example (G : PeriodicGrid) (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    (antiDiffusiveCoefficients G).C u j = -1 := rfl

example (G : PeriodicGrid) (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) :
    (antiDiffusiveCoefficients G).D u j = 0 := rfl

-- Exact structure field contracts.
example {G : PeriodicGrid} {q : Coefficients G} (h : Admissible q) :
    ∀ u j, 0 ≤ q.C u j := h.C_nonnegative

example {G : PeriodicGrid} {q : Coefficients G} (h : Admissible q) :
    ∀ u j, 0 ≤ q.D u j := h.D_nonnegative

example {G : PeriodicGrid} {q : Coefficients G} (h : Admissible q) :
    ∀ u j, q.C u j + q.D u j ≤ 1 := h.sum_le_one

example {G : PeriodicGrid} {U : GridOperator G} (cert : Certificate U) :
    Realizes U cert.coefficients := cert.realizes

example {G : PeriodicGrid} {U : GridOperator G} (cert : Certificate U) :
    Admissible cert.coefficients := cert.admissible

-- Exact theorem types from the Operator-approved R4 v1 bundle.
example : ∀ {G : PeriodicGrid} (f : PeriodicGrid.Cell G → ℝ)
    (offset : PeriodicGrid.Cell G),
    (∑ j, f (j + offset)) = ∑ j, f j := @PeriodicGrid.sum_cyclicShift

example : ∀ {G : PeriodicGrid} (offset : PeriodicGrid.Cell G)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G),
    PeriodicGrid.forwardDifference (PeriodicGrid.cyclicShift offset u) j =
      PeriodicGrid.forwardDifference u (j + offset) :=
  @PeriodicGrid.forwardDifference_cyclicShift

example : ∀ {G : PeriodicGrid} (offset : PeriodicGrid.Cell G)
    (u : PeriodicGrid.State G),
    PeriodicGrid.totalVariation (PeriodicGrid.cyclicShift offset u) =
      PeriodicGrid.totalVariation u := @PeriodicGrid.totalVariation_cyclicShift

example : ∀ {G : PeriodicGrid} (u : PeriodicGrid.State G),
    0 ≤ PeriodicGrid.totalVariation u := @PeriodicGrid.totalVariation_nonnegative

example : ∀ {G : PeriodicGrid} (c : ℝ),
    PeriodicGrid.totalVariation (fun _ : PeriodicGrid.Cell G => c) = 0 :=
  @PeriodicGrid.totalVariation_constant

example : ∀ {G : PeriodicGrid} (q : Coefficients G)
    (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G),
    PeriodicGrid.forwardDifference (q.incrementalUpdate u) j =
      q.C u (j + 1) * PeriodicGrid.forwardDifference u (j + 1) +
        (1 - q.C u j - q.D u j) * PeriodicGrid.forwardDifference u j +
        q.D u (j - 1) * PeriodicGrid.forwardDifference u (j - 1) :=
  @forwardDifference_incrementalUpdate

example : ∀ {G : PeriodicGrid} (q : Coefficients G), Admissible q →
    ∀ (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G),
    |PeriodicGrid.forwardDifference (q.incrementalUpdate u) j| ≤
      q.C u (j + 1) * |PeriodicGrid.forwardDifference u (j + 1)| +
        (1 - q.C u j - q.D u j) * |PeriodicGrid.forwardDifference u j| +
        q.D u (j - 1) * |PeriodicGrid.forwardDifference u (j - 1)| :=
  @abs_forwardDifference_incrementalUpdate_le

example : ∀ {G : PeriodicGrid} (q : Coefficients G), Admissible q →
    ∀ u : PeriodicGrid.State G,
    PeriodicGrid.totalVariation (q.incrementalUpdate u) ≤
      PeriodicGrid.totalVariation u := @totalVariation_incrementalUpdate_le

example : ∀ {G : PeriodicGrid} {U : GridOperator G}, Certificate U → TVD U :=
  @Certificate.tvd

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), 0 ≤ a → ∀ u j,
    (upwindCoefficients (G := G) a dt dx).C u j = 0 ∧
      (upwindCoefficients (G := G) a dt dx).D u j =
        SignedUpwind.courant a dt dx := @upwindCoefficients_of_nonnegativeVelocity

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), a < 0 → ∀ u j,
    (upwindCoefficients (G := G) a dt dx).C u j =
        SignedUpwind.courant a dt dx ∧
      (upwindCoefficients (G := G) a dt dx).D u j = 0 :=
  @upwindCoefficients_of_negativeVelocity

example : ∀ {G : PeriodicGrid} (dt dx : ℝ), ∀ u j,
    (upwindCoefficients (G := G) 0 dt dx).C u j = 0 ∧
      (upwindCoefficients (G := G) 0 dt dx).D u j = 0 :=
  @upwindCoefficients_zeroVelocity

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ),
    SignedUpwind.StepAdmissible dt dx →
    Realizes (SignedUpwind.update (G := G) a dt dx) (upwindCoefficients a dt dx) :=
  @upwindCoefficients_realize

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), SignedUpwind.CFL a dt dx →
    Admissible (upwindCoefficients (G := G) a dt dx) :=
  @upwindCoefficients_admissible

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ) (hCFL : SignedUpwind.CFL a dt dx),
    (upwindCertificate (G := G) a dt dx hCFL).coefficients =
      upwindCoefficients a dt dx := @upwindCertificate_coefficients

example : ∀ {G : PeriodicGrid} (a dt dx : ℝ), SignedUpwind.CFL a dt dx →
    TVD (SignedUpwind.update (G := G) a dt dx) := @upwind_tvd

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ), 0 ≤ a → ∀ u j,
    (combinedCoefficients (G := G) a D dt dx).C u j =
        AdvectionDiffusion.diffusionNumber D dt dx ∧
      (combinedCoefficients (G := G) a D dt dx).D u j =
        SignedUpwind.courant a dt dx + AdvectionDiffusion.diffusionNumber D dt dx :=
  @combinedCoefficients_of_nonnegativeVelocity

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ), a < 0 → ∀ u j,
    (combinedCoefficients (G := G) a D dt dx).C u j =
        SignedUpwind.courant a dt dx + AdvectionDiffusion.diffusionNumber D dt dx ∧
      (combinedCoefficients (G := G) a D dt dx).D u j =
        AdvectionDiffusion.diffusionNumber D dt dx :=
  @combinedCoefficients_of_negativeVelocity

example : ∀ {G : PeriodicGrid} (D dt dx : ℝ), ∀ u j,
    (combinedCoefficients (G := G) 0 D dt dx).C u j =
        AdvectionDiffusion.diffusionNumber D dt dx ∧
      (combinedCoefficients (G := G) 0 D dt dx).D u j =
        AdvectionDiffusion.diffusionNumber D dt dx := @combinedCoefficients_zeroVelocity

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ),
    SignedUpwind.StepAdmissible dt dx →
    Realizes (AdvectionDiffusion.combinedUpdate (G := G) a D dt dx)
      (combinedCoefficients a D dt dx) := @combinedCoefficients_realize

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ),
    AdvectionDiffusion.CombinedCFL a D dt dx →
    Admissible (combinedCoefficients (G := G) a D dt dx) :=
  @combinedCoefficients_admissible

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ)
    (hCFL : AdvectionDiffusion.CombinedCFL a D dt dx),
    (combinedCertificate (G := G) a D dt dx hCFL).coefficients =
      combinedCoefficients a D dt dx := @combinedCertificate_coefficients

example : ∀ {G : PeriodicGrid} (a D dt dx : ℝ),
    AdvectionDiffusion.CombinedCFL a D dt dx →
    TVD (AdvectionDiffusion.combinedUpdate (G := G) a D dt dx) := @combined_tvd

example : ∀ {G : PeriodicGrid} (u : PeriodicGrid.State G) (j : PeriodicGrid.Cell G),
    (0 ≤ u j →
      (switchingCoefficients G).C u j = 1 ∧ (switchingCoefficients G).D u j = 0) ∧
    (u j < 0 →
      (switchingCoefficients G).C u j = 0 ∧ (switchingCoefficients G).D u j = 1) :=
  @switchingCoefficients_branches

example :
    let G := AdvectionDiffusion.Counterexample.grid
    (switchingCoefficients G).C (fun _ => (1 : ℝ)) 0 = 1 ∧
      (switchingCoefficients G).C (fun _ => (-1 : ℝ)) 0 = 0 :=
  switchingCoefficients_is_stateDependent

example : ∀ G : PeriodicGrid, Admissible (switchingCoefficients G) :=
  switchingCoefficients_admissible

example : ∀ G : PeriodicGrid,
    (switchingCertificate G).coefficients = switchingCoefficients G :=
  switchingCertificate_coefficients

example : ∀ G : PeriodicGrid, TVD (switchingCoefficients G).incrementalUpdate :=
  switchingUpdate_tvd

example : ∀ G : PeriodicGrid, ¬ Admissible (antiDiffusiveCoefficients G) :=
  antiDiffusiveCoefficients_not_admissible

example :
    let G := AdvectionDiffusion.Counterexample.grid
    let u := AdvectionDiffusion.Counterexample.state10
    PeriodicGrid.totalVariation ((antiDiffusiveCoefficients G).incrementalUpdate u) = 6 ∧
      PeriodicGrid.totalVariation u = 2 := antiDiffusiveUpdate_increases_totalVariation

example :
    let G := AdvectionDiffusion.Counterexample.grid
    ¬ Nonempty (Certificate (antiDiffusiveCoefficients G).incrementalUpdate) :=
  antiDiffusiveUpdate_has_no_certificate
