# Theorem inventory

This inventory lists public certificates by stable statement identity. It distinguishes local Lean
proof status from completion of the six controlled statement-review gates.

## R0-FLUX-FLUCTUATION v1

- **Declaration:**
  `CertifiedNumerics.Lanyon.LinearAdvection1D.fluxJump_eq_fluctuationSum`
- **Informal spec:** `specs/R0-calibration.md`, `R0-calibration-v1`
- **Frozen source:** `lanyonai/AdvectionDiffusion`
  `3d19be11e101121d8187230977f5a5aeba0daefe`, blob
  `df748b9f7f19c5e66d8ea5f7371ca00609af2ad5`; component lines 24–30, 156–172,
  240–250, 264–278, 310–332, and theorem lines 340–364
- **Hypothesis boundary:** `a ≠ 0`, preserving the published nonzero wave-speed domain
- **Lean status:** proved locally over `ℝ`
- **Controlled-gate status:** all six statement-review gates complete with no defect recorded
- **Acceptance:** `Tests/R0Flux.lean`
- **Axiom audit:** `CertifiedNumerics/AxiomAudit.lean`, exercised by
  `Tests/R0AxiomAudit.lean`
- **Audit record:** `audits/R0-FLUX-FLUCTUATION.md`
- **Claim boundary:** component-level flux-jump/fluctuation identity only; no fully discrete,
  generated-driver, C, or IEEE-754 claim

## R0-MINMOD-LINEARITY v1

- **Declaration:**
  `CertifiedNumerics.Lanyon.LinearAdvection1D.minmod_reconstruction_linearity`
- **Informal spec:** `specs/R0-calibration.md`, `R0-calibration-v1`
- **Frozen source:** `lanyonai/AdvectionDiffusion`
  `3d19be11e101121d8187230977f5a5aeba0daefe`, blob
  `df748b9f7f19c5e66d8ea5f7371ca00609af2ad5`; reconstruction lines 377–403 and
  linearity lines 429–458
- **Hypothesis boundary:** all real `u` and `d`; both source equalities are retained as conjuncts
- **Lean status:** proved locally over `ℝ`
- **Controlled-gate status:** all six statement-review gates complete with no defect recorded
- **Acceptance:** `Tests/R0Minmod.lean`
- **Axiom audit:** `CertifiedNumerics/AxiomAudit.lean`, exercised by
  `Tests/R0AxiomAudit.lean`
- **Audit record:** `audits/R0-MINMOD-LINEARITY.md`
- **Claim boundary:** component-level reconstruction identity only; no fully discrete,
  generated-driver, C, or IEEE-754 claim

## R1-FOUNDATION v1

- **Declarations:**
  `GridOperator.supNormNonexpansive_of_orderPreserving_of_translationEquivariant`;
  `StateDependentStencil.update_local_range`, `update_global_range`, `update_nonnegative`,
  `update_eq_coefficientMatrix`, `coefficientMatrix_rowStochastic`, and
  `update_massPreserving_of_inducedColumnStochastic`;
  `FixedStencil.update_orderPreserving`, `update_translationEquivariant`,
  `update_supNormNonexpansive`, and `update_massPreserving`;
  `StateDependentNegativeControl.exists_switchingStencil_with_contract_failures`
- **Informal spec:** `specs/R1-foundation.md`
- **Statement identity:** SQ-R1-01 through SQ-R1-04, version 1
- **Signed bundle:** `specs/R1-STATEMENTS-v1.txt`, SHA-256
  `cf4812367587841bb520a9a1829eaa7bf6c2aa528ed607ab9aa612fb5a08458f`
- **Provenance:** project-defined real-arithmetic periodic-grid and convex-update interfaces; no
  upstream complete update is claimed
- **Hypothesis boundary:** positive grid size; finite nonempty shift family; state- and
  output-cell-dependent row-stochastic weights for same-state consequences; fixed global weights
  for the four fixed-stencil contracts; explicit monotonicity plus translation equivariance for
  the general sup-norm implication; explicit induced column stochasticity for state-dependent mass
  preservation
- **Lean status:** all twelve signed theorem targets proved locally without placeholders
- **Controlled-gate status:** all six statement-review gates complete with no defect recorded;
  release-order axiom audit rerun after independent review
- **Acceptance:** `Tests/R1Grid.lean`, `Tests/R1Convex.lean`,
  `Tests/R1OperatorContracts.lean`
- **Axiom audit:** `CertifiedNumerics/AxiomAudit.lean`, exercised by
  `Tests/R1AxiomAudit.lean`
- **Audit record:** `audits/R1-FOUNDATION.md`
- **Claim boundary:** classical real finite-grid interface results and a formal boundary
  counterexample only; no TVD, convergence, generated-solver, C, or IEEE-754 claim

## R2-UPWIND v2

- **Declarations:** the eighteen public theorems in `CertifiedNumerics.SignedUpwind`, from
  `courant_nonnegative` through the two `Counterexample` boundary witnesses
- **Informal spec:** `specs/R2-upwind.md`
- **Statement identity:** SQ-R2-01 and SQ-R2-02 in bundle version 2; the primary telemetry keeps
  seventeen textually unchanged theorem identities at version 1 and advances only
  `R2-NONNEG-STENCIL-WEIGHT` to version 2 after its recorded pre-proof interface defect
- **Signed bundle:** `specs/R2-STATEMENTS-v2.txt`, SHA-256
  `d89ea98e6ab39cbddfbd59b2f19f1b0b6b7fcb1e6014812f3845c52b5fced606`
- **Amendment:** v1 was rejected before proof search because `StencilPoint` lacked the `Nonempty`
  instance required by the R1 `FixedStencil` interface; v2 adds that instance
- **Provenance:** project-selected signed-upwind flux and forward-Euler periodic update,
  reconstructed from frozen Lanyon physical-flux and fluctuation components
- **Hypothesis boundary:** `dt ≥ 0`, `dx > 0`, and `|a|dt/dx ≤ 1` for order/range/positivity/sup-norm;
  physical step domain only for mass conservation; all real `a` for Rusanov/upwind; `a ≠ 0` only
  for the published divided-by-`|a|` fluctuation bridge
- **Lean status:** all eighteen signed targets proved locally without placeholders
- **Controlled-gate status:** all six statement-review gates complete with no retained defect;
  release-order build and all thirteen fatal-warning acceptance modules passed after review
- **Acceptance:** `Tests/R2Upwind.lean`, `Tests/R2Stability.lean`,
  `Tests/R2FluxBridge.lean`, `Tests/R2Counterexamples.lean`
- **Axiom audit:** `CertifiedNumerics/AxiomAudit.lean`, exercised by
  `Tests/R2AxiomAudit.lean`
- **Audit record:** `audits/R2-UPWIND.md`
- **Claim boundary:** exact-real finite-periodic-grid certificates for a reconstructed project
  scheme; the negative-Courant result concerns only an affine coefficient extension; no general
  CFL sharpness, TVD, convergence, generated-solver, C, IEEE-754, or novelty claim
