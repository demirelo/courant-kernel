# Theorem inventory

This inventory lists public certificates by stable statement identity. It distinguishes local Lean
proof status from completion of the six controlled statement-review gates.

CN-07 adds no public declaration. Its aggregate release audit checks that all 128 distinct theorem
identities below occur in the validated telemetry and links their existing CN-01--CN-06 evidence;
ownership remains with the corresponding rung audit.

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

## R3-ADVECTION-DIFFUSION v1

- **Declarations:** the twenty-eight public theorems in
  `CertifiedNumerics.AdvectionDiffusion`, from `diffusionStencil_weight` through the two
  `Counterexample` high-number controls
- **Informal spec:** `specs/R3-advection-diffusion.md`
- **Statement identity:** SQ-R3-01 through SQ-R3-04, version 1
- **Signed bundle:** `specs/R3-STATEMENTS-v1.txt`, SHA-256
  `b1930a6cf03262edd586ac2f60cc8961edd7497dd5d47b568b0ed4333c330d5b`
- **Provenance:** project-selected centered diffusion and combined signed-upwind-plus-diffusion
  forward-Euler updates, reconstructed from frozen Lanyon components because the public generated
  repository supplies no complete simulation driver
- **Hypothesis boundary:** physical step domain plus `μ ≥ 0` and `2μ ≤ 1` for diffusion stability;
  physical step domain plus `μ ≥ 0` and `|ν| + 2μ ≤ 1` for combined stability; physical step domain
  only for both conservation theorems
- **Lean status:** all twenty-eight signed targets proved locally without placeholders
- **Controlled-gate status:** all six statement-review gates complete with no retained defect;
  release-order protected/public axiom audit rerun after the final oracle repair
- **Acceptance:** `Tests/R3Signatures.lean`, `Tests/R3Diffusion.lean`,
  `Tests/R3Combined.lean`, `Tests/R3Stability.lean`, `Tests/R3Counterexamples.lean`
- **Axiom audit:** `CertifiedNumerics/AxiomAudit.lean`, independently exercised by
  `Tests/R3AxiomAudit.lean`
- **Audit record:** `audits/R3-ADVECTION-DIFFUSION.md`
- **Claim boundary:** exact-real finite-periodic-grid certificates for reconstructed project
  updates; exact point controls at `μ = 1` and `|ν| + 2μ = 3`; no general CFL sharpness, TVD,
  convergence, generated-solver, C, IEEE-754, or novelty claim

## R4-HARTEN v1

- **Declarations:** the thirty-one public theorems in `CertifiedNumerics.PeriodicGrid` and
  `CertifiedNumerics.Harten`, from `PeriodicGrid.sum_cyclicShift` through
  `Harten.antiDiffusiveUpdate_has_no_certificate`
- **Informal spec:** `specs/R4-harten.md`
- **Statement identity:** SQ-R4-01 through SQ-R4-04, version 1
- **Signed bundle:** `specs/R4-STATEMENTS-v1.txt`, SHA-256
  `bf0097afecdb14c31da247b96be155a62621668a98988d5b83de85fd46979b58`
- **Provenance:** project-defined exact-real certificate interface for the classical Harten
  incremental-form sufficient TVD argument; the R2/R3 operator instantiations retain their
  reconstructed-project provenance
- **Hypothesis boundary:** positive periodic grid; state- and interface-dependent coefficients;
  universal realization; same-interface pointwise `C ≥ 0`, `D ≥ 0`, and `C + D ≤ 1`; existing
  signed-upwind or combined CFL assumptions only on the corresponding concrete instantiations
- **Lean status:** all thirty-one signed targets proved locally without placeholders
- **Controlled-gate status:** operator sign-off, adversarial statement audit, protected/public
  axiom checks, semantic audit, counterexample/boundary audit, and independent review complete;
  release-order build and all twenty-four acceptance modules pass; fresh release-only retry
  approved the exact staged snapshot
- **Acceptance:** `Tests/R4Signatures.lean`, `Tests/R4Core.lean`,
  `Tests/R4Instantiations.lean`, `Tests/R4StateDependent.lean`
- **Axiom audit:** `CertifiedNumerics/AxiomAudit.lean`, independently exercised by
  `Tests/R4AxiomAudit.lean`
- **Audit record:** `audits/R4-HARTEN.md`
- **Claim boundary:** a classical sufficient exact-real TVD certificate interface, two existing
  reconstructed operator instantiations, a state-dependent witness, and exact boundary controls;
  no mass-preservation consequence from the generic interface, coefficient-condition necessity or
  sharpness, minmod certification, convergence, generated-solver, C, IEEE-754, or novelty claim

## R5-MINMOD v1

- **Declarations:** the thirty-seven public theorems in `CertifiedNumerics.Minmod`, from
  `leftReconstruction_eq_slope` through `Counterexample.aboveCFL_not_tvd`
- **Informal spec:** `specs/R5-minmod.md`
- **Statement identity:** SQ-R5-01 through SQ-R5-03, version 1
- **Signed bundle:** `specs/R5-STATEMENTS-v1.txt`, SHA-256
  `2c28314c172c64cadeec257112245d6ca5c7b213162b1380ff7f7d606d014a45`
- **Provenance:** frozen Lanyon minmod and reconstruction components combined with the explicit
  project-selected interface states, signed-upwind flux, conservative spatial difference, and
  forward-Euler update
- **Hypothesis boundary:** positive periodic grid; exact-real arithmetic; physical step domain plus
  `3 * |a| * dt / dx <= 2` for the sufficient Harten certificate; exact four-cell sharpness only
  for the uniform CFL boundary of this frozen reconstructed update
- **Lean status:** all thirty-seven signed targets and the proof-bearing certificate definition
  proved locally without placeholders; protected/public axiom audits green
- **Controlled-gate status:** Operator sign-off, adversarial statement audit, axiom audit, semantic
  audit, counterexample/boundary audit, and independent review complete after the README/CI parity
  and Luna proof-batch ownership metadata repairs; the release-order build and all thirty
  acceptance modules pass; the fresh release-only retry approved the exact repaired snapshot
- **Acceptance:** `Tests/R5Signatures.lean`, `Tests/R5Scheme.lean`, `Tests/R5Limiter.lean`,
  `Tests/R5Certificate.lean`, `Tests/R5Boundary.lean`
- **Axiom audit:** `CertifiedNumerics/AxiomAudit.lean`, independently exercised by
  `Tests/R5AxiomAudit.lean`
- **Audit record:** `audits/R5-MINMOD.md`
- **Claim boundary:** exact-real TVD certification and a sharp uniform `2/3` CFL boundary for this
  specific reconstructed forward-Euler scheme; no necessity theorem for Harten coefficients,
  generated-driver or C/IEEE-754 correspondence, convergence, accuracy order, SSP-RK2, diffusion,
  or mathematical novelty claim
