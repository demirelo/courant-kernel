# Theorem inventory

The inventory covers 560 public theorems. The repository includes 41 statement bundles.
The contract checker
verifies the SHA-256 digests and the Lean signature tests check the types.

A domain note that applies to every total-variation statement: the admissible grid domain
includes the degenerate one-cell grid, on which the periodic total variation of every state is
zero and the TVD conclusions hold trivially. The substantive content of the TVD theorems begins
at two cells, and the minmod sharpness family uses a four-cell grid.

## R0-FLUX-FLUCTUATION v1

- **Declaration:**
  `CourantKernel.Lanyon.LinearAdvection1D.fluxJump_eq_fluctuationSum`
- **Informal spec:** `specs/R0-calibration.md`, `R0-calibration-v1`
- **Signed bundle:** `specs/R0-STATEMENTS-v2.txt`, SHA-256
  `bc6e28c790ae1a3b65eca114b4b0326550c8f0d4bad577fb696fdabbf1b9e523`
- **Frozen source:** `lanyonai/AdvectionDiffusion`
  `3d19be11e101121d8187230977f5a5aeba0daefe`, blob
  `df748b9f7f19c5e66d8ea5f7371ca00609af2ad5`; component lines 24–30, 156–172,
  240–250, 264–278, 310–332, and theorem lines 340–364
- **Hypothesis boundary:** `a ≠ 0`, preserving the published nonzero wave-speed domain
- **Lean status:** proved locally over `ℝ`
- **Acceptance:** `Tests/R0Flux.lean`, `Tests/R0Signatures.lean`
- **Axiom audit:** `CourantKernel/AxiomAudit.lean`, exercised by
  `Tests/R0AxiomAudit.lean`
- **Claim boundary:** component-level flux-jump/fluctuation identity only; no fully discrete,
  generated-driver, C, or IEEE-754 claim

## R0-MINMOD-LINEARITY v1

- **Declaration:**
  `CourantKernel.Lanyon.LinearAdvection1D.minmod_reconstruction_linearity`
- **Informal spec:** `specs/R0-calibration.md`, `R0-calibration-v1`
- **Signed bundle:** `specs/R0-STATEMENTS-v2.txt`, SHA-256
  `bc6e28c790ae1a3b65eca114b4b0326550c8f0d4bad577fb696fdabbf1b9e523`
- **Frozen source:** `lanyonai/AdvectionDiffusion`
  `3d19be11e101121d8187230977f5a5aeba0daefe`, blob
  `df748b9f7f19c5e66d8ea5f7371ca00609af2ad5`; reconstruction lines 377–403 and
  linearity lines 429–458
- **Hypothesis boundary:** all real `u` and `d`; both source equalities are retained as conjuncts
- **Lean status:** proved locally over `ℝ`
- **Acceptance:** `Tests/R0Minmod.lean`, `Tests/R0Signatures.lean`
- **Axiom audit:** `CourantKernel/AxiomAudit.lean`, exercised by
  `Tests/R0AxiomAudit.lean`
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
- **Signed bundle:** `specs/R1-STATEMENTS-v2.txt`, SHA-256
  `1f37f996142570ba3559fb67950a4ac2c04de2d630be7798574cd01185685dae`
- **Provenance:** project-defined real-arithmetic periodic-grid and convex-update interfaces; no
  upstream complete update is claimed
- **Hypothesis boundary:** positive grid size; finite nonempty shift family; state- and
  output-cell-dependent row-stochastic weights for same-state consequences; fixed global weights
  for the four fixed-stencil contracts; explicit monotonicity plus translation equivariance for
  the general sup-norm implication; explicit induced column stochasticity for state-dependent mass
  preservation
- **Lean status:** all twelve signed theorem targets proved locally without placeholders
- **Acceptance:** `Tests/R1Grid.lean`, `Tests/R1Convex.lean`,
  `Tests/R1OperatorContracts.lean`, `Tests/R1Signatures.lean`
- **Axiom audit:** `CourantKernel/AxiomAudit.lean`, exercised by
  `Tests/R1AxiomAudit.lean`
- **Claim boundary:** classical real finite-grid interface results and a formal boundary
  counterexample only; no TVD, convergence, generated-solver, C, or IEEE-754 claim

## R2-UPWIND v2

- **Declarations:** the eighteen public theorems in `CourantKernel.SignedUpwind`, from
  `courant_nonnegative` through the two `Counterexample` boundary witnesses
- **Informal spec:** `specs/R2-upwind.md`
- **Statement identity:** SQ-R2-01 and SQ-R2-02 in bundle version 2; version 2 adds the
  `Nonempty StencilPoint` instance required by the R1 interface
- **Signed bundle:** `specs/R2-STATEMENTS-v3.txt`, SHA-256
  `2bb83aa1608831fd244a3a28152dce811bb9c41af1c13ad94282f5c8e09f496e`
- **Amendment:** v1 was rejected before proof search because `StencilPoint` lacked the `Nonempty`
  instance required by the R1 `FixedStencil` interface; v2 adds that instance
- **Provenance:** project-selected signed-upwind flux and forward-Euler periodic update,
  reconstructed from frozen Lanyon physical-flux and fluctuation components
- **Hypothesis boundary:** `dt ≥ 0`, `dx > 0`, and `|a|dt/dx ≤ 1` for order/range/positivity/sup-norm;
  physical step domain only for mass conservation; all real `a` for Rusanov/upwind; `a ≠ 0` only
  for the published divided-by-`|a|` fluctuation bridge
- **Lean status:** all eighteen signed targets proved locally without placeholders
- **Acceptance:** `Tests/R2Upwind.lean`, `Tests/R2Stability.lean`,
  `Tests/R2FluxBridge.lean`, `Tests/R2Counterexamples.lean`, `Tests/R2Signatures.lean`
- **Axiom audit:** `CourantKernel/AxiomAudit.lean`, exercised by
  `Tests/R2AxiomAudit.lean`
- **Claim boundary:** exact-real finite-periodic-grid certificates for a reconstructed project
  scheme; the negative-Courant result concerns only an affine coefficient extension; no general
  CFL sharpness, TVD, convergence, generated-solver, C, IEEE-754, or novelty claim

## R3-ADVECTION-DIFFUSION v1

- **Declarations:** the twenty-eight public theorems in
  `CourantKernel.AdvectionDiffusion`, from `diffusionStencil_weight` through the two
  `Counterexample` high-number controls
- **Informal spec:** `specs/R3-advection-diffusion.md`
- **Statement identity:** SQ-R3-01 through SQ-R3-04, version 1
- **Signed bundle:** `specs/R3-STATEMENTS-v2.txt`, SHA-256
  `e0ed8143d0f416c05d3d9103297f65ddafd105b242fb1b0010c53b944caaa054`
- **Provenance:** project-selected centered diffusion and combined signed-upwind-plus-diffusion
  forward-Euler updates, reconstructed from frozen Lanyon components because the public generated
  repository supplies no complete simulation driver
- **Hypothesis boundary:** physical step domain plus `μ ≥ 0` and `2μ ≤ 1` for diffusion stability;
  physical step domain plus `μ ≥ 0` and `|ν| + 2μ ≤ 1` for combined stability; physical step domain
  only for both conservation theorems
- **Lean status:** all twenty-eight signed targets proved locally without placeholders
- **Acceptance:** `Tests/R3Signatures.lean`, `Tests/R3Diffusion.lean`,
  `Tests/R3Combined.lean`, `Tests/R3Stability.lean`, `Tests/R3Counterexamples.lean`
- **Axiom audit:** `CourantKernel/AxiomAudit.lean`, independently exercised by
  `Tests/R3AxiomAudit.lean`
- **Claim boundary:** exact-real finite-periodic-grid certificates for reconstructed project
  updates; exact point controls at `μ = 1` and `|ν| + 2μ = 3`; no general CFL sharpness, TVD,
  convergence, generated-solver, C, IEEE-754, or novelty claim

## R4-HARTEN v1

- **Declarations:** the thirty-one public theorems in `CourantKernel.PeriodicGrid` and
  `CourantKernel.Harten`, from `PeriodicGrid.sum_cyclicShift` through
  `Harten.antiDiffusiveUpdate_has_no_certificate`
- **Informal spec:** `specs/R4-harten.md`
- **Statement identity:** SQ-R4-01 through SQ-R4-04, version 1
- **Signed bundle:** `specs/R4-STATEMENTS-v2.txt`, SHA-256
  `dcbb020ca0dda15b7f551b58bff1e675adcbd623c9326e01b131a96bff960483`
- **Provenance:** project-defined exact-real certificate interface for the classical Harten
  incremental-form sufficient TVD argument; the R2/R3 operator instantiations retain their
  reconstructed-project provenance
- **Hypothesis boundary:** positive periodic grid; state- and interface-dependent coefficients;
  universal realization; same-interface pointwise `C ≥ 0`, `D ≥ 0`, and `C + D ≤ 1`; existing
  signed-upwind or combined CFL assumptions only on the corresponding concrete instantiations
- **Lean status:** all thirty-one signed targets proved locally without placeholders
- **Acceptance:** `Tests/R4Signatures.lean`, `Tests/R4Core.lean`,
  `Tests/R4Instantiations.lean`, `Tests/R4StateDependent.lean`
- **Axiom audit:** `CourantKernel/AxiomAudit.lean`, independently exercised by
  `Tests/R4AxiomAudit.lean`
- **Claim boundary:** a classical sufficient exact-real TVD certificate interface, two existing
  reconstructed operator instantiations, a state-dependent witness, and exact boundary controls;
  no mass-preservation consequence from the generic interface, coefficient-condition necessity or
  sharpness, minmod certification, convergence, generated-solver, C, IEEE-754, or novelty claim

## R5-MINMOD v1

- **Declarations:** the thirty-seven signed public theorems in `CourantKernel.Minmod`, from
  `leftReconstruction_eq_slope` through `Counterexample.aboveCFL_not_tvd`, plus the
  conservation extension `Minmod.update_massPreserving`
- **Informal spec:** `specs/R5-minmod.md`
- **Statement identity:** SQ-R5-01 through SQ-R5-03, version 1
- **Signed bundle:** `specs/R5-STATEMENTS-v2.txt`, SHA-256
  `bdfb10c8774c122c292f451ae21d8b1c13884e6202babaddb938f10cbdde0e55`
- **Provenance:** frozen Lanyon minmod and reconstruction components combined with the explicit
  project-selected interface states, signed-upwind flux, conservative spatial difference, and
  forward-Euler update
- **Hypothesis boundary:** positive periodic grid; exact-real arithmetic; physical step domain plus
  `3 * |a| * dt / dx <= 2` for the sufficient Harten certificate; exact four-cell sharpness only
  for the uniform CFL boundary of this frozen reconstructed update
- **Lean status:** all thirty-seven signed targets, the proof-bearing certificate definition, and
  the conservation extension proved locally without placeholders
- **Acceptance:** `Tests/R5Signatures.lean`, `Tests/R5Scheme.lean`, `Tests/R5Limiter.lean`,
  `Tests/R5Certificate.lean`, `Tests/R5Boundary.lean`, `Tests/R5Mass.lean`
- **Axiom audit:** `CourantKernel/AxiomAudit.lean`, independently exercised by
  `Tests/R5AxiomAudit.lean`
- **Claim boundary:** exact-real TVD certification, a sharp uniform `2/3` CFL boundary for this
  specific reconstructed forward-Euler scheme, and periodic flux-difference mass preservation;
  no necessity theorem for Harten coefficients, generated-driver or C/IEEE-754 correspondence,
  convergence, accuracy order, SSP-RK2, diffusion, or mathematical novelty claim

## R6-CONVERGENCE v1

- **Declarations:** the nine public theorems in `CourantKernel.Upwind1DConvergence`:
  `sample_shift`, `update_exactState_apply`, `courant_mul_dx`, `truncation_apply`,
  `remainder_bound`, `truncation_supNorm_le`, `error_supNorm_le`, `upwind_global_error_bound`,
  and `upwind_convergence`
- **Informal spec:** `specs/R6-convergence.md`
- **Statement identity:** SQ-R6-01 through SQ-R6-09, version 1
- **Signed bundle:** `specs/R6-STATEMENTS-v1.txt`, SHA-256
  `0b3fd87dc3e4dac9fac47b9caae869efb571ac9573dcd14a173aaf3727591fd7`
- **Provenance:** project extension — the continuous exact-real advection problem, its periodic
  sampling, the local truncation identity, and the error-accumulation argument are explicit
  project constructions with no upstream driver; the stability half reuses the already-certified
  R2 contract `SignedUpwind.update_supNormNonexpansive`
- **Hypothesis boundary:** `a > 0` (strictly positive velocity, the signed-upwind left branch);
  `StepAdmissible dt dx` (`dt ≥ 0`, `dx > 0`) plus the R2 CFL condition `CFL a dt dx` (`ν ≤ 1`,
  `ν = a dt / dx`); `u₀` periodic with period `N · dx` and `ContDiff ℝ 2` with a global bound `M`
  on `|u₀''|`
- **Lean status:** all nine signed targets proved locally without placeholders
- **Acceptance:** `Tests/R6Signatures.lean`, `Tests/R6Convergence.lean`, `Tests/R6AxiomAudit.lean`
- **Axiom audit:** `CourantKernel/AxiomAudit.lean`, independently exercised by
  `Tests/R6AxiomAudit.lean`
- **Claim boundary:** exact-real first-order convergence of signed upwind at `a > 0` with an
  explicit, fully machine-checked constant — local truncation `‖τⁿ‖∞ ≤ M·ν(1+ν)·Δx²` and global
  error `‖eⁿ‖∞ ≤ (1+ν)·a·(n·Δt)·M·Δx`, both proved with constant `M` and **no** `1/2` factor
  (within a factor 2 of the textbook sharp `M/2` local constant, a deliberate disclosed
  coarsening) — plus the `Δx → 0⁺` corollary at fixed final time; no higher-order accuracy, no
  sharp constant, no `a ≤ 0` (including `a = 0`) convergence, no convergence claim for the
  diffusion/Harten/minmod schemes, and no generated-driver or C/IEEE-754 correspondence

## R7-CONVERGENCE-SIGNED v1

- **Declarations:** the nine public theorems in `CourantKernel.Upwind1DConvergence` added by
  `CourantKernel/ConvergenceSigned.lean`: `sample_shift_succ`, `update_exactState_apply_neg`,
  `courant_mul_dx_neg`, `truncation_apply_neg`, `truncation_supNorm_le_neg`,
  `error_supNorm_le_neg`, `upwind_global_error_bound_neg`, `upwind_global_error_bound_general`,
  and `upwind_convergence_general`
- **Informal spec:** `specs/R7-convergence-signed.md`
- **Statement identity:** SQ-R7-01 through SQ-R7-09, version 1
- **Signed bundle:** `specs/R7-STATEMENTS-v1.txt`, SHA-256
  `9a7c0667f56bbcbba5cc827512adb4dd6e7a5811d323a256b842be8fadae2b39`
- **Provenance:** project extension — extends R6's `a > 0` argument to `a < 0` by mirroring the
  sampling-shift, truncation, and error-accumulation halves on the right-shift upwind stencil,
  then unifies both signed branches into a single `a ≠ 0` bound; reuses the R6 definitions
  (`samplePoint`, `exactState`, `numericalState`, `truncation`) verbatim (no redefinition), the
  R2 stability contract `SignedUpwind.update_supNormNonexpansive` for the stability half, and the
  direction-agnostic R6 Taylor bound `remainder_bound` for the consistency half
- **Hypothesis boundary:** `a ≠ 0` (nonzero velocity, both signs), with the branch lemmas
  specialized to `a < 0`; the unified bound covers `a > 0` (via R6) and `a < 0` together;
  `StepAdmissible dt dx` (`dt ≥ 0`, `dx > 0`) plus the R2 CFL condition `CFL a dt dx` (`ν ≤ 1`,
  `ν = |a| dt / dx`); `u₀` periodic with period `N · dx` and `ContDiff ℝ 2` with a global bound
  `M` on `|u₀''|`
- **Lean status:** all nine signed targets proved locally without placeholders
- **Acceptance:** `Tests/R7Signatures.lean`, `Tests/R7Convergence.lean`, `Tests/R7AxiomAudit.lean`
- **Axiom audit:** `CourantKernel/AxiomAudit.lean`, independently exercised by
  `Tests/R7AxiomAudit.lean`
- **Claim boundary:** exact-real first-order convergence of signed upwind for **any nonzero
  velocity** `a ≠ 0`, with an explicit, fully machine-checked constant stated with `|a|` —
  global error `‖eⁿ‖∞ ≤ (1+ν)·|a|·(n·Δt)·M·Δx`, the same explicit constant as R6 (no `1/2`
  factor), now covering both signed branches; this rung **subsumes** R6-CONVERGENCE's `a > 0`
  result. No `a = 0` convergence, no higher-order accuracy, no sharp constant, and no
  convergence claim for any scheme besides signed upwind or for generated-driver/C/IEEE-754
  correspondence

## R8-FLOAT-BRIDGE v1

- **Declarations:** the fourteen public theorems in `CourantKernel.FloatBridge`
  (`CourantKernel/FloatBridge.lean`): `binary64UnitRoundoff_pos`, `binary64_two_mul_lt_one`,
  `binary64_three_mul_lt_one`, `two_factor_error_le`, `three_factor_error_le`,
  `two_factor_le_gamma`, `three_factor_le_gamma`, `convex_two_abs_le`, `flCombine_error_le`,
  `flUpdate_error_weighted`, `flUpdate_error_le`, `flUpdate_error_le_update`,
  `flUpdateRoundedW0_error_le`, and `flUpdateRoundedW0_error_le_update`
- **Informal spec:** `specs/R8-float-bridge.md`
- **Signed bundle:** `specs/R8-STATEMENTS-v1.txt`
- **Provenance:** project extension — the first result touching floating-point execution. A
  conditional one-step forward rounding-error bound under an abstract `(1+δ)` rounding model
  (`RoundingModel`), whose `round_spec` field is an ASSUMPTION, not a theorem about Lean `Float`,
  Mathlib `FP.Float`, generated C, or hardware
- **Hypothesis boundary:** an abstract `RoundingModel` (relative rounding `|δ| ≤ u`); `a > 0`,
  `CFL a dt dx`, `ν = courant a dt dx`; the prepared-weight kernel `fl(fl(w₀x)+fl(w₁y))` (γ₂) or the
  runtime-rounded `1−ν` kernel (γ₃, needs `3u < 1`); a sup bound `∀i,|v i| ≤ U`; no
  overflow/underflow/NaN/Inf; single step, single cell
- **Lean status:** all fourteen theorems proved locally without placeholders; non-vacuous (the
  identity oracle at `u = binary64UnitRoundoff` inhabits `RoundingModel`)
- **Acceptance:** `Tests/R8Signatures.lean`, `Tests/R8FloatBridge.lean`, `Tests/R8AxiomAudit.lean`
- **Axiom audit:** `CourantKernel/AxiomAudit.lean` (manifest count includes all fourteen)
- **Claim boundary:** a CONDITIONAL forward rounding-error bound for one signed-upwind step under
  the standard binary64 `(1+δ)` model — `≤ γ₂(u)‖v‖∞ = ‖v‖∞/(2⁵²−1)` (γ₃ for runtime `1−ν`). It
  establishes NO IEEE-754/generated-C/Lean-`Float` correspondence, no multi-step accumulation, no
  stability-under-rounding, no overflow/underflow claim, and no coefficient-pipeline analysis. The
  `(1+δ)` model is assumed, not proved of any concrete float type. See `docs/REAL-VS-FLOAT.md`

## R9-FP-MULTISTEP v1

- **Declarations:** the three public theorems in `CourantKernel.FloatBridge`
  (`CourantKernel/FloatBridgeMultiStep.lean`): `update_supNorm_le`,
  `iteratedUpdate_supNorm_le`, and `flUpdate_iterate_error_le`
- **Informal spec:** `specs/R9-multistep-fp.md`
- **Signed bundle:** `specs/R9-STATEMENTS-v1.txt`, SHA-256
  `9a68ce9673acc3c39370ea468e452b7c66d398793584ca87f6e9526738e6520d`
- **Provenance:** project extension — no upstream driver. Composes the R8 one-step forward
  rounding bound (`flUpdate_error_le_update`) with the R2 exact-real stability contracts
  (`update_supNormNonexpansive`, `update_global_range`) to accumulate the one-step bound over `n`
  steps; adds no new numerical-analysis mathematics
- **Hypothesis boundary:** an abstract `RoundingModel` (relative rounding `|δ| ≤ u`) with
  `2u < 1`; `a > 0`, `CFL a dt dx`, `ν = courant a dt dx`; the two exact-real trajectory bounds
  (`update_supNorm_le`, `iteratedUpdate_supNorm_le`) hold under CFL; the headline multi-step
  bound iterates the R8 kernel; no overflow/underflow/NaN/Inf
- **Lean status:** all three theorems proved locally without placeholders; non-vacuous (the
  identity oracle inhabits `RoundingModel`)
- **Acceptance:** `Tests/R9Signatures.lean`, `Tests/R9MultiStep.lean`,
  `Tests/R9AxiomAudit.lean`
- **Axiom audit:** `CourantKernel/AxiomAudit.lean` (manifest count includes all three); axiom-clean
  (`propext`, `Classical.choice`, `Quot.sound` only)
- **Claim boundary:** a CONDITIONAL multi-step forward rounding-error bound for the iterated
  signed-upwind trajectory under the assumed binary64 `(1+δ)` model —
  `‖(flUpdate)^[n] v₀ − (update)^[n] v₀‖∞ ≤ ((1 + γ₂(u))ⁿ − 1)·‖v₀‖∞ ≈ n·γ₂(u)·‖v₀‖∞`.
  R9 compares the computed and exact schemes for `a > 0`. R10 compares the
  computed scheme with the sampled solution.

## R10-REFINEMENT v1

- **Statements** in [R10-STATEMENTS-v1.txt](../specs/R10-STATEMENTS-v1.txt)
  have SHA-256 `5c60c374b31ba34dd8ef2d389539b6a85cf4103dc6b1bb99c54e4e1ac860026a`.
- **Propagation** uses `GridOperator.iterate_error_le` for any nonexpansive map.
- **Exact upwind** uses `interpolation_error_le`, `truncation_interpolation_le`,
  `upwind_error_le_of_initial`, `upwind_error_le` and `upwind_refinement` in
  `Upwind1DConvergence`. See the [hypotheses and proof](../specs/R10-refinement.md).
- **Modeled arithmetic** uses `FloatBridge.flUpdate_solution_error_le` for positive
  velocity, exact weights and the R9 model. The error estimate includes initial error.
- **Checks** include `Tests/R10Signatures.lean`, `Tests/R10Refinement.lean`,
  `Tests/R10AxiomAudit.lean` and the public axiom manifest.

## R11 framework v1

The [R11 bundle](../specs/R11-STATEMENTS-v1.txt) adds 42 public theorems.
Its SHA-256 digest is `a7c257bf0e56b6bd3cede6873583c9a5bc948ccfbfdcf335369c5a27acfcd1d8`.
The [API](API.md) maps the namespaces to the [framework guide](FRAMEWORK.md).

| Group | Theorems | Acceptance tests |
|---|---:|---|
| Executable stencils | 10 | `Tests/Stencil.lean` |
| Multidimensional transport | 12 | `Tests/Transport.lean` |
| Frozen models | 7 | `Tests/Surrogate.lean` |
| Binary64 and trace bounds | 13 | `Tests/Binary64.lean`, `Tests/Binary64Bounds.lean`, `tools/test_certify.py` |

`Tests/R11Signatures.lean` pins all 42 types. `Tests/R11AxiomAudit.lean`
checks their dependencies. Generated certificates also check their own
theorems against the project allowlist. Their input-specific declarations
do not enter the library count.

## EXAMPLES-EXTENSION (project extension, outside the signed bundles)

- **Declarations:** `CourantKernel.Examples.shiftForward_orderPreserving`,
  `CourantKernel.Examples.shiftForward_translationEquivariant`,
  `CourantKernel.Examples.shiftForward_supNormNonexpansive`
- **Purpose:** a worked downstream-reuse example: a fresh operator
  (`Examples.shiftForward`, the periodic forward shift) is proved order-preserving and
  translation-equivariant, and its sup-norm nonexpansiveness is then obtained by applying
  `GridOperator.supNormNonexpansive_of_orderPreserving_of_translationEquivariant` rather than
  being reproved from scratch
- **Provenance:** project extension added for the v0.2.0 packaging release; not part of any
  signed statement bundle and not reconstructed from upstream components
- **Hypothesis boundary:** positive periodic grid; exact-real arithmetic; note that the shift
  is a coordinate permutation, so its nonexpansiveness is also derivable as an isometry — the
  example demonstrates the derivation pattern, not a difficult stability fact
- **Lean status:** all three theorems proved locally without placeholders
- **Acceptance:** `Tests/ExamplesSignatures.lean`
- **Axiom audit:** `CourantKernel/AxiomAudit.lean` (manifest count includes all three)
- **Claim boundary:** a documentation-grade reuse demonstration; no scheme, stability, or
  novelty claim beyond the composition of already-signed library results

## R12 centered 2D advection–diffusion v1

The [R12 bundle](../specs/R12-STATEMENTS-v1.txt) adds 12 exact rational
theorems. `face_bounds`, `row_sum`, `row_nonneg` and `row_valid` connect the
face and time-step limits to local convexity. `flux_form`, `mass` and
`run_mass` connect the five weights to shared fluxes and total mass.
`stream_zero` gives exact cancellation from a corner potential.
`range_preserved`, `stable`, `run_stable` and `growth` state the resulting
bounds. `Tests/R12Signatures.lean` and `Tests/R12AxiomAudit.lean` check
types and axioms. The axiom allowlist remains propext, Classical.choice
and Quot.sound. The native loop and continuum error require separate evidence.

## R13 · Fourier synthesis

[The contract](../specs/R13-STATEMENTS-v1.txt) covers reconstruction,
diagonalization, the rational-to-complex cast, exponentiation by squaring,
the complete powered update and its mass identity. The proof uses complex
characters of a finite additive commutative group. The FFT and rounding
errors remain outside this result. The SHA-256 digest is
`037f84bcd02c8b0c3ee91738fb253cec24e67ab01b2ca3a1b2b48af00c26d7be`.

## R14 · Residual bounds and scalar wave propagation

The [R14 statements](../specs/R14-STATEMENTS-v1.txt) include a rational
trajectory defect bound and a real-arithmetic proof of total variation
diminution for the scalar two-stage pure-advection scheme. These results
do not certify floating-point instruction execution.
SHA-256 `7ab9c7e377632ad380998f58cc28934302ae7038e0dbc91ce1bb7104207595ed`.

## R15 · Limited wave propagation and polynomial defects

The [R15 statements](../specs/R15-STATEMENTS-v1.txt) cover mass conservation
and total variation for one fully discrete wave update at Courant
numbers up to one. They also give the exact one-step residual of
a truncated Chebyshev expansion with arbitrary stored vectors. These
results concern real and rational operations.
SHA-256 `bb417060ee804ef519492ae7429faa3bae630cdfb7103f1ade21bfb5f524f00c`.

## R16 · Conservative waves and transverse modes

The [R16 statements](../specs/R16-STATEMENTS-v1.txt) include the real CFL
condition for the single-stage wave plan, the component flux identity,
periodic telescoping, two-stage balance, Burgers shock speed and the
two Maxwell characteristic pairs per axis. They exclude the numerical
boundary and positivity checks, and floating-point execution.
SHA-256 `85ad06543aef55f540bad00bee2e7de2a5daa84912e6c5314b019a4222e79bca`.

## R17 · Polynomial trajectories and fluid states

The [R17 statements](../specs/R17-STATEMENTS-v1.txt) link the exact coefficient
walk to the row-wise error estimate. The fluid results cover limiter
equivalence, kinetic and magnetic convexity, positive pressure under
averaging, and the fast magnetosonic root. They require admissible
states. They do not prove that a numerical stage always produces one.
SHA-256 `94584214562c88b9fa7a0f6a8883d7804513acd49a012fb071a3eedfb5b975b4`.

## R18 · Phase-space transport

The [R18 statements](../specs/R18-STATEMENTS-v1.txt) give trace bounds and
nonnegativity for a real upwind Euler stage and SSPRK2. Each axis must
have the same velocity at both faces of the cell, with nonnegative
inflow traces and neighboring means. The sum of directional Courant
numbers must be at most one half. A separate continuous derivative
identity applies to the double-well characteristics. Discrete energy
drift and floating-point positivity still require numerical checks.
SHA-256 `0030c42388c75a6cb44e6edd4a010cd788333fc0a8b3a6b872fa4f311ec64d3b`.

Lean reported the same axiom set for all four statements with
`#print axioms` after importing `CourantKernel.Phase`.

```text
'CourantKernel.Phase.traces' depends on axioms: [propext, Classical.choice, Quot.sound]
'CourantKernel.Phase.euler' depends on axioms: [propext, Classical.choice, Quot.sound]
'CourantKernel.Phase.rk2' depends on axioms: [propext, Classical.choice, Quot.sound]
'CourantKernel.Phase.continuous_energy' depends on axioms: [propext, Classical.choice, Quot.sound]
```

## R19 · Bounds on Burgers cell averages

The [R19 statements](../specs/R19-STATEMENTS-v1.txt) cover the real
Lax–Friedrichs flux of a nonnegative pulse. Simpson quadrature recovers
the exact mean for degrees one and two. Scaling keeps selected nodes
inside the unit interval. For a forward Euler stage, if all three nodes
and both neighboring traces lie in [0,M], the new mean stays in [0,M]
when M dt/dx ≤ 1/6. The scaled statement uses inputs normalized by M.
The blend lemma covers convex combinations within the unit interval.
Apply the stage result with M at most one for a limited pulse. If the
polynomial speed estimate exceeds one, take M=1 for bounded nodes.

These statements assume admissible stage inputs. They do not bound
the full polynomial between nodes, establish total variation decay,
or certify the compiled solver or its roundoff.
SHA-256 `f5addf93d1279f25e4d491cad025432050c6e5182c4bcedfd8a697c3e71bb7c7`.

## R20 · Integrated Burgers flux

The [R20 statements](../specs/R20-STATEMENTS-v1.txt) evaluate the
weak volume integrals against the first two nonconstant Legendre
test functions. The proof integrates a polynomial of degree at most
five using its explicit primitive. With modes a, b and c, the two
results are a² + b²/3 + c²/5 and 2ab + 4bc/5. Set c=0 and retain
only the first result for degree one. The constant test function
has derivative zero. These exact integrals do not establish that
the generated floating-point code evaluates them without error.
SHA-256 `9b17851b443c635d06a71b6df92d282fc9abe3a2bb4d821f83d233606ed1de76`.

## R21 · Tensor Burgers flux

The [R21 statements](../specs/R21-STATEMENTS-v1.txt) prove the derivative
formula and exact triple integrals for rational quadratics. They include
the sixth moment that occurs in the transverse direction. For an arbitrary
finite expansion with real amplitudes, the weak integral of the quadratic
flux factors into an ordered sum of products of these one-dimensional
moments. The last theorem proves that merging the two orders of each
off-diagonal pair preserves the integral. The code check evaluates the rational factors in Lean and checks
the merged binary64 literals in both generated kernels. The proof applies
to real arithmetic. It does not verify floating-point accumulation,
time integration or the compiler.
SHA-256 `97e73607e592fc8c17f3061c1ea92b3bde2c8be18b3884568a162d084c982fdd`.

## R22 · Three-dimensional discrete Fourier evolution

The [R22 statements](../specs/R22-STATEMENTS-v1.txt) show how a centered
face flux on a periodic grid gives a 19-point stencil. Opposite
off-diagonal entries of the diffusion tensor enter as a sum. The proof
evaluates the Fourier symbol and bounds it for a diagonally dominant
symmetric part and a bounded time step. For each character with the
specified phases, the cubic SSPRK3 response has magnitude at most one.
The reconstruction theorem equates K updates with raising each mode
response to the Kth power. The final theorem proves conservation of the
sum over the grid. These results hold in exact complex arithmetic.
It does not give a rounding bound for the FFT or a continuum error bound.
SHA-256 `f93b4a0844bb5e2a16695125b53b9eb3c19b574913dcad4e4a7da4ff822a309c`.

## R23 · Maxwell waves along one coordinate axis

The [R23 statements](../specs/R23-STATEMENTS-v1.txt) cover both axes,
both transverse polarizations and both signs. The [line model](../CourantKernel/MaxwellLine.lean)
applies physical flux fluctuations and the within-cell flux change.
Projection gives the scalar minmod update at each stage and after the
SSPRK2 blend. Under the scalar CFL condition, each characteristic has
nonincreasing total variation. The two transverse component sums stay
constant and the longitudinal components stay fixed at each cell.
These real-arithmetic guarantees apply to directional evolution.
The [two-dimensional counterexample](../tools/test_maxwell_line.py)
shows why variation in one characteristic can grow in an unsplit solve.

SHA-256 `0710f3d153898f2e3d2c6a1a44a2796d183182b93eed9afb802087069094a06c`.

## R24 · The two-dimensional Maxwell step

The [R24 statements](../specs/R24-STATEMENTS-v1.txt) cover the
[unsplit plane update](../CourantKernel/MaxwellPlane.lean). Both spatial
directions use the same stage input. Each of the six field components
keeps its sum over the periodic grid. A field uniform in one direction
stays uniform in that direction and evolves exactly by the other line
update. The total variation bound applies to these embedded lines under
the scalar CFL bound. These are exact arithmetic results.

SHA-256 `04383e67b3c0c5d0f6bf6943f51dc18e43180fb5001c58967201f7ee750014c8`.

## R25 · Repeated finite-volume Burgers steps

The [R25 statements](../specs/R25-STATEMENTS-v1.txt) cover the
[line update](../CourantKernel/BurgersLine.lean) and its
[evolution](../CourantKernel/BurgersEvolution.lean). For periodic and
copied endpoints, each stage preserves the initial range and cannot
increase total variation when |u| ≤ M initially and 0 ≤ Δt/Δx with
M Δt/Δx ≤ 1/3. Open-line variation omits the difference between the
endpoints. The mass change equals the accumulated physical boundary
flux, with equal weights for both stages. It vanishes for periodic data.
The results apply to real arithmetic. The [test plan](BURGERS-VERIFY-PRD.md)
describes the separate checks on compiled code.

SHA-256 `634978379fa984d0e070844b6b871d120a5e4eafdf2392e5971fdc7bcc3a2f38`.

## R26 · Planar Burgers flow

The [R26 statements](../specs/R26-STATEMENTS-v1.txt) cover the
[unsplit plane update](../CourantKernel/BurgersPlane.lean). Each real
Euler stage is the mean of two directional stages at twice the scale.
With |u| ≤ M initially, a nonnegative scale and 2 M Δt/Δx ≤ 1/3,
every complete step preserves the initial range. Each axis can have
periodic or copied endpoints. The physical mass change accounts for
both axes and both stages. Periodic fields keep their sum. Data
constant along either axis evolve by the corresponding line solver.
No general two-dimensional variation bound follows from this result.

SHA-256 `a93b4537d0d8f103bd3b64d297165244ac49252af9f2fb4e6312975e98f0ef34`.

## R27 · Fast magnetosonic speed

The [R27 statements](../specs/R27-STATEMENTS-v1.txt) give necessary and
sufficient conditions for a candidate to bound the given fast root.
The [proof](../CourantKernel/FastWave.lean) covers both endpoints and
the optional cleaning speed. The branch condition rejects the slow
root even when it satisfies the polynomial. The proof assumes the
endpoint formula. It does not establish an intermediate-state bound
or certify floating-point programs.

SHA-256 `6278313adce1a4181f3e55efa8f5e7f5ee6a891ba5b6ef29740be4fcf8014c4c`.

## R28 · Half-turn symmetry in planar MHD

The [R28 statements](../specs/R28-STATEMENTS-v1.txt) connect the
[physical wave speeds](../CourantKernel/MHDFlux.lean) to R27.
They also show how a half turn acts on the nine conserved fields.
It swaps the [limited traces](../CourantKernel/MHDTraces.lean),
including the case when a cell reverts to constant traces. Both traces remain
admissible if the center cell is admissible. The
[planar update](../CourantKernel/MHDPlane.lean) commutes with the
rotation through any supplied list of step scales. Hence symmetric
inputs remain symmetric in the real discrete method. These results
give no estimate for asymmetric inputs or binary64 rounding.

SHA-256 `b5429c328ec6f2de584eebb35680123184a17f388713191d5574f6ab7270a8be`.

## R29 · Burgers flow on a periodic cube

The [statements](../specs/R29-STATEMENTS-v1.txt) describe an unsplit
[three-dimensional update](../CourantKernel/BurgersCube.lean).
Its Euler stage averages three directional stages at triple scale.
Each axis uses the guarded line fluctuation identity. The method
preserves mass and the initial range when |u| ≤ M initially and
each step has Δt/Δx ≥ 0 and 3 M Δt/Δx ≤ 1/3. Single-axis fields
reduce to the line update. These results concern the real discrete
method. They give no three-dimensional total variation bound.

SHA-256 `eccf123d8c7e4fedcb5d373927f8e5ad79e0de5470b5f60ecf101826c045414c`.

## R30 · Signed transport on a periodic cube

The [statements](../specs/R30-STATEMENTS-v1.txt) cover a
[three-dimensional update](../CourantKernel/AdvectionCube.lean)
with constant signed velocity. A convex combination of line steps
preserves the initial range for a Courant sum at most 1/3. Periodic
fluxes preserve total mass. A zero velocity gives the identity.
These results concern the discrete method in real arithmetic.

SHA-256 `c90f4fc81de28f017954185cbd0a776e95f013161b19c0ccdade1d6bbca8964b`.

## R31 · Viscous Burgers flow on a periodic line

The [statements](../specs/R31-STATEMENTS-v1.txt) connect the
[centered viscous flux](../CourantKernel/ViscousLine.lean) with a
weighted average of an inviscid stage and the two neighboring values.
With positive viscosity ν and spacing Δx, assume |u| ≤ M initially,
Δt ≥ 0 and 3 M Δt/Δx + 2 ν Δt/Δx² ≤ 1. The real method preserves
the initial range and does not increase total variation. Periodic mass
stays constant through Euler stages and repeated SSPRK2 steps.
The grid may have only one or two cells.

SHA-256 `22ffac65cef0ac4e4678ea540ba75b2da4f88629ce8d8220169f2d88e65428e3`.

## R32 · The Cole–Hopf reference

The [statements](../specs/R32-STATEMENTS-v1.txt) cover the smooth
[reference field](../CourantKernel/ColeHopf.lean) for viscous Burgers
flow. Lean proves the differential equation, spatial periodicity and
the exact cell averages for ν > 0 and t ≥ 0. At ν = 1/64, each average
differs from the background b by at most π/16. The initial averages
therefore satisfy the bound |b| + 1/4 required by the R31 tests.
The proof gives no error rate for the discrete scheme.

SHA-256 `73d50c1961eb2d61e18baf367809dd302566919034a65f742ab9122475d59a49`.

## R33 · Viscous Burgers flow in two and three dimensions

The [statements](../specs/R33-STATEMENTS-v1.txt) cover one
[unsplit update](../CourantKernel/ViscousGrids.lean) on periodic
squares and cubes. Lean relates the sum of flux differences to the
average of directional Euler steps of length d Δt. The real update
preserves mass. Under the step bound, repeated SSPRK2 steps preserve
the initial range. Lean also proves that the axial and diagonal
reference fields satisfy the continuous PDE and have the stated
speed bound. The numerical quadrature and the compiled code remain
outside the proof.

SHA-256 `c6c32689479cf91fc1b05baf83b1d432d340e194c2f164745fda7f40feac49cb`.

## R34 · Generated periodic advection

The [statements](../specs/R34-STATEMENTS-v1.txt) refer to the
[generated real update](../CourantKernel/Pulse.lean). Lean proves
that it equals the independent limited wave method on every periodic
state. Repeated steps conserve mass and do not increase periodic
variation under the real Courant condition. The executable field
comparisons cover only the checked binary64 traces.

SHA-256 `85c03e816e27a81846c50d3f46703202db5d3cf5bcf06b30c013d5e313607f90`.

## R35 · Synthesized Maxwell operators

The [statements](../specs/R35-STATEMENTS-v1.txt) cover the [generated
real operator](../CourantKernel/GeneratedMaxwell.lean). Lean checks
reconstruction, signed fluctuations and the within-cell flux change,
then proves the full Euler and SSPRK2 identities. Repeated steps
preserve every component sum. The characteristic variation result
applies to fields that repeat the same line under the stated step bound.

SHA-256 `dd584fe9801ee18ab2ebb337b3f3816bfca951e0036688aae763b4f4878587d4`.

## R36 · Synthesized Burgers operator

The [statements](../specs/R36-STATEMENTS-v1.txt) cover the [generated
real update](../CourantKernel/GeneratedBurgers.lean). Lean checks reconstruction,
face flux, endpoint treatment, boundary transfer, both Euler stages and
the full SSPRK2 update. It proves mass balance and transfers the range and
total variation bounds to repeated steps under the stated assumptions.
The quadratic entropy inequality applies at each two-state interface.

SHA-256 `e520d565c0fda862e25f2f1ab297c499a8c3761c4d9898646208d952442e0b16`.

## R37 · Explicit Burgers waves

The [statements](../specs/R37-STATEMENTS-v1.txt) cover the [wave
update](../CourantKernel/GeneratedBurgersWaves.lean). An algebraic identity
connects signed waves and the shared flux for arbitrary physical flux
values, jumps and speeds. At an open cut it requires matching ghost
states and fluxes. The generated Burgers update satisfies these conditions.
The two schedules agree on SSPRK2 evolution and boundary transfer over
the reals, including repeated steps and mass balance.

SHA-256 `dcf0bf938d97b840dac131527f5df5a95463789332c578b4af9a54b3d6e72969`.

## R38 · Generated Euler components

The [statements](../specs/R38-STATEMENTS-v1.txt) cover [ideal gas
Euler](../CourantKernel/GeneratedEuler.lean) in both normal directions.
They check conserved-variable reconstruction, pressure, velocity,
physical fluxes, characteristic speeds and the local LF flux. If either
trace is invalid, the guard uses the admissible center on both sides.
The local rate equals the wave form, including copied boundaries and
the sum of both directions. The proof does not cover global positivity
or the adaptive time loop.

SHA-256 `75a7367793aa04ceae6ecdc6fcc611226700969df8f1380a4a2b54e14b99145d`.

## R39 · Explicit Euler waves

The [statements](../specs/R39-STATEMENTS-v1.txt) cover the [generated
wave rates](../CourantKernel/GeneratedEulerWaves.lean). Lean checks both
signed waves, the internal flux change, the carry and the directional
rate against the R38 conservative flux. Copied ghosts give zero endpoint
slopes, and a singleton line has zero rate. The exact-real rate identity
also covers the x sweep followed by the y contribution.

SHA-256 `a0df6f0e1d4faa8793a063c29c5ceacbc4d1857b52e15539234d879b2d2cb78e`.

## R40 · Matrix-wave reference

The [statements](../specs/R40-STATEMENTS-v1.txt) cover the [generic real
reference](../CourantKernel/MatrixWave.lean). Lean checks the polynomial
projection partition, the signed flux difference, and the strict
minmod rule. Each emitted instance checks its characteristic basis,
reconstructed traces, signed waves, internal flux change, and
both stages against the reference. On periodic lines and rectangular
planes, each Euler stage and the complete SSPRK2 step preserve every
conserved component sum.

SHA-256 `77a46db7b2951011cfbeffd61ed3209d26f44813893d7d63c662c9786ba3215b`.
