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
