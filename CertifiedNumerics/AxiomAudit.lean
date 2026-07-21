import CertifiedNumerics.Lanyon.LinearAdvection1D
import CertifiedNumerics.ConvexUpdate
import CertifiedNumerics.Upwind
import CertifiedNumerics.AdvectionDiffusion
import CertifiedNumerics.Harten
import CertifiedNumerics.Minmod
import Lean.Elab.Command
import Lean.Util.CollectAxioms

namespace CertifiedNumerics

open Lean Elab Command

private def allowedAxioms : Array Name :=
  #[``propext, ``Classical.choice, ``Quot.sound]

private def unexpectedAxioms (axioms : Array Name) : Array Name :=
  axioms.filter fun ax => !allowedAxioms.contains ax

elab "audit_axioms " expected:num " : " names:ident* : command => do
  if names.size != expected.getNat then
    throwError "axiom-audit manifest count mismatch: expected {expected.getNat}, found {names.size}"
  let mut seen : Array Name := #[]
  for name in names do
    let declaration ← liftCoreM <| realizeGlobalConstNoOverloadWithInfo name
    if seen.contains declaration then
      throwError "axiom-audit manifest contains duplicate declaration: {declaration}"
    seen := seen.push declaration
    let axioms ← liftCoreM <| Lean.collectAxioms declaration
    if axioms.contains ``sorryAx then
      throwError "{name} contains sorryAx"
    let unexpected := unexpectedAxioms axioms
    if !unexpected.isEmpty then
      throwError "{name} has unexpected axioms: {unexpected.toList}"

/- A shared no-count variant is used by the rung-specific protected audits. Keeping the
   elaborator and allowlist here prevents three acceptance modules from drifting apart. -/
elab "audit_protected_axioms " names:ident* : command => do
  for name in names do
    let declaration ← liftCoreM <| realizeGlobalConstNoOverloadWithInfo name
    let axioms ← liftCoreM <| Lean.collectAxioms declaration
    if axioms.contains ``sorryAx then
      throwError "{name} contains sorryAx"
    let unexpected := unexpectedAxioms axioms
    if !unexpected.isEmpty then
      throwError "{name} has unexpected axioms: {unexpected.toList}"

audit_axioms 129 :
  CertifiedNumerics.Lanyon.LinearAdvection1D.fluxJump_eq_fluctuationSum
  CertifiedNumerics.Lanyon.LinearAdvection1D.minmod_reconstruction_linearity
  CertifiedNumerics.GridOperator.supNormNonexpansive_of_orderPreserving_of_translationEquivariant
  CertifiedNumerics.StateDependentStencil.update_local_range
  CertifiedNumerics.StateDependentStencil.update_global_range
  CertifiedNumerics.StateDependentStencil.update_nonnegative
  CertifiedNumerics.StateDependentStencil.update_eq_coefficientMatrix
  CertifiedNumerics.StateDependentStencil.coefficientMatrix_rowStochastic
  CertifiedNumerics.StateDependentStencil.update_massPreserving_of_inducedColumnStochastic
  CertifiedNumerics.FixedStencil.update_orderPreserving
  CertifiedNumerics.FixedStencil.update_translationEquivariant
  CertifiedNumerics.FixedStencil.update_supNormNonexpansive
  CertifiedNumerics.FixedStencil.update_massPreserving
  CertifiedNumerics.StateDependentNegativeControl.exists_switchingStencil_with_contract_failures
  CertifiedNumerics.SignedUpwind.courant_nonnegative
  CertifiedNumerics.SignedUpwind.nonnegativeVelocityStencil_weight
  CertifiedNumerics.SignedUpwind.negativeVelocityStencil_weight
  CertifiedNumerics.SignedUpwind.update_of_nonnegativeVelocity
  CertifiedNumerics.SignedUpwind.update_of_negativeVelocity
  CertifiedNumerics.SignedUpwind.update_zeroVelocity
  CertifiedNumerics.SignedUpwind.update_zeroTime
  CertifiedNumerics.SignedUpwind.update_eq_nonnegativeVelocityStencil
  CertifiedNumerics.SignedUpwind.update_eq_negativeVelocityStencil
  CertifiedNumerics.SignedUpwind.update_orderPreserving
  CertifiedNumerics.SignedUpwind.update_global_range
  CertifiedNumerics.SignedUpwind.update_nonnegative
  CertifiedNumerics.SignedUpwind.update_supNormNonexpansive
  CertifiedNumerics.SignedUpwind.update_massPreserving
  CertifiedNumerics.SignedUpwind.rusanovFlux_eq_numericalFlux
  CertifiedNumerics.SignedUpwind.rusanovFlux_eq_fluctuationFluxes
  CertifiedNumerics.SignedUpwind.Counterexample.negativeCourant_breaks_positivity
  CertifiedNumerics.SignedUpwind.Counterexample.courantAboveOne_breaks_range_and_positivity
  CertifiedNumerics.AdvectionDiffusion.diffusionStencil_weight
  CertifiedNumerics.AdvectionDiffusion.nonnegativeVelocityStencil_weight
  CertifiedNumerics.AdvectionDiffusion.negativeVelocityStencil_weight
  CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_eq_affine
  CertifiedNumerics.AdvectionDiffusion.combinedUpdate_of_nonnegativeVelocity
  CertifiedNumerics.AdvectionDiffusion.combinedUpdate_of_negativeVelocity
  CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_eq_stencil
  CertifiedNumerics.AdvectionDiffusion.combinedUpdate_eq_nonnegativeVelocityStencil
  CertifiedNumerics.AdvectionDiffusion.combinedUpdate_eq_negativeVelocityStencil
  CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_zeroDiffusivity
  CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_zeroTime
  CertifiedNumerics.AdvectionDiffusion.combinedUpdate_zeroDiffusivity
  CertifiedNumerics.AdvectionDiffusion.combinedUpdate_zeroVelocity
  CertifiedNumerics.AdvectionDiffusion.combinedUpdate_zeroTime
  CertifiedNumerics.AdvectionDiffusion.combinedCFL_zeroDiffusivity_iff
  CertifiedNumerics.AdvectionDiffusion.combinedCFL_zeroVelocity_iff
  CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_orderPreserving
  CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_global_range
  CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_nonnegative
  CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_supNormNonexpansive
  CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_massPreserving
  CertifiedNumerics.AdvectionDiffusion.combinedUpdate_orderPreserving
  CertifiedNumerics.AdvectionDiffusion.combinedUpdate_global_range
  CertifiedNumerics.AdvectionDiffusion.combinedUpdate_nonnegative
  CertifiedNumerics.AdvectionDiffusion.combinedUpdate_supNormNonexpansive
  CertifiedNumerics.AdvectionDiffusion.combinedUpdate_massPreserving
  CertifiedNumerics.AdvectionDiffusion.Counterexample.diffusionNumberOne_breaks_range_and_positivity
  CertifiedNumerics.AdvectionDiffusion.Counterexample.combinedNumberThree_breaks_range_and_positivity
  CertifiedNumerics.PeriodicGrid.sum_cyclicShift
  CertifiedNumerics.PeriodicGrid.forwardDifference_cyclicShift
  CertifiedNumerics.PeriodicGrid.totalVariation_cyclicShift
  CertifiedNumerics.PeriodicGrid.totalVariation_nonnegative
  CertifiedNumerics.PeriodicGrid.totalVariation_constant
  CertifiedNumerics.Harten.forwardDifference_incrementalUpdate
  CertifiedNumerics.Harten.abs_forwardDifference_incrementalUpdate_le
  CertifiedNumerics.Harten.totalVariation_incrementalUpdate_le
  CertifiedNumerics.Harten.Certificate.tvd
  CertifiedNumerics.Harten.upwindCoefficients_of_nonnegativeVelocity
  CertifiedNumerics.Harten.upwindCoefficients_of_negativeVelocity
  CertifiedNumerics.Harten.upwindCoefficients_zeroVelocity
  CertifiedNumerics.Harten.upwindCoefficients_realize
  CertifiedNumerics.Harten.upwindCoefficients_admissible
  CertifiedNumerics.Harten.upwindCertificate_coefficients
  CertifiedNumerics.Harten.upwind_tvd
  CertifiedNumerics.Harten.combinedCoefficients_of_nonnegativeVelocity
  CertifiedNumerics.Harten.combinedCoefficients_of_negativeVelocity
  CertifiedNumerics.Harten.combinedCoefficients_zeroVelocity
  CertifiedNumerics.Harten.combinedCoefficients_realize
  CertifiedNumerics.Harten.combinedCoefficients_admissible
  CertifiedNumerics.Harten.combinedCertificate_coefficients
  CertifiedNumerics.Harten.combined_tvd
  CertifiedNumerics.Harten.switchingCoefficients_branches
  CertifiedNumerics.Harten.switchingCoefficients_is_stateDependent
  CertifiedNumerics.Harten.switchingCoefficients_admissible
  CertifiedNumerics.Harten.switchingCertificate_coefficients
  CertifiedNumerics.Harten.switchingUpdate_tvd
  CertifiedNumerics.Harten.antiDiffusiveCoefficients_not_admissible
  CertifiedNumerics.Harten.antiDiffusiveUpdate_increases_totalVariation
  CertifiedNumerics.Harten.antiDiffusiveUpdate_has_no_certificate
  CertifiedNumerics.Minmod.leftReconstruction_eq_slope
  CertifiedNumerics.Minmod.rightReconstruction_eq_slope
  CertifiedNumerics.Minmod.interfaceStates_eq_slope
  CertifiedNumerics.Minmod.numericalFlux_of_nonnegativeVelocity
  CertifiedNumerics.Minmod.numericalFlux_of_negativeVelocity
  CertifiedNumerics.Minmod.update_of_nonnegativeVelocity
  CertifiedNumerics.Minmod.update_of_negativeVelocity
  CertifiedNumerics.Minmod.update_zeroVelocity
  CertifiedNumerics.Minmod.update_zeroTime
  CertifiedNumerics.Minmod.update_constant
  CertifiedNumerics.Minmod.update_massPreserving
  CertifiedNumerics.Minmod.sourceMinmod_eq_zero_of_product_nonpositive
  CertifiedNumerics.Minmod.sourceMinmod_between_zero_left
  CertifiedNumerics.Minmod.sourceMinmod_between_zero_right
  CertifiedNumerics.Minmod.sourceMinmod_signAgreement
  CertifiedNumerics.Minmod.slope_between_leftDifference
  CertifiedNumerics.Minmod.slope_between_rightDifference
  CertifiedNumerics.Minmod.slope_signAgreement
  CertifiedNumerics.Minmod.slope_zero_of_localExtremum
  CertifiedNumerics.Minmod.adjacentSlopes_zero_of_forwardDifference_zero
  CertifiedNumerics.Minmod.slopeJumpRatio_zero_of_forwardDifference_zero
  CertifiedNumerics.Minmod.slopeJumpRatio_mul_forwardDifference
  CertifiedNumerics.Minmod.slopeJumpRatio_bounds
  CertifiedNumerics.Minmod.factor_bounds
  CertifiedNumerics.Minmod.factor_mul_forwardDifference
  CertifiedNumerics.Minmod.cfl_courant_le_twoThirds
  CertifiedNumerics.Minmod.coefficients_of_nonnegativeVelocity
  CertifiedNumerics.Minmod.coefficients_of_negativeVelocity
  CertifiedNumerics.Minmod.coefficients_zeroVelocity
  CertifiedNumerics.Minmod.coefficients_realize
  CertifiedNumerics.Minmod.coefficients_admissible
  CertifiedNumerics.Minmod.certificate_coefficients
  CertifiedNumerics.Minmod.update_tvd
  CertifiedNumerics.Minmod.Counterexample.alternatingState_totalVariation
  CertifiedNumerics.Minmod.Counterexample.alternatingState_update_totalVariation
  CertifiedNumerics.Minmod.Counterexample.alternatingState_endpoint_totalVariation
  CertifiedNumerics.Minmod.Counterexample.aboveCFL_increases_totalVariation
  CertifiedNumerics.Minmod.Counterexample.aboveCFL_not_tvd

end CertifiedNumerics
