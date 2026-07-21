import CertifiedNumerics.Minmod
import Lean.Elab.Command
import Lean.Util.CollectAxioms

namespace CertifiedNumerics.R5ProtectedAudit

open Lean Elab Command

private def allowedAxioms : Array Name :=
  #[``propext, ``Classical.choice, ``Quot.sound]

private def unexpectedAxioms (axioms : Array Name) : Array Name :=
  axioms.filter fun ax => !allowedAxioms.contains ax

elab "audit_r5_axioms " names:ident* : command => do
  for name in names do
    let declaration ← liftCoreM <| realizeGlobalConstNoOverloadWithInfo name
    let axioms ← liftCoreM <| Lean.collectAxioms declaration
    if axioms.contains ``sorryAx then
      throwError "{name} contains sorryAx"
    let unexpected := unexpectedAxioms axioms
    if !unexpected.isEmpty then
      throwError "{name} has unexpected axioms: {unexpected.toList}"

audit_r5_axioms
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

end CertifiedNumerics.R5ProtectedAudit
