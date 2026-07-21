import CertifiedNumerics.AxiomAudit
import CertifiedNumerics.Harten
import Lean.Elab.Command
import Lean.Util.CollectAxioms

namespace CertifiedNumerics.R4ProtectedAudit

open Lean Elab Command

private def allowedAxioms : Array Name :=
  #[``propext, ``Classical.choice, ``Quot.sound]

private def unexpectedAxioms (axioms : Array Name) : Array Name :=
  axioms.filter fun ax => !allowedAxioms.contains ax

elab "audit_r4_axioms " names:ident* : command => do
  for name in names do
    let declaration ← liftCoreM <| realizeGlobalConstNoOverloadWithInfo name
    let axioms ← liftCoreM <| Lean.collectAxioms declaration
    if axioms.contains ``sorryAx then
      throwError "{name} contains sorryAx"
    let unexpected := unexpectedAxioms axioms
    if !unexpected.isEmpty then
      throwError "{name} has unexpected axioms: {unexpected.toList}"

audit_r4_axioms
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

end CertifiedNumerics.R4ProtectedAudit
