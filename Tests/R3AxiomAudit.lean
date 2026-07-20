import CertifiedNumerics.AxiomAudit
import CertifiedNumerics.AdvectionDiffusion
import Lean.Elab.Command
import Lean.Util.CollectAxioms

namespace CertifiedNumerics.R3ProtectedAudit

open Lean Elab Command

private def allowedAxioms : Array Name :=
  #[``propext, ``Classical.choice, ``Quot.sound]

private def unexpectedAxioms (axioms : Array Name) : Array Name :=
  axioms.filter fun ax => !allowedAxioms.contains ax

elab "audit_r3_axioms " names:ident* : command => do
  for name in names do
    let declaration ← liftCoreM <| realizeGlobalConstNoOverloadWithInfo name
    let axioms ← liftCoreM <| Lean.collectAxioms declaration
    if axioms.contains ``sorryAx then
      throwError "{name} contains sorryAx"
    let unexpected := unexpectedAxioms axioms
    if !unexpected.isEmpty then
      throwError "{name} has unexpected axioms: {unexpected.toList}"

#check @CertifiedNumerics.AdvectionDiffusion.diffusionStencil_weight
#check @CertifiedNumerics.AdvectionDiffusion.nonnegativeVelocityStencil_weight
#check @CertifiedNumerics.AdvectionDiffusion.negativeVelocityStencil_weight
#check @CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_eq_affine
#check @CertifiedNumerics.AdvectionDiffusion.combinedUpdate_of_nonnegativeVelocity
#check @CertifiedNumerics.AdvectionDiffusion.combinedUpdate_of_negativeVelocity
#check @CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_eq_stencil
#check @CertifiedNumerics.AdvectionDiffusion.combinedUpdate_eq_nonnegativeVelocityStencil
#check @CertifiedNumerics.AdvectionDiffusion.combinedUpdate_eq_negativeVelocityStencil
#check @CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_zeroDiffusivity
#check @CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_zeroTime
#check @CertifiedNumerics.AdvectionDiffusion.combinedUpdate_zeroDiffusivity
#check @CertifiedNumerics.AdvectionDiffusion.combinedUpdate_zeroVelocity
#check @CertifiedNumerics.AdvectionDiffusion.combinedUpdate_zeroTime
#check @CertifiedNumerics.AdvectionDiffusion.combinedCFL_zeroDiffusivity_iff
#check @CertifiedNumerics.AdvectionDiffusion.combinedCFL_zeroVelocity_iff
#check @CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_orderPreserving
#check @CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_global_range
#check @CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_nonnegative
#check @CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_supNormNonexpansive
#check @CertifiedNumerics.AdvectionDiffusion.diffusionUpdate_massPreserving
#check @CertifiedNumerics.AdvectionDiffusion.combinedUpdate_orderPreserving
#check @CertifiedNumerics.AdvectionDiffusion.combinedUpdate_global_range
#check @CertifiedNumerics.AdvectionDiffusion.combinedUpdate_nonnegative
#check @CertifiedNumerics.AdvectionDiffusion.combinedUpdate_supNormNonexpansive
#check @CertifiedNumerics.AdvectionDiffusion.combinedUpdate_massPreserving
#check @CertifiedNumerics.AdvectionDiffusion.Counterexample.diffusionNumberOne_breaks_range_and_positivity
#check @CertifiedNumerics.AdvectionDiffusion.Counterexample.combinedNumberThree_breaks_range_and_positivity

audit_r3_axioms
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

end CertifiedNumerics.R3ProtectedAudit
