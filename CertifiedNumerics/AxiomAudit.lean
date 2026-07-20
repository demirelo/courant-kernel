import CertifiedNumerics.Lanyon.LinearAdvection1D
import CertifiedNumerics.ConvexUpdate
import CertifiedNumerics.Upwind
import CertifiedNumerics.AdvectionDiffusion
import Lean.Elab.Command
import Lean.Util.CollectAxioms

namespace CertifiedNumerics

open Lean Elab Command

private def allowedAxioms : Array Name :=
  #[``propext, ``Classical.choice, ``Quot.sound]

private def unexpectedAxioms (axioms : Array Name) : Array Name :=
  axioms.filter fun ax => !allowedAxioms.contains ax

elab "audit_axioms " names:ident* : command => do
  for name in names do
    let declaration ← liftCoreM <| realizeGlobalConstNoOverloadWithInfo name
    let axioms ← liftCoreM <| Lean.collectAxioms declaration
    if axioms.contains ``sorryAx then
      throwError "{name} contains sorryAx"
    let unexpected := unexpectedAxioms axioms
    if !unexpected.isEmpty then
      throwError "{name} has unexpected axioms: {unexpected.toList}"

audit_axioms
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

end CertifiedNumerics
