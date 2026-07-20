import CertifiedNumerics.Lanyon.LinearAdvection1D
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

end CertifiedNumerics
