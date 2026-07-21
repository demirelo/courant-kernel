import CertifiedNumerics.AxiomAudit

namespace CertifiedNumerics

/- The count is part of the command syntax in AxiomAudit.lean. Removing a public declaration
   from the manifest therefore makes the imported audit fail during elaboration. This acceptance
   module also exercises the negative count path, so a weakened parser cannot pass silently. -/
#check CertifiedNumerics.Minmod.update_massPreserving

/--
error: axiom-audit manifest count mismatch: expected 0, found 1
-/
#guard_msgs (error) in
audit_axioms 0 : CertifiedNumerics.Minmod.update_massPreserving

/- A manifest with a duplicate cannot preserve the count while omitting another declaration. -/
/--
error: axiom-audit manifest contains duplicate declaration: CertifiedNumerics.Minmod.update_massPreserving
-/
#guard_msgs (error) in
audit_axioms 2 :
  CertifiedNumerics.Minmod.update_massPreserving
  CertifiedNumerics.Minmod.update_massPreserving

end CertifiedNumerics
