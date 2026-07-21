import CertifiedNumerics.AxiomAudit

namespace CertifiedNumerics

/- The count is part of the command syntax in AxiomAudit.lean. Removing a public declaration
   from the manifest therefore makes the imported audit fail during elaboration. This acceptance
   module keeps the guard reachable from the public test surface. -/
example : (129 : Nat) = 129 := by
  rfl

end CertifiedNumerics
