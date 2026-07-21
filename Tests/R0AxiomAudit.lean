import CertifiedNumerics.AxiomAudit

#check @CertifiedNumerics.Lanyon.LinearAdvection1D.fluxJump_eq_fluctuationSum
#check @CertifiedNumerics.Lanyon.LinearAdvection1D.minmod_reconstruction_linearity

namespace R0AxiomAuditFixtures

axiom projectAxiom : False

theorem projectAxiomLeak : True := False.elim projectAxiom

/--
error: projectAxiomLeak has unexpected axioms: [R0AxiomAuditFixtures.projectAxiom]
-/
#guard_msgs (error) in
audit_axioms 1 : projectAxiomLeak

/-- warning: declaration uses `sorry` -/
#guard_msgs (warning) in
theorem sorryLeak : True := sorryAx True true

/--
error: sorryLeak contains sorryAx
-/
#guard_msgs (error) in
audit_axioms 1 : sorryLeak

end R0AxiomAuditFixtures
