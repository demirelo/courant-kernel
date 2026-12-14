import CourantKernel.AxiomAudit

namespace CourantKernel.R11ProtectedAudit

audit_protected_axioms
  CourantKernel.Stencil.step_order
  CourantKernel.Stencil.step_const
  CourantKernel.Stencil.step_range
  CourantKernel.Stencil.step_nonneg
  CourantKernel.Stencil.step_mass
  CourantKernel.Stencil.step_sup_diff
  CourantKernel.Stencil.step_cast
  CourantKernel.Stencil.stepVector_get
  CourantKernel.Stencil.run_get
  CourantKernel.Stencil.signedUpwindTaps_cast
  CourantKernel.Surrogate.evaluate_get
  CourantKernel.Surrogate.predict_stable
  CourantKernel.Surrogate.predict_range
  CourantKernel.Surrogate.predict_range_linear
  CourantKernel.Surrogate.predict_mass
  CourantKernel.Surrogate.predict_mass_nonneg
  CourantKernel.Surrogate.rollout_error
  CourantKernel.Transport.upwind2D_valid_iff
  CourantKernel.Transport.upwind3D_valid_iff
  CourantKernel.Transport.upwind2D_physical_valid_iff
  CourantKernel.Transport.upwind3D_physical_valid_iff
  CourantKernel.Transport.upwind2D_formula
  CourantKernel.Transport.upwind3D_formula
  CourantKernel.Transport.upwind2D_mass
  CourantKernel.Transport.upwind3D_mass
  CourantKernel.Transport.upwind2D_range
  CourantKernel.Transport.upwind3D_range
  CourantKernel.Transport.upwind2D_sup_diff
  CourantKernel.Transport.upwind3D_sup_diff
  CourantKernel.Binary64.result_finite
  CourantKernel.Binary64.dot_error_le
  CourantKernel.Binary64.magnitude_strictMono
  CourantKernel.Binary64.magnitude_nonneg
  CourantKernel.Binary64.rounds_finite
  CourantKernel.Binary64.rounds_sign
  CourantKernel.Binary64.rounds_even_at_upper_midpoint
  CourantKernel.Binary64.rounds_even_at_lower_midpoint
  CourantKernel.Binary64.rounds_midpoints
  CourantKernel.Binary64.rounds_local_error
  CourantKernel.Binary64.rounds_nearest
  CourantKernel.Binary64.check_nearest
  CourantKernel.Binary64.trace_error_le

end CourantKernel.R11ProtectedAudit
