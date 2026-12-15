import CourantKernel.MatrixWave
import CourantKernel.GeneratedEulerWaves
import CourantKernel.GeneratedEuler
import CourantKernel.GeneratedBurgersWaves
import CourantKernel.GeneratedBurgers
import CourantKernel.GeneratedMaxwell
import CourantKernel.Pulse
import CourantKernel.ViscousGrids
import CourantKernel.ColeHopf
import CourantKernel.ViscousLine
import CourantKernel.AdvectionCube
import CourantKernel.BurgersCube
import CourantKernel.MHDPlane
import CourantKernel.FastWave
import CourantKernel.BurgersPlane
import CourantKernel.BurgersEvolution
import CourantKernel.MaxwellPlane
import CourantKernel.MaxwellLine
import CourantKernel.TensorStep
import CourantKernel.TensorFlux
import CourantKernel.ModalFlux
import CourantKernel.BurgersDG
import CourantKernel.Phase
import CourantKernel.Walk
import CourantKernel.Fluid
import CourantKernel.WaveSystems
import CourantKernel.LimitedWave
import CourantKernel.Chebyshev
import CourantKernel.Residual
import CourantKernel.WaveFV
import CourantKernel.Spectral
import CourantKernel.CenteredAD2
import CourantKernel.Transport
import CourantKernel.Trace
import CourantKernel.Surrogate
import CourantKernel.Lanyon.LinearAdvection1D
import CourantKernel.ConvexUpdate
import CourantKernel.Upwind
import CourantKernel.AdvectionDiffusion
import CourantKernel.Harten
import CourantKernel.Minmod
import CourantKernel.Convergence
import CourantKernel.ConvergenceSigned
import CourantKernel.FloatBridge
import CourantKernel.FloatBridgeMultiStep
import CourantKernel.TotalError
import CourantKernel.Examples
import Lean.Elab.Command
import Lean.Util.CollectAxioms

namespace CourantKernel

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

audit_axioms 560 :
  CourantKernel.Examples.shiftForward_orderPreserving
  CourantKernel.Examples.shiftForward_translationEquivariant
  CourantKernel.Examples.shiftForward_supNormNonexpansive
  CourantKernel.Lanyon.LinearAdvection1D.fluxJump_eq_fluctuationSum
  CourantKernel.Lanyon.LinearAdvection1D.minmod_reconstruction_linearity
  CourantKernel.GridOperator.supNormNonexpansive_of_orderPreserving_of_translationEquivariant
  CourantKernel.StateDependentStencil.update_local_range
  CourantKernel.StateDependentStencil.update_global_range
  CourantKernel.StateDependentStencil.update_nonnegative
  CourantKernel.StateDependentStencil.update_eq_coefficientMatrix
  CourantKernel.StateDependentStencil.coefficientMatrix_rowStochastic
  CourantKernel.StateDependentStencil.update_massPreserving_of_inducedColumnStochastic
  CourantKernel.FixedStencil.update_orderPreserving
  CourantKernel.FixedStencil.update_translationEquivariant
  CourantKernel.FixedStencil.update_supNormNonexpansive
  CourantKernel.FixedStencil.update_massPreserving
  CourantKernel.StateDependentNegativeControl.exists_switchingStencil_with_contract_failures
  CourantKernel.SignedUpwind.courant_nonnegative
  CourantKernel.SignedUpwind.nonnegativeVelocityStencil_weight
  CourantKernel.SignedUpwind.negativeVelocityStencil_weight
  CourantKernel.SignedUpwind.update_of_nonnegativeVelocity
  CourantKernel.SignedUpwind.update_of_negativeVelocity
  CourantKernel.SignedUpwind.update_zeroVelocity
  CourantKernel.SignedUpwind.update_zeroTime
  CourantKernel.SignedUpwind.update_eq_nonnegativeVelocityStencil
  CourantKernel.SignedUpwind.update_eq_negativeVelocityStencil
  CourantKernel.SignedUpwind.update_orderPreserving
  CourantKernel.SignedUpwind.update_global_range
  CourantKernel.SignedUpwind.update_nonnegative
  CourantKernel.SignedUpwind.update_supNormNonexpansive
  CourantKernel.SignedUpwind.update_massPreserving
  CourantKernel.SignedUpwind.rusanovFlux_eq_numericalFlux
  CourantKernel.SignedUpwind.rusanovFlux_eq_fluctuationFluxes
  CourantKernel.SignedUpwind.Counterexample.negativeCourant_breaks_positivity
  CourantKernel.SignedUpwind.Counterexample.courantAboveOne_breaks_range_and_positivity
  CourantKernel.AdvectionDiffusion.diffusionStencil_weight
  CourantKernel.AdvectionDiffusion.nonnegativeVelocityStencil_weight
  CourantKernel.AdvectionDiffusion.negativeVelocityStencil_weight
  CourantKernel.AdvectionDiffusion.diffusionUpdate_eq_affine
  CourantKernel.AdvectionDiffusion.combinedUpdate_of_nonnegativeVelocity
  CourantKernel.AdvectionDiffusion.combinedUpdate_of_negativeVelocity
  CourantKernel.AdvectionDiffusion.diffusionUpdate_eq_stencil
  CourantKernel.AdvectionDiffusion.combinedUpdate_eq_nonnegativeVelocityStencil
  CourantKernel.AdvectionDiffusion.combinedUpdate_eq_negativeVelocityStencil
  CourantKernel.AdvectionDiffusion.diffusionUpdate_zeroDiffusivity
  CourantKernel.AdvectionDiffusion.diffusionUpdate_zeroTime
  CourantKernel.AdvectionDiffusion.combinedUpdate_zeroDiffusivity
  CourantKernel.AdvectionDiffusion.combinedUpdate_zeroVelocity
  CourantKernel.AdvectionDiffusion.combinedUpdate_zeroTime
  CourantKernel.AdvectionDiffusion.combinedCFL_zeroDiffusivity_iff
  CourantKernel.AdvectionDiffusion.combinedCFL_zeroVelocity_iff
  CourantKernel.AdvectionDiffusion.diffusionUpdate_orderPreserving
  CourantKernel.AdvectionDiffusion.diffusionUpdate_global_range
  CourantKernel.AdvectionDiffusion.diffusionUpdate_nonnegative
  CourantKernel.AdvectionDiffusion.diffusionUpdate_supNormNonexpansive
  CourantKernel.AdvectionDiffusion.diffusionUpdate_massPreserving
  CourantKernel.AdvectionDiffusion.combinedUpdate_orderPreserving
  CourantKernel.AdvectionDiffusion.combinedUpdate_global_range
  CourantKernel.AdvectionDiffusion.combinedUpdate_nonnegative
  CourantKernel.AdvectionDiffusion.combinedUpdate_supNormNonexpansive
  CourantKernel.AdvectionDiffusion.combinedUpdate_massPreserving
  CourantKernel.AdvectionDiffusion.Counterexample.diffusionNumberOne_breaks_range_and_positivity
  CourantKernel.AdvectionDiffusion.Counterexample.combinedNumberThree_breaks_range_and_positivity
  CourantKernel.PeriodicGrid.sum_cyclicShift
  CourantKernel.PeriodicGrid.forwardDifference_cyclicShift
  CourantKernel.PeriodicGrid.totalVariation_cyclicShift
  CourantKernel.PeriodicGrid.totalVariation_nonnegative
  CourantKernel.PeriodicGrid.totalVariation_constant
  CourantKernel.Harten.forwardDifference_incrementalUpdate
  CourantKernel.Harten.abs_forwardDifference_incrementalUpdate_le
  CourantKernel.Harten.totalVariation_incrementalUpdate_le
  CourantKernel.Harten.Certificate.tvd
  CourantKernel.Harten.upwindCoefficients_of_nonnegativeVelocity
  CourantKernel.Harten.upwindCoefficients_of_negativeVelocity
  CourantKernel.Harten.upwindCoefficients_zeroVelocity
  CourantKernel.Harten.upwindCoefficients_realize
  CourantKernel.Harten.upwindCoefficients_admissible
  CourantKernel.Harten.upwindCertificate_coefficients
  CourantKernel.Harten.upwind_tvd
  CourantKernel.Harten.combinedCoefficients_of_nonnegativeVelocity
  CourantKernel.Harten.combinedCoefficients_of_negativeVelocity
  CourantKernel.Harten.combinedCoefficients_zeroVelocity
  CourantKernel.Harten.combinedCoefficients_realize
  CourantKernel.Harten.combinedCoefficients_admissible
  CourantKernel.Harten.combinedCertificate_coefficients
  CourantKernel.Harten.combined_tvd
  CourantKernel.Harten.switchingCoefficients_branches
  CourantKernel.Harten.switchingCoefficients_is_stateDependent
  CourantKernel.Harten.switchingCoefficients_admissible
  CourantKernel.Harten.switchingCertificate_coefficients
  CourantKernel.Harten.switchingUpdate_tvd
  CourantKernel.Harten.antiDiffusiveCoefficients_not_admissible
  CourantKernel.Harten.antiDiffusiveUpdate_increases_totalVariation
  CourantKernel.Harten.antiDiffusiveUpdate_has_no_certificate
  CourantKernel.Minmod.leftReconstruction_eq_slope
  CourantKernel.Minmod.rightReconstruction_eq_slope
  CourantKernel.Minmod.interfaceStates_eq_slope
  CourantKernel.Minmod.numericalFlux_of_nonnegativeVelocity
  CourantKernel.Minmod.numericalFlux_of_negativeVelocity
  CourantKernel.Minmod.update_of_nonnegativeVelocity
  CourantKernel.Minmod.update_of_negativeVelocity
  CourantKernel.Minmod.update_zeroVelocity
  CourantKernel.Minmod.update_zeroTime
  CourantKernel.Minmod.update_constant
  CourantKernel.Minmod.update_massPreserving
  CourantKernel.Minmod.sourceMinmod_eq_zero_of_product_nonpositive
  CourantKernel.Minmod.sourceMinmod_between_zero_left
  CourantKernel.Minmod.sourceMinmod_between_zero_right
  CourantKernel.Minmod.sourceMinmod_signAgreement
  CourantKernel.Minmod.slope_between_leftDifference
  CourantKernel.Minmod.slope_between_rightDifference
  CourantKernel.Minmod.slope_signAgreement
  CourantKernel.Minmod.slope_zero_of_localExtremum
  CourantKernel.Minmod.adjacentSlopes_zero_of_forwardDifference_zero
  CourantKernel.Minmod.slopeJumpRatio_zero_of_forwardDifference_zero
  CourantKernel.Minmod.slopeJumpRatio_mul_forwardDifference
  CourantKernel.Minmod.slopeJumpRatio_bounds
  CourantKernel.Minmod.factor_bounds
  CourantKernel.Minmod.factor_mul_forwardDifference
  CourantKernel.Minmod.cfl_courant_le_twoThirds
  CourantKernel.Minmod.coefficients_of_nonnegativeVelocity
  CourantKernel.Minmod.coefficients_of_negativeVelocity
  CourantKernel.Minmod.coefficients_zeroVelocity
  CourantKernel.Minmod.coefficients_realize
  CourantKernel.Minmod.coefficients_admissible
  CourantKernel.Minmod.certificate_coefficients
  CourantKernel.Minmod.update_tvd
  CourantKernel.Minmod.Counterexample.alternatingState_totalVariation
  CourantKernel.Minmod.Counterexample.alternatingState_update_totalVariation
  CourantKernel.Minmod.Counterexample.alternatingState_endpoint_totalVariation
  CourantKernel.Minmod.Counterexample.aboveCFL_increases_totalVariation
  CourantKernel.Minmod.Counterexample.aboveCFL_not_tvd
  CourantKernel.Upwind1DConvergence.sample_shift
  CourantKernel.Upwind1DConvergence.update_exactState_apply
  CourantKernel.Upwind1DConvergence.courant_mul_dx
  CourantKernel.Upwind1DConvergence.truncation_apply
  CourantKernel.Upwind1DConvergence.remainder_bound
  CourantKernel.Upwind1DConvergence.truncation_supNorm_le
  CourantKernel.Upwind1DConvergence.error_supNorm_le
  CourantKernel.Upwind1DConvergence.upwind_global_error_bound
  CourantKernel.Upwind1DConvergence.upwind_convergence
  CourantKernel.Upwind1DConvergence.sample_shift_succ
  CourantKernel.Upwind1DConvergence.update_exactState_apply_neg
  CourantKernel.Upwind1DConvergence.courant_mul_dx_neg
  CourantKernel.Upwind1DConvergence.truncation_apply_neg
  CourantKernel.Upwind1DConvergence.truncation_supNorm_le_neg
  CourantKernel.Upwind1DConvergence.error_supNorm_le_neg
  CourantKernel.Upwind1DConvergence.upwind_global_error_bound_neg
  CourantKernel.Upwind1DConvergence.upwind_global_error_bound_general
  CourantKernel.Upwind1DConvergence.upwind_convergence_general
  CourantKernel.FloatBridge.binary64UnitRoundoff_pos
  CourantKernel.FloatBridge.binary64_two_mul_lt_one
  CourantKernel.FloatBridge.binary64_three_mul_lt_one
  CourantKernel.FloatBridge.two_factor_error_le
  CourantKernel.FloatBridge.three_factor_error_le
  CourantKernel.FloatBridge.two_factor_le_gamma
  CourantKernel.FloatBridge.three_factor_le_gamma
  CourantKernel.FloatBridge.convex_two_abs_le
  CourantKernel.FloatBridge.flCombine_error_le
  CourantKernel.FloatBridge.flUpdate_error_weighted
  CourantKernel.FloatBridge.flUpdate_error_le
  CourantKernel.FloatBridge.flUpdate_error_le_update
  CourantKernel.FloatBridge.flUpdateRoundedW0_error_le
  CourantKernel.FloatBridge.flUpdateRoundedW0_error_le_update
  CourantKernel.FloatBridge.update_supNorm_le
  CourantKernel.FloatBridge.iteratedUpdate_supNorm_le
  CourantKernel.FloatBridge.flUpdate_iterate_error_le
  CourantKernel.GridOperator.iterate_error_le
  CourantKernel.Upwind1DConvergence.interpolation_error_le
  CourantKernel.Upwind1DConvergence.truncation_interpolation_le
  CourantKernel.Upwind1DConvergence.upwind_error_le_of_initial
  CourantKernel.Upwind1DConvergence.upwind_error_le
  CourantKernel.Upwind1DConvergence.upwind_refinement
  CourantKernel.FloatBridge.flUpdate_solution_error_le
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
  CourantKernel.CenteredAD2.face_bounds
  CourantKernel.CenteredAD2.row_sum
  CourantKernel.CenteredAD2.row_nonneg
  CourantKernel.CenteredAD2.row_valid
  CourantKernel.CenteredAD2.flux_form
  CourantKernel.CenteredAD2.mass
  CourantKernel.CenteredAD2.range_preserved
  CourantKernel.CenteredAD2.stable
  CourantKernel.CenteredAD2.growth
  CourantKernel.CenteredAD2.stream_zero
  CourantKernel.CenteredAD2.run_mass
  CourantKernel.CenteredAD2.run_stable
  CourantKernel.Spectral.reconstruct
  CourantKernel.Spectral.diagonal
  CourantKernel.Spectral.centered
  CourantKernel.Spectral.binaryPower_eq
  CourantKernel.Spectral.synthesize_eq
  CourantKernel.Spectral.synthesize_mass
  CourantKernel.Residual.row_error
  CourantKernel.Residual.trajectory
  CourantKernel.Residual.verified_output
  CourantKernel.WaveFV.split_jump
  CourantKernel.WaveFV.flux_change
  CourantKernel.WaveFV.pure_stage
  CourantKernel.WaveFV.tv_average
  CourantKernel.WaveFV.pure_tvd
  CourantKernel.LimitedWave.plan_cfl
  CourantKernel.LimitedWave.realizes
  CourantKernel.LimitedWave.admissible
  CourantKernel.LimitedWave.tvd
  CourantKernel.LimitedWave.mass
  CourantKernel.Chebyshev.defect
  CourantKernel.WaveSystems.wave_plan_cfl
  CourantKernel.WaveSystems.interface
  CourantKernel.WaveSystems.cell_change
  CourantKernel.WaveSystems.periodic_sum
  CourantKernel.WaveSystems.rk_balance
  CourantKernel.WaveSystems.burgers_shock
  CourantKernel.WaveSystems.burgers_speed
  CourantKernel.WaveSystems.invert
  CourantKernel.WaveSystems.eigen
  CourantKernel.WaveSystems.maxwell_split
  CourantKernel.Walk.step_mix
  CourantKernel.Walk.walk_bound
  CourantKernel.Fluid.clamp_eq
  CourantKernel.Fluid.kinetic
  CourantKernel.Fluid.pressure_average
  CourantKernel.Fluid.magnetic_average
  CourantKernel.Fluid.discriminant
  CourantKernel.Fluid.fast_root
  CourantKernel.Fluid.fast_bounds
  CourantKernel.Phase.traces
  CourantKernel.Phase.euler
  CourantKernel.Phase.rk2
  CourantKernel.Phase.continuous_energy
  CourantKernel.BurgersDG.bounds
  CourantKernel.BurgersDG.simpson
  CourantKernel.BurgersDG.euler_mean
  CourantKernel.BurgersDG.blend
  CourantKernel.BurgersDG.rescale
  CourantKernel.BurgersDG.quadratic
  CourantKernel.BurgersDG.scaled_mean
  CourantKernel.ModalFlux.moment
  CourantKernel.ModalFlux.linear_test
  CourantKernel.ModalFlux.quadratic_test
  CourantKernel.TensorFlux.gradient
  CourantKernel.TensorFlux.moment_six
  CourantKernel.TensorFlux.triple_integral
  CourantKernel.TensorFlux.weak_volume
  CourantKernel.TensorFlux.merged_volume
  CourantKernel.TensorStep.contractive
  CourantKernel.TensorStep.dissipative
  CourantKernel.TensorStep.trig_bound
  CourantKernel.TensorStep.mixed
  CourantKernel.TensorStep.skew_cancel
  CourantKernel.TensorStep.directional
  CourantKernel.TensorStep.face_row
  CourantKernel.TensorStep.symbol_phase
  CourantKernel.TensorStep.symbol_bound
  CourantKernel.TensorStep.stable_mode
  CourantKernel.TensorStep.diagonal
  CourantKernel.TensorStep.diagonal_step
  CourantKernel.TensorStep.synthesize_eq
  CourantKernel.TensorStep.mass
  CourantKernel.MaxwellLine.project_euler_eq_minmod
  CourantKernel.MaxwellLine.project_ssprk2_eq_minmod
  CourantKernel.MaxwellLine.ssprk2_characteristic_tvd
  CourantKernel.MaxwellLine.ssprk2_pair_mass
  CourantKernel.MaxwellLine.ssprk2_longitudinal
  CourantKernel.MaxwellPlane.line_euler_longitudinal
  CourantKernel.MaxwellPlane.line_euler_component_sum
  CourantKernel.MaxwellPlane.euler_component_sum
  CourantKernel.MaxwellPlane.ssprk2_component_sum
  CourantKernel.MaxwellPlane.iterate_component_sum
  CourantKernel.MaxwellPlane.constantAcross_iff_embed
  CourantKernel.MaxwellPlane.euler_embed
  CourantKernel.MaxwellPlane.ssprk2_embed
  CourantKernel.MaxwellPlane.iterate_embed
  CourantKernel.MaxwellPlane.plan_cfl
  CourantKernel.MaxwellPlane.iterate_embed_characteristic_tvd
  CourantKernel.BurgersLine.difference_eq_zero_at_cut
  CourantKernel.BurgersLine.coefficients_eq_zero_at_cut
  CourantKernel.BurgersLine.guarded_public_waves_eq_native
  CourantKernel.BurgersLine.nativeMinmod_eq_source
  CourantKernel.BurgersLine.leftRatio_mul_difference
  CourantKernel.BurgersLine.rightRatio_mul_difference
  CourantKernel.BurgersLine.face_ratio_bounds
  CourantKernel.BurgersLine.reconstructed_jump
  CourantKernel.BurgersLine.volume_eq_cell_times_slope
  CourantKernel.BurgersLine.open_endpoint_slopes
  CourantKernel.BurgersLine.euler_eq_incremental
  CourantKernel.BurgersLine.euler_eq_flux_difference
  CourantKernel.BurgersLine.reconstructed_speed_le_bound
  CourantKernel.BurgersLine.abs_secant_le_speed
  CourantKernel.BurgersLine.coefficient_nonnegative
  CourantKernel.BurgersLine.face_coefficient_sum_le
  CourantKernel.BurgersLine.row_coefficient_sum_le
  CourantKernel.BurgersEvolution.totalVariation_periodic_eq
  CourantKernel.BurgersEvolution.totalVariation_open_eq
  CourantKernel.BurgersEvolution.euler_tvd
  CourantKernel.BurgersEvolution.euler_inRange
  CourantKernel.BurgersEvolution.euler_bounded
  CourantKernel.BurgersEvolution.ssprk2_inRange
  CourantKernel.BurgersEvolution.ssprk2_bounded
  CourantKernel.BurgersEvolution.ssprk2_tvd
  CourantKernel.BurgersEvolution.iterate_bounded
  CourantKernel.BurgersEvolution.iterate_inRange
  CourantKernel.BurgersEvolution.iterate_tvd
  CourantKernel.BurgersEvolution.euler_mass_balance
  CourantKernel.BurgersEvolution.euler_periodic_mass
  CourantKernel.BurgersEvolution.ssprk2_mass_balance
  CourantKernel.BurgersEvolution.iterate_mass_balance
  CourantKernel.BurgersEvolution.ssprk2_periodic_mass
  CourantKernel.BurgersEvolution.iterate_periodic_mass
  CourantKernel.BurgersPlane.euler_eq_mean
  CourantKernel.BurgersPlane.localSpeed_eq_zero_iff
  CourantKernel.BurgersPlane.euler_inRange
  CourantKernel.BurgersPlane.euler_bounded
  CourantKernel.BurgersPlane.ssprk2_inRange
  CourantKernel.BurgersPlane.ssprk2_bounded
  CourantKernel.BurgersPlane.iterate_bounded
  CourantKernel.BurgersPlane.iterate_inRange
  CourantKernel.BurgersPlane.euler_mass_balance
  CourantKernel.BurgersPlane.ssprk2_mass_balance
  CourantKernel.BurgersPlane.iterate_mass_balance
  CourantKernel.BurgersPlane.euler_periodic_sum
  CourantKernel.BurgersPlane.ssprk2_periodic_sum
  CourantKernel.BurgersPlane.iterate_periodic_sum
  CourantKernel.BurgersPlane.euler_reduce_x
  CourantKernel.BurgersPlane.euler_reduce_y
  CourantKernel.BurgersPlane.ssprk2_reduce_x
  CourantKernel.BurgersPlane.ssprk2_reduce_y
  CourantKernel.BurgersPlane.iterate_reduce_x
  CourantKernel.BurgersPlane.iterate_reduce_y
  CourantKernel.FastWave.discriminant_nonneg
  CourantKernel.FastWave.fastRoot_le_iff
  CourantKernel.FastWave.endpointSpeed_le_iff
  CourantKernel.FastWave.cleanedEndpointSpeed_le_iff
  CourantKernel.FastWave.faceSpeed_le_iff
  CourantKernel.FastWave.cleanedFaceSpeed_le_iff
  CourantKernel.MHD.turn_turn
  CourantKernel.MHD.pressure_turn
  CourantKernel.MHD.admissible_turn
  CourantKernel.MHD.speed_turn
  CourantKernel.MHD.flux_turn
  CourantKernel.MHD.face_turn
  CourantKernel.MHD.endpoint_admissible
  CourantKernel.MHD.speed_eq_max_endpoint
  CourantKernel.MHD.faceSpeed_le_iff
  CourantKernel.MHD.traces_ok
  CourantKernel.MHD.traces_turn
  CourantKernel.MHD.rotate_rotate
  CourantKernel.MHD.boundary_turn
  CourantKernel.MHD.balance_turn
  CourantKernel.MHD.euler_rotate
  CourantKernel.MHD.rk_rotate
  CourantKernel.MHD.advance_rotate
  CourantKernel.MHD.half_turn_preserved
  CourantKernel.BurgersCube.localSpeed_eq_zero_iff
  CourantKernel.BurgersCube.guarded_public_waves_eq_native
  CourantKernel.BurgersCube.euler_eq_mean
  CourantKernel.BurgersCube.euler_inRange
  CourantKernel.BurgersCube.ssprk2_inRange
  CourantKernel.BurgersCube.advance_inRange
  CourantKernel.BurgersCube.advance_bounded
  CourantKernel.BurgersCube.euler_periodic_sum
  CourantKernel.BurgersCube.ssprk2_periodic_sum
  CourantKernel.BurgersCube.advance_periodic_mass
  CourantKernel.BurgersCube.euler_reduce
  CourantKernel.BurgersCube.ssprk2_reduce
  CourantKernel.BurgersCube.advance_reduce
  CourantKernel.AdvectionCube.speedDenominator_eq_zero_iff
  CourantKernel.AdvectionCube.fluctuations_zero
  CourantKernel.AdvectionCube.guarded_public_waves_eq_native
  CourantKernel.AdvectionCube.cellFluxChange_eq_slope
  CourantKernel.AdvectionCube.lineChange_eq_fluxDifference
  CourantKernel.AdvectionCube.speedSum_eq_zero_iff
  CourantKernel.AdvectionCube.weights_form_convex_combination
  CourantKernel.AdvectionCube.line_courant_eq
  CourantKernel.AdvectionCube.weightedLine_eq_zero
  CourantKernel.AdvectionCube.euler_eq_weighted_lines
  CourantKernel.AdvectionCube.euler_zero
  CourantKernel.AdvectionCube.ssprk2_zero
  CourantKernel.AdvectionCube.advance_zero
  CourantKernel.AdvectionCube.euler_inRange
  CourantKernel.AdvectionCube.ssprk2_inRange
  CourantKernel.AdvectionCube.advance_inRange
  CourantKernel.AdvectionCube.advance_inRange_of_physical_steps
  CourantKernel.AdvectionCube.euler_periodic_sum
  CourantKernel.AdvectionCube.ssprk2_periodic_sum
  CourantKernel.AdvectionCube.advance_periodic_mass
  CourantKernel.ViscousLine.lf_split_general
  CourantKernel.ViscousLine.pinned_speed_bounds
  CourantKernel.ViscousLine.zero_pair_denominator
  CourantKernel.ViscousLine.zero_pair_fluctuations
  CourantKernel.ViscousLine.guarded_public_waves_eq_native
  CourantKernel.ViscousLine.pinned_reconstructed_split
  CourantKernel.ViscousLine.centered_flux_eq_gradient
  CourantKernel.ViscousLine.euler_eq_flux_difference
  CourantKernel.ViscousLine.euler_eq_add_average
  CourantKernel.ViscousLine.euler_eq_blend
  CourantKernel.ViscousLine.euler_zero_diffusion_weight
  CourantKernel.ViscousLine.diffusionWeight_bounds
  CourantKernel.ViscousLine.inviscid_blend_cfl
  CourantKernel.ViscousLine.euler_pure_averaging
  CourantKernel.ViscousLine.euler_inRange
  CourantKernel.ViscousLine.euler_tvd
  CourantKernel.ViscousLine.euler_periodic_mass
  CourantKernel.ViscousLine.ssprk2_inRange
  CourantKernel.ViscousLine.ssprk2_tvd
  CourantKernel.ViscousLine.ssprk2_periodic_mass
  CourantKernel.ViscousLine.iterate_inRange
  CourantKernel.ViscousLine.iterate_tvd
  CourantKernel.ViscousLine.iterate_periodic_mass
  CourantKernel.ColeHopf.phi_half_le
  CourantKernel.ColeHopf.hasDerivAt_phi_space
  CourantKernel.ColeHopf.hasDerivAt_phiX_space
  CourantKernel.ColeHopf.hasDerivAt_phiXX_space
  CourantKernel.ColeHopf.hasDerivAt_phi_time
  CourantKernel.ColeHopf.hasDerivAt_phiX_time
  CourantKernel.ColeHopf.phi_spatialDerivative_bound
  CourantKernel.ColeHopf.phi_periodic
  CourantKernel.ColeHopf.u_eq_phi_deriv
  CourantKernel.ColeHopf.u_periodic
  CourantKernel.ColeHopf.hasDerivAt_u_space
  CourantKernel.ColeHopf.hasDerivAt_deriv_u_space
  CourantKernel.ColeHopf.hasDerivAt_u_time
  CourantKernel.ColeHopf.viscous_burgers
  CourantKernel.ColeHopf.cellAverage_eq_log_difference
  CourantKernel.ColeHopf.field_speed_deviation
  CourantKernel.ColeHopf.pi_div_sixteen_lt_quarter
  CourantKernel.ColeHopf.cell_average_speed_deviation
  CourantKernel.ColeHopf.initial_speed_bound
  CourantKernel.ViscousGrids.line_admissible
  CourantKernel.ViscousGrids.euler_eq_mean
  CourantKernel.ViscousGrids.directionalChange_eq_flux_difference
  CourantKernel.ViscousGrids.euler_eq_flux_divergences
  CourantKernel.ViscousGrids.euler_periodic_mass
  CourantKernel.ViscousGrids.ssprk2_periodic_mass
  CourantKernel.ViscousGrids.iterate_periodic_mass
  CourantKernel.ViscousGrids.euler_inRange
  CourantKernel.ViscousGrids.ssprk2_inRange
  CourantKernel.ViscousGrids.iterate_bounded
  CourantKernel.ViscousGrids.iterate_inRange
  CourantKernel.ViscousGrids.axis_pde
  CourantKernel.ViscousGrids.diagonal_time_deriv
  CourantKernel.ViscousGrids.diagonal_spatial_derivs
  CourantKernel.ViscousGrids.diagonal_pde
  CourantKernel.ViscousGrids.axis_field_speed_bound
  CourantKernel.ViscousGrids.diagonal_field_speed_bound
  CourantKernel.Pulse.advance_eq_limitedWave
  CourantKernel.Pulse.iterate_mass
  CourantKernel.Pulse.iterate_step_tvd
  CourantKernel.Pulse.iterate_tvd
  CourantKernel.GeneratedMaxwell.reconstruct_eq
  CourantKernel.GeneratedMaxwell.fluctuations_eq
  CourantKernel.GeneratedMaxwell.volume_eq
  CourantKernel.GeneratedMaxwell.euler_eq
  CourantKernel.GeneratedMaxwell.ssprk2_eq
  CourantKernel.GeneratedMaxwell.iterate_component_sum
  CourantKernel.GeneratedMaxwell.iterate_embed_characteristic_tvd
  CourantKernel.GeneratedBurgers.reconstruct_eq
  CourantKernel.GeneratedBurgers.faceFlux_eq
  CourantKernel.GeneratedBurgers.faceFlux_entropy
  CourantKernel.GeneratedBurgers.cut_face_eq
  CourantKernel.GeneratedBurgers.transfer_eq
  CourantKernel.GeneratedBurgers.euler_eq
  CourantKernel.GeneratedBurgers.ssprk2_eq
  CourantKernel.GeneratedBurgers.euler_mass_balance
  CourantKernel.GeneratedBurgers.ssprk2_mass_balance
  CourantKernel.GeneratedBurgers.iterate_mass_balance
  CourantKernel.GeneratedBurgers.iterate_inRange
  CourantKernel.GeneratedBurgers.iterate_tvd
  CourantKernel.GeneratedBurgersWaves.wave_flux_difference
  CourantKernel.GeneratedBurgersWaves.open_cut
  CourantKernel.GeneratedBurgersWaves.wave_flux_difference_with_cuts
  CourantKernel.GeneratedBurgersWaves.reconstruct_eq
  CourantKernel.GeneratedBurgersWaves.waves_eq
  CourantKernel.GeneratedBurgersWaves.copied_endpoints
  CourantKernel.GeneratedBurgersWaves.cut_waves_eq_zero
  CourantKernel.GeneratedBurgersWaves.transfer_eq
  CourantKernel.GeneratedBurgersWaves.euler_eq
  CourantKernel.GeneratedBurgersWaves.ssprk2_eq
  CourantKernel.GeneratedBurgersWaves.transferIncrement_eq_shared
  CourantKernel.GeneratedBurgersWaves.iterate_eq_shared
  CourantKernel.GeneratedBurgersWaves.iterate_mass_balance
  CourantKernel.GeneratedEuler.pressure_eq
  CourantKernel.GeneratedEuler.valid_iff
  CourantKernel.GeneratedEuler.rawTraces_eq
  CourantKernel.GeneratedEuler.physical_flux_eq
  CourantKernel.GeneratedEuler.acoustic_radius_eq
  CourantKernel.GeneratedEuler.physical_speed_eq
  CourantKernel.GeneratedEuler.face_speed_eq
  CourantKernel.GeneratedEuler.laxFace_eq
  CourantKernel.GeneratedEuler.flatten_iff
  CourantKernel.GeneratedEuler.traces_eq
  CourantKernel.GeneratedEuler.traces_admissible
  CourantKernel.GeneratedEuler.copied_traces
  CourantKernel.GeneratedEuler.directional_rate_eq_waves
  CourantKernel.GeneratedEuler.sweep_traces_clamped
  CourantKernel.GeneratedEuler.stencil_rate_eq_waves
  CourantKernel.GeneratedEuler.planar_rate_eq_waves
  CourantKernel.GeneratedEulerWaves.waves_eq_fluxes
  CourantKernel.GeneratedEulerWaves.waves_sum
  CourantKernel.GeneratedEulerWaves.zero_endpoint_waves
  CourantKernel.GeneratedEulerWaves.internal_change_eq
  CourantKernel.GeneratedEulerWaves.carry_eq
  CourantKernel.GeneratedEulerWaves.directional_update_eq
  CourantKernel.GeneratedEulerWaves.accumulated_rate_eq
  CourantKernel.GeneratedEulerWaves.copied_raw_traces
  CourantKernel.GeneratedEulerWaves.directional_rate_eq_conservative
  CourantKernel.GeneratedEulerWaves.stencil_rate_eq_conservative
  CourantKernel.GeneratedEulerWaves.singleton_rate_zero
  CourantKernel.GeneratedEulerWaves.planar_rate_eq_conservative
  CourantKernel.MatrixWave.projection_partition
  CourantKernel.MatrixWave.flux_projection_difference
  CourantKernel.MatrixWave.strict_minmod_eq
  CourantKernel.MatrixWave.reconstruct_eq_canonical_basis
  CourantKernel.MatrixWave.signed_wave_sum
  CourantKernel.MatrixWave.line_change_sum_zero
  CourantKernel.MatrixWave.line_euler_sum
  CourantKernel.MatrixWave.plane_euler_sum
  CourantKernel.MatrixWave.line_step_sum
  CourantKernel.MatrixWave.plane_step_sum

end CourantKernel
