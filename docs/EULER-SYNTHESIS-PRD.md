# Synthesize 2D ideal gas Euler components

Target the four-quadrant problem on the [existing CK grid](../benchmarks/lanyon/euler/PLAN.md).
Generate the components used by the current unsplit, adaptive SSPRK2
driver. Keep the driver, retries, flattening, gamma 1.4, physical
state order, outflow ghosts and both step bounds intact. Do not change
the frozen original source or create a separate driver.

## Search and connection to C

Use a structured specification with four conserved components and
two normal directions. Derive the momentum permutation and pressure
term from the axis. Solve for the sparse numerical flux in the independent
basis of left and right physical fluxes and speed times state jump by
matching exact coefficients of both waves. Test a held-out direction
permutation. Enumerate equivalent minmod and speed expressions, and
factored and split wave costs. Record and reject changes in signed state
or flux routing. Require a deterministic operation count and tie-break.
Report unconstrained minimizers first. Minimize the cost among schedules
that preserve the native bit order of each scalar output. Include
multiple sharing candidates such as reusing the same velocity, pressure
and slope versus recomputing. Require distinct eligible costs. Do not
claim an unconstrained optimization if its winner differs. Emit C and
Lean real terms from one checked scalar graph. Hash the graph, both
outputs and source dependencies.

Bind to the existing full CK solver by replacing exactly the range from
the pressure definition up to but excluding sweep_x in a temporary
translation unit. Emit pressure, validity, raw_traces, physical,
traces and lax_face. The physical function uses the supplied pressure
from the checked trace wrapper. If either trace fails density or pressure
admissibility, flatten both to the center. Model this branch directly
in Lean. Finite tests apply only to the binary64 code and replay.
Keep the sweep handwritten. Model its local flux difference separately
and bind it directly with independent Lean Float rates. Compare
live C rates after the x sweep and after the combined x and y sweeps
against Lean Float on both small full grids and thin grids. Include
interior and all copied-boundary cells, both native and generated
component builds and an executed C sweep sign mutation. Preserve x
then y accumulation order, the factor nx or ny and incoming minus
outgoing. The sweep stays handwritten in both builds. Require source digests, unique anchors,
exact replacement and byte identity outside the replaced sections.
Keep an untouched CK and public-component control in separate builds.

## Verification

Prove the generated conserved-state reconstruction, physical flux, max
characteristic speed and LF interface expressions in Lean against
independent definitions for both axes and all four components. Include
the equivalence of |v| + c to max(|v−c|, |v+c|) for c nonnegative.
Use the R37 wave identity to prove the local directional update
including the interior volume. Prove the copied-boundary case and
that reverting both traces if either is invalid to an admissible cell restores
trace admissibility. No global positivity or full Euler solver theorem.
Audit exact public signatures and axioms. Require a positive pressure,
nonzero transverse example and an actual Lean mutation failure.

Compile strict C with contraction disabled. Compare generated C to
independent Lean Float on both axes for signed dyadics, pressure and
limiter branches, sound speed, nonzero transverse momentum, LF flux
and the fallback guard. Specify fmin/fmax zero signs to match strict Clang on the measured
host and check both argument orders with runtime data. Exclude nonfinite inputs and
nonfinite arithmetic from agreement claims. Include signed zero,
thin-grid orientations,
and actual selected driver calls from the quadrant and retry fixtures.
Require bit agreement with handwritten CK for all components, complete
final fields, counters and diagnostics across the existing small
regressions including the 4 by 3 retry and flattening case. Run
actual C mutations for wrong pressure axis, omitted transverse flux,
speed, dissipation sign, limiter branch, cut, guard and driver dispatch.
Check that the public-component control agrees under the existing Euler
acceptance conditions on the applicable fixtures. Preserve failures.
Reserve the 800² time comparison for a separate reviewed protocol.
