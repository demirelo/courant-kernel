# Use both Euler fluctuations in the update

The [linear benchmark rubric](https://lanyon.ai/research/linear-benchmarking/)
requires computing two fluctuations and using them to update the cells.
The [nonlinear comparison](https://lanyon.ai/research/nonlinear-benchmarking/)
applies this criterion to nonlinear solvers. The shared numerical flux
proved in R38 is algebraically equivalent. Test a second mode that
actually uses both signed fluctuations in the C sweeps.

## Scope

Keep R38 and all previous evidence intact. Generate new sweeps for both
axes with the same R38 reconstruction, guard, state layout, boundary
transfers, adaptive step control, parallel partitions and SSPRK2 driver.
Authenticate every source splice and retain byte identity elsewhere.
One shared sweep template must consume either the generated components
or the pinned Lanyon reconstruction, physical flux, speed and BOTH public
directional fluctuation routines. Match speed and stage decisions on
applicable fixtures. Require independent component agreement before any
speed claim. Allow the compiler to optimize both builds equally.

## Synthesis

Derive a pair of linear expressions in the flux difference and the
maximum endpoint speed times the state jump by exact coefficient
matching. Require w⁻ = LF − F_left and w⁺ = F_right − LF independently.
Check their sum and dissipation signs. Rank eligible explicit wave
schedules by static arithmetic cost, with deterministic tie breaking.
Record schedules, costs, constraints and selection. Require at least two distinct
costs and live rejection of sign and axis errors. Use a single graph
for the Lean real and C wave, carry, internal change, directional
rate and accumulated rate terms. Keep the initial incoming wave
and the final incoming left-going wave zero at copied endpoints. In each cell
use the incoming right-going fluctuation, the flux change across its
two traces and the right-face incoming left-going fluctuation. Scale their sum
by minus the cell count in that direction. Support one-cell lines.
An implementation may keep the incoming wave plus the internal term
in the existing carry buffer. Eligibility requires two materialized wave nodes that feed the
update. Reject a shared LF flux node or an unused wave. Test zero
endpoint jumps. The 1e−9 balance uses independent domain differences
against the two stage weighted physical fluxes at copied endpoints.

## Proof and tests

Use Lean to prove the new wave expressions, carry and cell update
agree over the reals with the R38 conservative form at both boundaries
and interior cells. Prove copied ghosts give zero endpoint slopes.
Include the singleton and the sum of directions.
Audit signatures, axioms and a failing mutation. No global convergence,
positivity, compiler or binary64 theorem. Compare generated C directly
against an independent Lean Float evaluation in every bit on both axes, signed
zeros, admissible transverse states, guarded traces, thin and rectangular
grids, directional and combined rates. Test executed mutations that
remove each wave and the internal term on each axis in the sweeps.
Exercise the actual public fluctuation calls, including a negative
control on each sign and axis. Reuse the small complete R38 cases,
including retries, both exact 1D tests, rotation and symmetry.
For both builds enforce the original Euler plan for 100² through
800², the 5e−8 maximum absolute gap on conserved fields and pressure,
and equal policy counts on compared runs. Enforce the same 5e−8 field limits against the archived
R38 grid at 800². Require component agreement within 5e−13 on
the existing independent component probes. Use identical Clang C11
-O3 -flto -fno-fast-math -ffp-contract=off flags and inlining policy
inside one linked library.
Inspect optimized IR or assembly for live signed contributions on both
paths before timing. Record source-level flux and speed recomputation
counts per face for the public calls and generated path. Distinguish
source counts from compiler optimizations. Do not demand bit equality between different
arithmetic schedules. Defer timing until both pass and reviewers
approve a separate preregistration. Report adapter costs and distinguish
local measurements from the hosted benchmark.
