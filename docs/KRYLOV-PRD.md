# Variable-flow polynomial synthesis

Offer an opt-in Krylov solver for the existing steady periodic AD2 operator A.
Keep the existing execution paths unchanged. For each tracer construct a
bounded Arnoldi basis V and projected matrix H. Advance reduced coordinates
by K applications of H and reconstruct the final field. Use the actual
stored rows for either provider. Retry the affected tracer with ordinary
steps on numerical failure or excess estimated absolute error.

Prove in Lean the exact residual transfer from a candidate trajectory to
A^K u, in the sup norm with nonnegative entries and row sums at most rho, including
initial error, every step defect and final reconstruction error. Give an
independent executable exact rational check for small examples, including
rejection of altered evidence. Native estimates use measured basis defects
and numerical allowances. They are diagnostics, not rigorous floating-point
certificates or continuum bounds.

Run the existing pinned Lanyon builder and CK builder through both algorithms.
Use one thread, one binary, identical memory conditioning and the same
full outputs. Time fresh plan through disposal and reuse after one different
input, including all error estimation and fallback costs. Use all 24 orders
of four arms per condition, balanced by process. Use 128², D=.002, T=1,
one smooth cell-averaged tracer per case, vortex and shear, two modes
(1,0) and (2,1) and six phases (multiples of π/6). Use an independent
Fourier RK4 reference. Require max absolute continuum discrepancy ≤.01,
Krylov discrepancy vs own repeated output ≤.001 + 1e-10. Report mass drift,
range and fallback counts and both timings. Separate source and algorithm
effects. No production speed or general acceleration claim.
## Reproducibility and acceptance

Use the schedule from benchmarks/synthesis/design.py with seed 412657,
substituting krylov for auto. Pair index 0..23 maps in lexicographic order
to (vortex or shear, mode, phase). Each case gets one of 24 permutations
per condition. Use six serial processes, four cases per process. K=146.
Use the same memory sweep, warm-up and timer rules as the synthesis trial.
Require every krylov arm to execute Arnoldi. Zero fallbacks allowed for a
speed claim. If it misses, retain negative results, report fallback counts
and separate accuracy for accepted trials. Require the estimated bound to
cover the measured discrepancy in every accepted benchmark run.

Periodic unit square. Vortex v=(sin X cos Y, −cos X sin Y)/(2π), shear
v=(sin Y,0)/(2π), X=2πx,Y=2πy. Use R12 face averages from corner stream
differences. Initial field 0.5 + 0.5 cos(mX+lY+phase), exact cell averages.
Unaliased Fourier Galerkin RK4 with explicit mode coupling, cutoff 48 and
1200 steps. Check complex cell averages against cutoff 32 with 600 steps,
maximum change ≤1e-5. Include .0001 reference allowance in .01 gate.
Use maximum degree 64 and absolute tolerance .001. Cap extra workspace at
68 doubles per cell plus 64 KiB and 64 bytes per tracer. Verify stored
nonnegative coefficients and estimate maximum row sum conservatively.
Reject invalid operators. Test a rough field at degree 1 for mandatory
fallback. Independent verification replays dyadic rounded updates using
exact integers and propagates a rational error budget. It includes final
difference to the supplied output. No native proof claim.

Recover the case index as 4 × VELOCITIES.index(velocity) + phase from the original schedule.
