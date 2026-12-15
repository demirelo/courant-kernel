# Synthesize an inviscid Burgers update

Generate a finite-volume solver component for both cases in the
[Lanyon Burgers study](https://lanyon.ai/research/burgers-equation/).
Use the original [CK tests](BURGERS-PRD.md), full error gates and public pin.
Keep the same minmod, local LF, open or periodic boundaries and SSPRK2.
Target the spatial operator. Supply the existing common driver.
Do not tune with timing or fixture outputs.

## Exact search

Use a structured specification for f(q) = q²/2, speed max(|l|, |r|)
and two signed fluctuations. Treat speed as an independent algebraic
atom s during coefficient matching so the identity holds for every s. Derive coefficients in a sparse quadratic
basis over the rationals by equating coefficients of the conservative
face difference with the two signed fluctuations plus volume. Require F(q,q)=f(q) to fix the constant. Search
at least the direct fluctuation schedule and a single shared face flux
schedule. Include factored and expanded expressions. Use a deterministic
cost of scalar operations plus scratch reads and writes, compare exact coefficients before scoring and
report rejected candidates, costs and tie breaks. Test a held-out flux
coefficient in the algebra engine alone. Emit a typed expression graph
for reconstruction, shared face, boundary and cell update with SHA-256
binding to generated C and Lean. Reject invalid inputs and graph edits.
Use the existing driver ABI and fresh allocation for all variants.
Permit schedule-specific scratch use and traversal within the operator.

## Verification

Prove in Lean over the reals that the emitted expressions give the
BurgersLine Euler and SSPRK2 map for all states, both boundaries,
including the cut face and transfer. Transfer repeated mass balance,
range and TVD under existing hypotheses. Prove the local quadratic entropy
inequality (r−l) F* ≤ (r³−l³)/6 for the accepted two-state face flux. This last result covers
the interface only. Audit theorem signatures and axioms, include a
positive-scale example and reject an altered Lean expression.
Independently implement the selected arithmetic in Lean Float. Compare
all binary64 bits of both Euler stages and the complete step and boundary
transfer with actual C on every accuracy trajectory and small adversarial
grids. Check the final driver and accumulated mass bits. Add independent
dyadic rational stencil tests and executable mutations of sign, dissipation,
limiter, open face, seam, update and dispatch. Compare the complete fields
of all three paths under existing numerical gates, allowing roundoff from
algebraic reassociation. No claim of compiler correctness.

## Measurement

Use the clocks, compiler, controls, randomization, failure policy and
statistics of the [Maxwell protocol](MAXWELL-GENERATED-TIMING.md).
The following rules replace its workload and equality checks for the four
existing N=128 cases, versus pinned adapted C and handwritten CK separately.
Use fresh plans and fixed batches of 128 solves per timed block per path.
For each pair use the same ordered 128 distinct inputs, each multiplied
by an exact factor 1-k/65536 for k=0..127. Cycle their order by pair
index. Warm up on k=128..255. Keep the grid, speed bound and step
count fixed. Report these variations separately from canonical accuracy.
First prevalidate every varied field, mass and plan including the
35-step short case. Require maximum absolute differences ≤1e−10 across
all paths for each final field and mass. Freeze separate untimed
outputs for every case, method and k. Verify every timed result against
those bytes including signed zeros. Verify the plan and pointer on
each solve. Preallocate 128 separate rows per input and output array.
Use 128 mass and plan slots too, all at the same addresses within the pair.
Poison before the clock and check after the clock. Check stepwise TV,
extrema and mass at 1e−11 on canonical and scaled trajectories.
Time all work from create through destroy per solve under one block clock.
The block replaces Maxwell's single solve as timing unit. Apply the
0.5 ms floor to the entire block. Use 24 pairs in each of two processes
for each of eight decisions. Only the four adapted C comparisons assess
the public components. Four CK comparisons assess synthesis gains.
Use the same input and output addresses, inspect the binary for real loops and arithmetic (record vectorization) and verify runtime dispatch. Freeze before timing. Retain all
failures, require both processes and both orders. Report the numerator
as baseline. No inference about hosted Lanyon performance or generation.
