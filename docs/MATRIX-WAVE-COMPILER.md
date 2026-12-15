# Compile constant linear systems from flux matrices

Test generalization beyond the four existing tasks. Start with a
bounded compiler for one or two periodic dimensions and one to six
components. Accept exact rational constant flux matrices whose
characteristic speeds are in {−1,0,1}. Require A³=A on each axis.
For this first backend require symmetric matrices and independent
single-component or disjoint two-component modes with unit couplings
of either sign. Reject any unsupported system explicitly. The axes can
couple different components. Use the same finite volume wave method,
component-pair characteristic minmod, both signed fluctuations,
internal flux change and unsplit SSPRK2 on a unit periodic domain.

## Front end and contract

One CLI accepts a versioned JSON specification and emits into a new
directory. The same command can regenerate the four existing tasks
using explicit named presets and their existing generators. Check
the emitted C and Lean bytes against the archived versions. Label
these as separate backends. Presets do not count as generalization.
The matrix backend has no equation, grid, initial state or test-name
branches. No hardcoded acoustic or Maxwell matrices. Reject duplicate
keys, unbounded dimensions, inexact parameters and unsupported modes.

Derive the two polynomial signed flux projections and the stationary
projection by exact arithmetic. Derive canonical rational characteristic
coordinates and prove the reconstruction uses the required basis,
since projection equality cannot validate a nonlinear limiter.
Search equivalent expressions with common arithmetic, show distinct
costs and select deterministically. Use one checked graph for scalar
operations, including operand order. Emit strict C and Lean real
definitions. For each instance check Lean equalities to an independent
matrix method, the signed sum identity and periodic conservation of the
full step. Audit signatures, axioms and the relation to actual solver
calls. No compiler correctness or universal floating-point theorem.

## Generalization experiment

First verify on explicit signed diagonal and paired synthetic systems,
including signed zero, stationary modes, permutations, singleton lines
and both dimensions. Test rejection of a flipped sign, dropped internal
term, wrong direction and an unrelated mixture of equal-speed modes.
Freeze source and protocol hashes before creating final input fixtures.
Use a separately authored 2D linear acoustics instance, plus a new
permutation and sign convention. The target family is known in advance.
Only the concrete fixtures are withheld. Do not use them to change the
frozen compiler. Archive any failure and classify later repairs as
follow-up work. Compare generated C against an independent Lean Float
model in bits on finite nontrivial fixtures through both stages. Test
a smooth travelling wave in both axes against analytic cell averages
at grids 32,64,128,256, fixed final time 1/4 and Courant number 1/4
per axis. Report all errors and require L1 order at least 1.65 on the last doubling for each axis and diagonal test.
Check a stationary mode. Document exact initialization, error norm
and convergence conditions before the freeze. No speed or hosted claim.

## Precise restrictions

Require a symmetric signed partial permutation on each axis. Check A³=A
as a redundant diagnostic. For pair i<j with off-diagonal sign s,
use coordinates (q_i + s q_j)/2 and (q_i − s q_j)/2 in that order,
recovering their sum and s times their difference. Keep singleton
coordinates unchanged. Prove that componentwise limiting in this
fixed basis matches a reference defined directly on each block
for all neighbor triples. Forbid mixing repeated eigenvalues across
different blocks. Prove full-step equality including minmod and both
SSPRK2 stages. Only accept candidates that preserve an explicit
arithmetic evaluation order. Share identical ordered subexpressions.
Compile with -fno-fast-math -ffp-contract=off. Independently implement
a generic Lean Float interpreter from the matrix blocks and specified
operation order, without reading compiler graphs. Supply initial states
and parameters as identical bits. Require bit equality for this order.

Before freezing, calibrate on a signed pair with speed one in x,
then on a commuting diagonal case with the same pair in both axes.
Report calibration failures before changing any criterion. Add a
separate unlimited centered-slope numerical control with last order
at least 1.95. Use a mode cos(2π(k·x−λt)) times an eigenvector of
k_x A_x + k_y A_y with maximum absolute entry one and nonzero λ.
Use analytic cell averages including a sinc factor per nonzero wave
number. Compare to true cell averages at final time using the largest
component mean absolute error. Require decreasing errors on each
refinement and compute log2 ratios. Use k=(1,0),(0,1),(1,1) for
acoustics. The oblique case must involve noncommuting axes.
Include a separate four to six component held-out system and sign
permutations derived deterministically from the compiler freeze
SHA-256. Check these additional systems on nonconstant finite
dyadic inputs against independent stage replay and real proofs.
No claim that the target family itself was a surprise.

Use the nearest binary64 value 0x1.6a09e667f3bcdp+0 for √2 in the
oblique acoustic reference. Require noncommuting axes in the
hash-derived test. Resample deterministically if needed. For minmod
use strict positive and negative branch tests. Otherwise return +0.
Resolve ties by choosing the first argument.
