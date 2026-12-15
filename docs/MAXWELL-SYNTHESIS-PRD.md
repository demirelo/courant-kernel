# Generate a Maxwell operator from the flux matrices

## Scope

Target the two-dimensional diagonal vacuum wave in [Lanyon’s linear
benchmark](https://lanyon.ai/research/linear-benchmarking/). Build on the current CK plane and trace studies. Keep the
unit periodic square, six physical components, normalized speed one,
characteristic minmod, unsplit x then y subtraction and two-stage
SSPRK2. The first milestone is operator synthesis and verification.
Full solver generation and runtime comparisons require subsequent
acceptance tests.

## Synthesis

Take the two physical 6 by 6 flux matrices in the fixed physical order
Ex, Ey, Ez, Bx, By, Bz. Validate against an independent signed Maxwell
specification. Reject a swapped axis, unexpected sign, missing component
or unsupported coefficient. For each axis use the exact
projectors P+ = (A² + A)/2, P− = (A² − A)/2 and P0 = I − A².
Check idempotence, orthogonality, sum and A = P+ − P−. The plus
fluctuation uses P+ and the minus fluctuation uses −P−. Use the
projected jump in the existing signed split. Retain zero longitudinal
dissipation. Search for primitive sparse left
eigenvectors for speeds −1, 0 and +1 over coefficients {−1, 0, 1}.
Require a complete basis with an exact inverse. Within each moving
subspace accept only minimum-support eigenvectors with one electric
and one magnetic coefficient of magnitude one. Require distinct
supports for the two independent pairs. Use singleton coordinate
vectors for the stationary subspace. Fix normalization
and sign by the electric component. Minmod is nonlinear, so mixing
degenerate eigenvectors can change the limited method.

Run a second synthesis test with a held-out z-axis flux matrix.
Derive it by rotating the coordinates and test against an independent
signed formula for Ex, By and Ey, Bx. Keep the matrix and the expected
output outside the generic search. Use z for a test of the operator
only. Do not extend the spatial solver to three dimensions.

Enumerate basis row permutations with the matching inverse column
permutation and exact ordered common subexpressions under a
declared scalar operation count with deterministic tie breaking.
Share expressions within each partition only. Enforce the original
binary64 operation order before scoring any candidate.
Record candidates, cost, chosen basis, inverse and projectors. Do not
choose by measured runtime or training on the fixture. Emit a typed
scalar expression graph with both axes, neighboring values, projection,
limited traces, signed fluctuations and within-cell volume. Preserve
the original binary64 ordering for moving modes. Eliminate unused
longitudinal calculations only after proving their outputs vanish.
Use literal +0.0 for longitudinal traces. Keep the order and signs of
the wave and volume operations on those zeros, including −0.0.
Use bit-level tests for every longitudinal signed-zero combination
on both axes. Do not replace zero products by constants or reassociate.
Partition the expression graph into MX2_RECONSTRUCT, MX2_WAVES and
MX2_VOLUME. Bind the graph and both emitted sources by SHA-256.
Reject missing, duplicated, mistyped and cyclic nodes.

## Mathematical checks

Generate C and Lean Real from that same graph. Use the existing shared
spatial traversal. Prove that the emitted reconstruction and fluctuations
on projected traces and volume agree with the independent MaxwellLine
definitions on both axes. Prove equality of the resulting unsplit Euler
operator and full SSPRK2 update with MaxwellPlane on every grid and
state. Transfer repeated component conservation. Transfer characteristic
variation only for line embeddings under the proved CFL. Audit the actual
generated definitions with warning-fatal Lean and the repository axiom
allowlist. Require a concrete example with positive scale. Make no
claim of general two-dimensional TVD or energy conservation.

## Implementation tests

Compile strict C without contraction or fast math. Compare all
nonzero results exactly with a rational calculation using dyadic test
inputs k/16 for |k| ≤ 32. Compare zero signs separately with the
original C. Include basis vectors, both signs
of each characteristic, mixed polarizations and varying longitudinal
components. Compare both Euler stages and complete output bits with
the original C driver for all 13 Maxwell replay cases. Use the existing
independent Lean Float replay for each completed step including the 100²
diagonal wave. Recheck its accuracy and phase criteria. Preserve every
failure. Mutation tests must catch a swapped axis, sign, characteristic
pair, fluctuation speed, volume term, projection, neighbor or driver
dispatch, and an ineligible mixed eigenbasis. Run the mutated C code
and fail at least one changed real graph identity in Lean.

Reserve hosted generation cost and comparative runtime claims.
