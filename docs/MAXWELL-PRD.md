# Maxwell characteristic checks

The [diagonal wave benchmark](../benchmarks/lanyon/maxwell/README.md) uses
characteristic minmod reconstruction, signed transverse fluctuations and
a two-stage Runge–Kutta update. The following checks apply to the existing
native CK solver. Keep all solver files unchanged.

## Exact one-dimensional update

Use a periodic line of paired electric and magnetic fields, with sign
s = +1 for (Ey,Bz) in x and (Ez,Bx) in y and s = −1 for (Ez,By)
in x and (Ex,Bz) in y. For the two transverse characteristic variables
p = e + s b and m = e − s b, compute independent minmod reconstructions.
Decode the traces, apply the physical signed jump split and within-cell
flux change, and use the original SSPRK2 formula.

Prove in Lean that projection of this physical stage equals the scalar
wave stages for speeds +1 and −1. Derive the identity for the full step,
nonincrease of periodic total variation for each characteristic under
the scalar minmod CFL bound, and conservation of both physical component
sums. Account for the stationary longitudinal fields. These results
apply to each directional problem. They do not prove total variation
control of the two-dimensional unsplit solver.

## Execution check

Independently replay the actual unsplit 2D binary64 update in Lean Float.
Both spatial contributions use the same stage input. Apply them in x then
y order. Compare the six component bit patterns in every cell after each
complete SSPRK2 step with the native CK observer. Use the step count and
binary64 scale from the native plan, checked separately against the time
and CFL specification. Compile the test C with -fno-fast-math and -ffp-contract=off.
Use the same flags for a compiled Lean replay. Test finite fields and
finite intermediate values only. Bound the fixture amplitudes or reject
nonfinite intermediates. Do not model NaN behavior of fmin or fmax.
Implement the Lean minmod through ordered comparisons, with mathematically
zero branches returning positive zero. Record every difference of zero
sign separately, allowing equivalence only when both values are zero.
Require exact equality of bits for all other finite values. Reject nonfinite states, incomplete records, altered
bits and missing or duplicated steps. Bind the source and the test inputs
to a replayable record.

Exercise both coordinate axes and propagation signs, the two transverse
polarizations, nonzero stationary longitudinal fields, a periodic seam,
a seeded dense case, mixed polarization and the original diagonal wave.
This check concerns the recorded finite executions. It gives no general
compiler, rounding, stability or continuous-solution guarantee.
