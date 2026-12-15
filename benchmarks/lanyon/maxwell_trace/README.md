# Native Maxwell execution traces

The runner compares the existing native CK Maxwell solver with a separate
Lean Float replay. Both programs start from the same binary64 field. The
native observer captures step zero and each completed SSPRK2 step. The
Lean program reconstructs both directional contributions from the same
stage input and applies the contributions in x-then-y order.

The primary fixture uses the original diagonal wave on a periodic 100²
grid, with final time 0.137 and CFL limit 0.4. The runner uses the original
benchmark's exact cell-average formula to construct the fixture. It
independently checks the time step count, time step and stored per-axis
scale before passing the scale bits to Lean. Both compilers use
`-fno-fast-math -ffp-contract=off`. The archive records their versions,
actual frontend targets and checks of the floating-point options.

Additional fixtures exercise both signs on both axes and both transverse
polarizations, varying longitudinal fields, a periodic corner impulse,
mixed polarization, seeded dense fields and signed-zero input. The axis
checks compare each characteristic with a separate scalar numerical
update and record total variation at every step on the line. On the
diagonal fixture the runner checks energy, phase, inactive components and
component means. Negative controls alter finite bits, step ordinals and
record lengths, and test nonfinite inputs and snapshots.

Each binary trace consists of an unsigned 64-bit step number followed by
six binary64 component words for each cell in row-major order. Fields are
`Ex, Ey, Ez, Bx, By, Bz`. All words use little-endian byte order. The
runner requires a record for step zero and for every complete step. It
counts `+0` versus `-0` differences in each direction and requires exact
bit equality for all other finite values. The JSON archive binds both
programs, compiler settings, source hashes and every field digest. These
checks apply to the recorded finite executions.

## Recorded results

Native C and Lean matched all 6,441,708 component words across 317 frames
in 13 cases. The comparison found zero sign differences among zeros and
zero mismatches among nonzero values. The 100² diagonal run completed 69
steps. Its final mean absolute `Ez` error was `0.0137181209` against the
translated cell averages, and its recorded energy was nonincreasing.

Across the eight axis cases, the maximum observed increase in periodic
total variation was zero. The maximum difference from the independent
scalar characteristic update was `1.11e-16`. All stationary longitudinal
fields stayed fixed. The maximum absolute component mean drift across the
13 cases was `2.39e-15`.

The runner rejected altered nonzero bits, invalid plan scale, duplicate or
wrong step numbers, missing records, trailing bytes and nonfinite fields.
A deliberately flipped zero sign changed the difference count by one.
Both native C and Lean also rejected incomplete, oversized and nonfinite
input records. [Results and per-step field digests](results-m4-max.json)

## Reproduce

Run from the repository root with Clang, NumPy, and the project's Lean
toolchain. The runner writes binary traces to a temporary build directory
and saves the JSON archive at a new path.

```sh
python3 benchmarks/lanyon/maxwell_trace/run.py --output /tmp/maxwell-trace.json
```
