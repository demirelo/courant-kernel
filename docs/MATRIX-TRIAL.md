# Matrix compiler trial protocol

Use the criteria in MATRIX-WAVE-COMPILER.md. Commit freeze.json before
constructing trial inputs. Store a mapping of relative paths to lowercase
SHA-256 hashes of the source bytes. Include the front end, code generators,
C templates, Lean and Float reference implementations, tests, toolchain,
both protocols, numerical script and calibration record. Encode the mapping
as sorted compact ASCII JSON with one trailing LF. Take SHA-256 of this
file as the 32-byte seed. Check the files before and after the trial.
Keep the first run and all failures. Do not select another seed.

## Draws

Concatenate SHA-256 digests of the seed followed by an unsigned 8-byte
big-endian counter starting at zero. Consume bytes in order. To draw
below b, discard bytes at least 256 − (256 mod b) and take the next
accepted byte modulo b. Sign draws map 0 to −1 and 1 to +1. Shuffle
identity lists by swapping i with a draw below i+1 for descending i
from the last index to 1 inclusive.

1. Use unit acoustics in pressure, horizontal and vertical velocity order.
   Each axis exchanges pressure and the corresponding velocity with
   positive coupling and annihilates the other velocity.
2. Shuffle the three indices and draw three signs. Repeat both draws
   until the permutation moves an index and the signs include both values.
   Set new component i to sign i times old component at shuffled index i.
   Apply the same signed permutation to both sides of each matrix by
   orthogonal conjugation and to each reference vector.
3. Set m to 4 plus a draw below 3. For each of x then y, shuffle m indices.
   Pair positions 0 and 1, then 2 and 3, with one sign per pair.
   For each remaining index draw below 3 and subtract one for its
   diagonal. Set all unspecified entries to zero. Repeat both axes at
   fixed m until the two products in opposite orders differ.

## Required observations

Before freezing, also calibrate a negative-speed signed pair and opposite
axis matrices with separate x and y modes.

For both acoustic systems use the positive travelling mode in x and y
with pressure one and velocity equal to the unit direction. For the
diagonal use pressure one, both velocities 1/√2 (0x1.6a09e667f3bcdp-1) and speed √2.
Also run the negative x mode at speed −1 with pressure one and
horizontal velocity −1, vertical velocity zero. Transform
vectors for the second system. Use the four grids and both error tests
in the compiler plan. Each component mean must change by at most 1e−11.
On a 32 by 32 grid run 32 steps at both scales 1/4 with only vertical
velocity nonzero, equal to (x index − 16)/16. Require exact numerical
stationarity after transformation as well.

For each of the three systems check the emitted Lean file with warnings
fatal. Compare emitted C and independent Lean Float stages on a 7 by 5
periodic grid for three steps with both scales 1/4. Continue the draw stream in system order.
Fill x-fastest cells with contiguous components, one byte per component,
using (byte − 128)/128 stored as little-endian binary64. Require bit
agreement and archive the bytes, inputs, generated sources and reports.
These trials test correctness only. Do not infer speed or hosted results.
