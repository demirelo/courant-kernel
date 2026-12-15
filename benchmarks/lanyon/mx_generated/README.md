# Derive the Maxwell waves from the physical flux matrices

The [design](../../../docs/MAXWELL-SYNTHESIS-PRD.md) targets the
diagonal wave in [Lanyon’s linear benchmark](https://lanyon.ai/research/linear-benchmarking/).
CK takes two vacuum Maxwell flux matrices as input. The grid is a
periodic unit square. Each cell holds Ex, Ey, Ez, Bx, By and Bz.

## How the generator chooses the waves

The [search](../../../tools/mx_synthesis.py) finds sparse left
eigenvectors with speeds −1, 0 and +1. It checks the inverse and
three spectral projectors with exact fractions. Two modes stay
stationary in each direction. The four moving modes combine an
electric and a magnetic component.

A valid eigenbasis can still give the wrong numerical method.
Two waves at the same speed can mix without changing that speed.
If their successive slopes are (1, 1) and (1, −1), independent
minmod limiting gives (1, 0). Taking the sum and difference first
gives (2, 0) and (0, 2). Limiting gives zeros for both. The
[tests](test_dyadic.py) demonstrate the difference.

CK restricts each moving mode to one physical pair. It searches
720 basis row orders per axis with the corresponding inverse columns.
Only 180 preserve the specified floating-point operand order. Those
180 tie on cost. The generator uses a lexicographic tie break. It
also compares an expanded expression tree with sharing identical
ordered subexpressions inside each operation. Sharing costs 109
scalar operations in the model, versus 394 without sharing. The
model excludes reads and stores. This count does not predict
compiled execution time.

The [synthesis record](synthesis.json) gives the candidates and
digests of the [C](../../../solver/mx_generated.h) and
[Lean](../../../CourantKernel/GeneratedMaxwell.lean) outputs.
The generic search also receives a third matrix for a held-out
z-direction test. It checks the flux, reconstruction, signed splits
and volume with independent formulas. The solver remains two-dimensional.

## Verification boundary

[Lean](../../../CourantKernel/GeneratedMaxwell.lean) checks both
axes, both Euler stages and the SSPRK2 blend against the
[independent definition](../../../CourantKernel/MaxwellPlane.lean).
Every component sum is conserved in real arithmetic. The
characteristic variation result applies to a line repeated in the
transverse direction. The [deployment witnesses](../../../Tests/MaxwellDeployment.lean)
include a nonconstant field that changes after one Euler step.
These results do not imply general 2D variation or energy bounds.

The [dyadic tests](dyadic.json) compared 77,616 point values with
an independent calculation based on cross products and exact
fractions. Separate bit checks covered signed zeros. The
[execution record](verification.json) checks 13 cases. Generated and
handwritten C matched on all 19,055,904 binary64 values across
925 fields. Lean Float matched 6,441,708 values across 317 initial
and completed fields. Nine negative controls passed, including an
incorrect live function pointer and a mixed eigenbasis. The first
attempt rejected an edit to the generator during verification.
The final replay used stable sources and rechecked every digest.
The floating-point results apply to these runs.

## Generated Maxwell results

The generated operator took less time in all 192 pairs. Every run
created a new plan and allocated new work buffers. On the 100²
diagonal wave, generated CK took about 21.5 ms per solve. Handwritten
CK took about 31.2 ms. The projected public C path took about 42.0 ms.
On the 64² mixed wave, the corresponding times were about 5.7 ms,
8.4 ms and 11.1 ms. The projected path includes CK's characteristic
transform and calls to Lanyon’s public C functions.

Each cell below gives the median paired ratio of baseline time to
generated CK time, with a 95% bootstrap interval. Each process
measured 24 pairs per condition, with 12 in each order.

| Field | Baseline | Process 1 | Process 2 |
|---|---|---:|---:|
| Diagonal 100² | Handwritten CK | 1.4543 (1.4534–1.4556) | 1.4533 (1.4528–1.4538) |
| Diagonal 100² | Projected public C | 1.9577 (1.9532–1.9608) | 1.9515 (1.9504–1.9553) |
| Mixed 64² | Handwritten CK | 1.4633 (1.4592–1.4704) | 1.4623 (1.4601–1.4653) |
| Mixed 64² | Projected public C | 1.9337 (1.9221–1.9387) | 1.9378 (1.9306–1.9404) |

Both process intervals and all four order medians exceeded 1.02
in each comparison. The test retained all 384 measured solves.
The three implementations agreed on every field value in both
fixtures. The mean absolute error in Ez against the analytic diagonal
wave was 0.013718. A separate calculation reproduced every interval.

These results cover one Apple M4 Max and one build. The operating
system managed the CPU cores and hardware caches. The harness used
the same input and output addresses within each pair, reset the
buffers, and checked all six components after each solve. The
comparison measures local solver execution. It cannot establish
performance on Lanyon’s hosted generation tasks.

Inspect the [frozen inputs and disassembly hashes](m4-max/freeze.json),
[150 shifted checks](m4-max/preflight.json), [first process](m4-max/run-1.json),
[second process](m4-max/run-2.json) and [four decisions](m4-max/paired.json).

## Reproduce

Follow the [build and replay guide](../../../docs/REPLAY.md#generate-the-maxwell-operators).
To repeat the point checks, run `python3 -B benchmarks/lanyon/mx_generated/dyadic.py`.
The [timing procedure](../../../docs/MAXWELL-GENERATED-TIMING.md)
uses the [original driver](../../../solver/mx2.c). The
[projected adapter](../maxwell/adapter.c) calls the
[pinned public functions](https://github.com/lanyonai/MaxwellEquations/blob/801558f7f5e5f47398f9be0b6365c0193dcb2691/implementations/maxwell_2d.c)
with characteristic reconstruction and transverse traces. All costs
of this adaptation stay inside the measurement. The unprojected
public method treats the longitudinal modes differently.

The measurement build requires the audited macOS arm64 machine
code. Set `pins` to the directory containing the pinned file.
Use a fresh directory. A different assembly digest needs a new
code inspection. The archive checks run without executing archived
binaries.

```sh
set -e
line=benchmarks/lanyon/mx_generated
out=$(mktemp -d)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B "$line/measure.py" prepare "$out/timing" --pins "$pins"
python3 -B "$line/measure.py" 1 "$out/timing"
python3 -B "$line/measure.py" 2 "$out/timing"
python3 -B "$line/mx_protocol.py" "$out/timing"
```
