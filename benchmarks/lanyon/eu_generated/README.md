# Generated Euler components on a four-region gas flow

**Consistent win in all eight local pairs.** R38 used a shared flux
against adapted Lanyon C. The explicit two-wave mode and Lanyon's
hosted benchmark require separate comparisons.
Ratios use the original nanosecond observations before rounding.
Each of the 16 timed solves reproduced the entire input, output and
diagnostic record of its own preflight. Seeds 811620 and 403207
determined the two process orders. The [raw logs](#full-size-comparison)
record both seeds, execution order, library and preflight hashes and
all output digests. The one-minute load average rose from 8.15 to 13.24.
The frozen code calls this result “Generated faster in all pairs.”

The median ratio of adapted public C time to generated CK time
was 1.082× on the 800 × 800 grid. The eight ratios ranged from
1.034× to 1.172×. The median was 1.082× with CK first and 1.082×
with adapted C first.

## What CK generates

The [search](../../../tools/eu_synthesis.py) takes a structured
two-dimensional ideal gas specification. It derives the normal
momentum, pressure component and local Lax–Friedrichs (LF) coefficients.
It checks a separate storage permutation and rejects five deliberately
wrong variants. It ranks a finite set of 128 schedules. The cost adds
two static operation counts, one for a normal trace and one for a
fallback. This count includes both sides of a select. It estimates work
without measuring the test problem.

The unconstrained minimum scores 253. It uses 2/5 instead of the
subtraction 1.4 − 1.0. The two expressions agree over the reals but
round to different binary64 values. Eight schedules preserve the
required operand order. The least costly of those scores 258 and
shares slope, velocity and fallback pressure work.
[Candidates](synthesis.json) · [Generated components](generated.inc)

The [C emitter](../../../tools/eu_emit_c.py) replaces one authenticated
range of a temporary copy of the [solver](../../../solver/euler.c).
It supplies pressure, validity checks, physical flux and wave speed,
minmod reconstruction of conserved variables, the trace guard and the
LF interface flux. It preserves every byte outside that range. The
two sweep loops, adaptive SSPRK2 driver, retries and partitioning stay
handwritten. The generated code uses the shared face representation.
It does not explicitly compute two signed waves in the time loop.

## Verification

The [Lean definitions and proofs](../../../CourantKernel/GeneratedEuler.lean)
cover both axes and all four conserved components. The real update uses
the incoming flux minus the outgoing flux. The proof connects this
rate to the two fluctuations and internal change in physical flux.
It includes copied boundaries. If either reconstructed state is invalid,
the guard replaces both with the cell center. Admissibility of the
result requires an admissible center. The proof covers local formulas.
It does not establish global positivity, shock convergence, the time
controller or correctness of a compiler.

* [Live component checks](verification.json) compare both C builds
  with [independent Lean Float](../../../Tests/EulerDeployment.lean).
  Each build matched 12,328 binary64 words. Tests cover 100 state
  triples per axis, both orders of signed zero, and rates after x
  and x+y on six grids. Runtime min and max behavior matters for
  signed zeros. These results apply to the tested toolchain and inputs.
* [Complete solves](full.json) compare 21 small runs, including the
  sonic Sod problem and double rarefaction along both axes at 100,
  200 and 400 cells. Both generated outputs and diagnostics matched
  handwritten CK in bits. The low-pressure grid required one retry and
  18 trace corrections. Maximum absolute differences against the
  public adapter were 5.69 × 10⁻¹⁴ or less for conserved quantities
  and 2.85 × 10⁻¹⁴ or less for pressure.
* The generated 800² output matched all 2,560,000 values in the
  original [CK reference](../euler/optimized-paired-m4-max.json).
  Both paths used 7,591 steps with no retries or flattened traces.
  Density and pressure stayed positive. The generated field had
  exact diagonal symmetry for these two quantities. Its largest
  absolute conservation residual after boundary transfers was
  9.39 × 10⁻¹⁴ or less. The maximum absolute differences from the
  public path were 1.42 × 10⁻¹¹ or less for the conserved state and
  4.07 × 10⁻¹² or less for pressure. There is no exact reference
  for the two-dimensional field. Agreement with the archived field
  transfers the [existing refinement checks](../euler/README.md).
* Negative tests change the pressure axis, transverse flux, wave speed,
  dissipation, limiter and fallback. They also change the sign and cut
  of each sweep in both builds. One control substitutes the native
  driver and checks its address. Another negates generated pressure,
  which makes the full solve reject admissible initial data.

## Full-size comparison

[Timing plan](../../../docs/EULER-GENERATED-TIMING.md) ·
[Frozen checks](m4-max/freeze.json) · [First process](m4-max/run-1.json) ·
[Second process](m4-max/run-2.json) · [Results](m4-max/paired.json)

| Process | Pair | First | Generated CK (s) | Adapted C (s) | Ratio |
|---:|---:|---|---:|---:|---:|
| 1 | 1 | CK | 25.062 | 29.369 | 1.1719× |
| 1 | 2 | CK | 27.941 | 31.076 | 1.1122× |
| 1 | 3 | Adapted C | 29.630 | 31.154 | 1.0514× |
| 1 | 4 | Adapted C | 31.017 | 33.297 | 1.0735× |
| 2 | 1 | Adapted C | 31.661 | 34.993 | 1.1053× |
| 2 | 2 | CK | 33.218 | 34.344 | 1.0339× |
| 2 | 3 | CK | 33.974 | 35.733 | 1.0518× |
| 2 | 4 | Adapted C | 32.500 | 35.445 | 1.0906× |

System load averages cover one, five and fifteen minutes.
Process 1 started at 8.15 / 7.84 / 7.36 and ended at 9.76 / 9.11 / 8.05.
Process 2 started at 9.76 / 9.11 / 8.05 and ended at 13.24 / 11.05 / 9.16.

Each path starts from the same initial field at the same address.
Each solve includes allocation, validation and teardown. We use a
different 100² field for warm-up. We compare every output field and
report with the corresponding preflight bytes. Each process runs
twice in each order with eight work partitions. We keep every
observation and leave hardware caches under OS control.

The ratio divides adapted public C time by generated CK time. The
rule requires **all eight** ratios above 1.02 for a consistent win,
all below 1/1.02 for a loss or all within this interval for a match.
Anything else is inconclusive. This is a descriptive check on one
Apple M4 Max. It has no population confidence interval.

The [adapter](../euler/euler_pinned.inc) calls Lanyon’s public
reconstruction, wave speeds and physical fluxes inside CK's driver.
Both paths use the same LF combination, guard and time controller.
This measures the two local paths. It cannot isolate the contribution
of synthesis or measure Lanyon’s hosted performance, proof generation,
prompt fidelity or cost.

## Reproduce

From the repository root use Python 3.12, NumPy, Clang and the
pinned Lean toolchain. Set PIN to the path of the
[public file](https://github.com/lanyonai/CompressibleEuler/blob/a736aa5f8b17efd225c4692404e2442361d06729/implementations/compressible_euler_2d.c).
The signed-zero checks use the measured Apple arm64 convention.
The portable archive check does not execute the Apple image.

```sh
set -e
line=benchmarks/lanyon/eu_generated
python3 -B tools/eu_synthesis.py --check
python3 -B tools/eu_emit_c.py --check
python3 -B tools/eu_emit_lean.py --check --check-mutation
PYTHONPATH="$line" python3 -B -m unittest -v test_full test_eu_audit
out=$(mktemp -d)
CC=clang python3 -B "$line/run_full.py" --source "$PIN" --output "$out/full.json"
python3 -B "$line/verify.py" --output "$out/live.json"
python3 -B -m unittest discover -s "$line" -v
```

A fresh comparison requires the reviewed compiler and matching
hardware. Use the [original solver](../euler/README.md#reproduce)
to reproduce the 800² NumPy file. Set REF to its path. The preflight
requires its original digest. Inspect the assembly again if the
toolchain changes. Each campaign uses an empty destination.

```sh
set -e
python3 -B "$line/eu_timing.py" prepare "$out/study" --source "$PIN" --reference "$REF"
python3 -B "$line/eu_timing.py" 1 "$out/study"
python3 -B "$line/eu_timing.py" 2 "$out/study"
python3 -B "$line/eu_audit.py" "$out/study"
```
