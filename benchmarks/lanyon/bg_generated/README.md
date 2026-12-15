# One flux per face for nonlinear Burgers flow

Generated CK finished first in **384 of 384 paired blocks** on this
Apple M4 Max. The public C path took 1.84–1.85 times as long as
generated CK. Handwritten CK took 1.29–1.30 times as long. The
[explicit wave study](../bw_generated/README.md) separately tests
the requested two-wave structure.

## What changed

For f(q) = q²/2, the [compiler](../../../tools/bg_synthesis.py)
solves for the coefficients of a quadratic numerical flux. It treats
each face speed as an independent symbol. Matching the conservative
update fixes the coefficients except for a constant. Equal-state
consistency fixes the constant. The resulting flux is

    F(l,r) = (l² + r²)/4 − max(|l|, |r|) (r − l)/2.

The solver stores this flux once. Both neighbors read it instead of
forming separate signed waves and recomputing their internal change
in flux. Scoring counts scalar operations and scratch reads and writes
per interior cell. It excludes common state I/O and boundary work.
The search assigned costs of 35 for the factored shared flux, 38 for
expanded form, 45 for recomputation and 47 for direct waves. It rejected
a sign change and an inconsistent constant before ranking. The four
templates bound the search. The cost is independent of runtime.
[Search and hashes](synthesis.json) · [Generated C](generated.c)

## Accuracy and scope

The [Lean proof](../../../CourantKernel/GeneratedBurgers.lean) covers
reconstruction, face consistency, the open cut, transfer, Euler,
SSPRK2 and repeated mass balance over the reals. It transfers range
and variation bounds under the stated CFL hypotheses. The quadratic
entropy inequality applies to the two-state numerical flux only.
The solver has no general floating-point stability guarantee. For
example, l² + r² can overflow before multiplication by one quarter.

The [independent Lean Float replay](verification.json) matched
4,838,743 binary64 words over 4,469 complete steps on 29 inputs.
The replay includes both stage fields, completed state, transfer and
zero signs. [Exact rational checks](dyadic.json) cover 6,250 additional
five-cell inputs. The six C expression mutations and the wrong-driver
control each failed as required.

The canonical tests check 64, 128, 256 and 512 cells for all three
methods. Mean absolute error at 128 cells was 0.000510 and 0.004443
for the two sine cases, and 0.007466 and 0.004065 for the pulse cases.
The largest error in a single cell at 128 was 0.272 near the sine shock.
The maximum cross-method difference over all final fields and boundary
totals was 1.78 × 10⁻¹⁴. The [preflight](m4-max/preflight.json) covers
464,613 steps including varied amplitudes. It checks stepwise extrema,
total variation and mass. It also checks the canonical mean and maximum
errors against the original study on each grid.

## Timings

| Case | Baseline | Generated µs | Baseline µs | Process 1 ratio (95% CI) | Process 2 ratio (95% CI) | Result |
|---|---|---:|---:|---:|---:|---|
| Sine, 0.08 | Handwritten CK | 8.34 / 8.33 | 10.80 / 10.78 | 1.2949 (1.2935–1.2959) | 1.2948 (1.2942–1.2953) | Generated faster |
| Sine, 0.08 | Adapted public C | 8.35 / 8.33 | 15.40 / 15.38 | 1.8458 (1.8409–1.8494) | 1.8453 (1.8397–1.8478) | Generated faster |
| Sine, 0.30 | Handwritten CK | 30.20 / 30.17 | 39.21 / 39.23 | 1.2974 (1.2961–1.3002) | 1.2991 (1.2976–1.3018) | Generated faster |
| Sine, 0.30 | Adapted public C | 30.21 / 30.21 | 56.00 / 56.02 | 1.8531 (1.8510–1.8583) | 1.8540 (1.8480–1.8568) | Generated faster |
| Pulse, 0.25 | Handwritten CK | 25.04 / 25.02 | 32.59 / 32.61 | 1.3012 (1.2996–1.3025) | 1.3029 (1.3007–1.3047) | Generated faster |
| Pulse, 0.25 | Adapted public C | 25.09 / 25.01 | 46.05 / 46.07 | 1.8389 (1.8338–1.8400) | 1.8423 (1.8390–1.8442) | Generated faster |
| Pulse, 0.75 | Handwritten CK | 74.68 / 74.75 | 97.31 / 97.41 | 1.3028 (1.3013–1.3046) | 1.3031 (1.2996–1.3043) | Generated faster |
| Pulse, 0.75 | Adapted public C | 74.69 / 74.71 | 137.43 / 137.41 | 1.8399 (1.8381–1.8412) | 1.8392 (1.8363–1.8409) | Generated faster |

The two times in each column are process medians per solve, in
microseconds. Each ratio is the median of paired baseline times
divided by generated times. Each process ran 24 pairs per condition,
12 in each order. Each block includes 128 fresh plans and 128 distinct
inputs with amplitudes from 1 down to 1 − 127/65536. Each pair uses the
same input order and memory locations. The warm-up uses different
amplitudes. Both solvers run the same number of steps and write full
outputs. The clock includes allocation and destruction. Each measured
field and mass must reproduce the corresponding untimed result in bits.

The original rules use 10,000 order-stratified resamples. Both 95%
intervals and all four order medians must exceed 1.02 for a win.
The reverse cutoff is 1/1.02. All six checks must stay inside the band
for a match. These are per-condition intervals. We kept every timed
pair. We did not flush hardware caches or filter by machine load.

[Freeze](m4-max/freeze.json) · [Process 1](m4-max/run-1.json) ·
[Process 2](m4-max/run-2.json) · [Paired results](m4-max/paired.json)

The [public adapter](../burgers/adapter.c) calls pinned Lanyon
reconstruction, flux and fluctuation functions. It sets both waves
to zero when both states are zero. All paths use the same CK driver.
The [local grid and times](../../../docs/BURGERS-PRD.md) fill gaps
in the public description. The timings cover local execution only.
Lanyon's [nonlinear benchmark](https://lanyon.ai/research/nonlinear-benchmarking/)
also evaluates generation, cost and fidelity.

## Reproduce

Use the repository root with Lean, Clang, Python 3.12 and NumPy.
To run new timings on the reviewed Apple toolchain, set PINS to the
directory containing the [pinned public file](https://github.com/lanyonai/BurgersEquation/blob/dd9b081228ea598daa1a097726a84246f94c075d/implementations/inviscid_burgers_1d.c).
A new compiler image needs an independent assembly review.

```sh
set -e
line=benchmarks/lanyon/bg_generated
python3 -B tools/bg_synthesis.py --check
python3 -B tools/bg_emit_c.py --check
python3 -B tools/bg_emit_lean.py --check --check-mutation
python3 -B -m unittest discover -s "$line"
out=$(mktemp -d)
python3 -B "$line/verify.py" --output "$out/check.json"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B "$line/measure.py" prepare "$out/new" --pins "$PINS"
python3 -B "$line/measure.py" 1 "$out/new"
python3 -B "$line/measure.py" 2 "$out/new"
python3 -B "$line/bg_protocol.py" "$out/new"
```
