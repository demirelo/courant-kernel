# Explicit left and right waves for Burgers flow

The generated wave solver beat adapted public C in all four cases
and matched handwritten CK within the 2% band. It lost all four
comparisons with the shared flux. The explicit waves required about
29–31% more time per solve than the shared flux in the same process.
These 576 paired blocks form a separate study. Do not divide timings
from different campaigns.

## A structural constraint

The [detailed Lanyon description](https://lanyon.ai/research/linear-benchmarking/)
specifies a wave-propagation update. This [mode](../../../tools/bw_synthesis.py)
selects the direct candidate from the [first search](../bg_generated/README.md).
Only one candidate computes both waves with the requested order of
operations. A [separate manifest](synthesis.json) binds the graph to
[C](generated.c) and [Lean](../../../CourantKernel/GeneratedBurgersWaves.lean).

Lean proves a general scalar identity. For arbitrary left and right
flux values, state jumps and speeds, the two incoming fluctuations
plus the change in physical flux within a cell equal the difference
of its shared numerical fluxes. A copied boundary sets the exterior
wave to zero. The open-cut identity requires matching interior and ghost
states and fluxes. The Burgers specialization proves these conditions,
then proves equality of the two real SSPRK2 evolutions, boundary
transfer and repeated mass balance.

An independent [Lean Float model](../../../Tests/BurgersWavesDeployment.lean)
and handwritten C each matched 4,838,743 generated C words in
[29 tests](verification.json) covering 4,469 steps. The dispatch control
substituted the handwritten update. All outputs were bit-identical,
but the pointer check caught the wrong function. The executable
mutations also cover sign, neighbor, volume, seam, limiter and open cut.
The floating-point claims apply to the tested executions.

## Timings

| Case | Baseline | Generated µs | Baseline µs | Process 1 ratio (95% CI) | Process 2 ratio (95% CI) | Result |
|---|---|---:|---:|---:|---:|---|
| Sine, 0.08 | Handwritten CK | 10.92 / 10.80 | 10.92 / 10.78 | 1.0023 (1.0002–1.0028) | 0.9980 (0.9952–1.0005) | Match |
| Sine, 0.08 | Adapted public C | 10.92 / 10.78 | 15.55 / 15.37 | 1.4249 (1.4241–1.4275) | 1.4253 (1.4233–1.4274) | Generated faster |
| Sine, 0.08 | Shared flux | 10.92 / 10.78 | 8.43 / 8.33 | 0.7739 (0.7724–0.7758) | 0.7723 (0.7703–0.7726) | Baseline faster |
| Sine, 0.30 | Handwritten CK | 39.30 / 39.21 | 39.30 / 39.20 | 1.0000 (0.9985–1.0017) | 0.9987 (0.9981–1.0020) | Match |
| Sine, 0.30 | Adapted public C | 39.59 / 39.15 | 56.54 / 55.98 | 1.4281 (1.4259–1.4299) | 1.4294 (1.4248–1.4346) | Generated faster |
| Sine, 0.30 | Shared flux | 39.47 / 39.20 | 30.50 / 30.24 | 0.7709 (0.7692–0.7716) | 0.7711 (0.7672–0.7726) | Baseline faster |
| Pulse, 0.25 | Handwritten CK | 32.98 / 32.64 | 32.95 / 32.56 | 0.9998 (0.9988–1.0008) | 0.9973 (0.9956–1.0000) | Match |
| Pulse, 0.25 | Adapted public C | 33.00 / 32.62 | 46.53 / 46.02 | 1.4090 (1.4072–1.4107) | 1.4087 (1.4072–1.4117) | Generated faster |
| Pulse, 0.25 | Shared flux | 33.00 / 32.60 | 25.32 / 24.98 | 0.7671 (0.7666–0.7677) | 0.7656 (0.7636–0.7665) | Baseline faster |
| Pulse, 0.75 | Handwritten CK | 98.39 / 97.42 | 98.29 / 97.36 | 0.9995 (0.9984–1.0004) | 0.9995 (0.9987–1.0005) | Match |
| Pulse, 0.75 | Adapted public C | 98.44 / 97.35 | 138.84 / 137.38 | 1.4107 (1.4093–1.4147) | 1.4110 (1.4094–1.4133) | Generated faster |
| Pulse, 0.75 | Shared flux | 97.48 / 97.39 | 74.88 / 74.64 | 0.7669 (0.7656–0.7672) | 0.7666 (0.7655–0.7672) | Baseline faster |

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

Follow the [shared study setup](../bg_generated/README.md#reproduce)
for the compiler and PINS directory.

```sh
set -e
line=benchmarks/lanyon/bw_generated
python3 -B tools/bw_synthesis.py --check
python3 -B tools/bw_emit_c.py --check
python3 -B tools/bw_emit_lean.py --check --check-mutation
python3 -B -m unittest discover -s "$line"
out=$(mktemp -d)
python3 -B "$line/verify.py" --source "$PINS/inviscid_burgers_1d.c" --output "$out/check.json"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B "$line/wave_study.py" prepare "$out/new" --pins "$PINS"
python3 -B "$line/wave_study.py" 1 "$out/new"
python3 -B "$line/wave_study.py" 2 "$out/new"
python3 -B "$line/wave_study.py" replay "$out/new"
```
