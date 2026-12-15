# 3D timing attempts

## Input mismatch before timing

The [initial accuracy run](../benchmarks/lanyon/ad3_time/attempts/v1-python-mismatch/accuracy.json)
used Python 3.15. The [first preflight](../benchmarks/lanyon/ad3_time/attempts/v1-python-mismatch/preflight-m4-max-1.json)
used Python 3.12.12. The numerical checks passed, but the digests for the
initial and reference fields differed. We rejected this preflight before
any timed solve. The [initial manifest](../benchmarks/lanyon/ad3_time/attempts/v1-python-mismatch/frozen-manifest.json)
records those file hashes. The original manifest does not supply copies
of every earlier script.

## Matched preflight

We ran the [accuracy checks](../benchmarks/lanyon/ad3/README.md) again
with Python 3.12.12. We required an exact set of source files in the
[manifest](../benchmarks/lanyon/ad3_time/frozen-manifest.json).
The [paired preflight](../benchmarks/lanyon/ad3_time/preflight-paired-m4-max.json)
passed both seeds and all 16 cases. A separate run reproduced the new
accuracy archive and paired preflight summary byte for byte. These checks
did not measure elapsed solve time.

An additional [regression test](../tools/test_ad3_impulse.py) constructs a
numerical reference from a spatial impulse and NumPy transforms. For each
of four widths it checks five signed random fields and one impulse on a
periodic boundary. All 72 solves passed across the three execution policies.

## First measured comparison

We froze the solver, fixture and protocol in commit `75f2bc5` before
collecting data. Both processes completed. The [paired replay](../benchmarks/lanyon/ad3_time/paired-m4-max.json)
verified every one of the 1,152 timed calls. The [table](../benchmarks/lanyon/ad3_time/README.md)
includes every comparison. Across the 16 cases, the Fourier method beat
the optimized CK direct method in 11 cases and lost in five. The automatic
policy would select the Fourier method in only four of the 16 cases.

## Fused direct control

Commit `8ac1fff` fixed the generated source digest, the measured code,
the verification scripts and the two phase schedules. The
[parity audit](../benchmarks/lanyon/ad3_fused/README.md) compared original
and generated code for all 28 cases. Both builds matched in both link
orders. The [paired results](../benchmarks/lanyon/ad3_fused_time/README.md)
cover 1,152 training calls and 864 held-out calls. All four processes
completed. Each direct route now combines the stencil and stage update.
Use these timings for comparisons with the optimized direct control.

Commit `93bd2d0` fixed the [predictions](../benchmarks/lanyon/ad3_fused_time/selection.json)
before holdout timing. The [selection test](../benchmarks/lanyon/ad3_fused_time/holdout-score.json)
failed on the 32³ isotropic problem at 32 steps and on the 32³ full
tensor problem at eight steps. The rule chose direct in both cases.
The four grid and tensor combinations shared three reserved step counts.
This test gives no evidence for new grids or other devices. The original
automatic selection policy remains in use.
