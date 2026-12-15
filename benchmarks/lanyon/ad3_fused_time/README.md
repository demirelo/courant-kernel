# Fused direct control for 3D advection–diffusion

The fused direct routes combine stencil evaluation and the SSPRK3 stage
blend in one pass per stage. The generator preserves binary64 operand
order. The same fused loops serve CK direct and public-derived direct.
CK FFT keeps the original transform source. The two build orders must
return the same steps, work and exact field digests. [Specification](../../../docs/AD3-FUSED-PRD.md),
[protocol](PLAN.md), [original results](../ad3_time/README.md)

Training covers 16 cases, with 1, 4, 16 and 64 steps on each grid and
tensor. Holdout covers 12 cases at 2, 8 and 32 steps. The grid, tensor,
step-size rule and initial fields stay fixed. The selector predicts a
route from training before the holdout runs. The score compares the
predicted route with the alternative CK route.

## Reproduce

Run from the repository root on Apple M4 Max with the frozen compiler,
Python and NumPy versions. Pass `--source-dir DIR` to use local copies of
the pinned public C files. Each run requires a new archive path.

```sh
bench=benchmarks/lanyon/ad3_fused_time/bench.py
python3 "$bench" run --phase training --seed 42131 --check-only --output /tmp/ad3-fused-train-check-1.json
python3 "$bench" run --phase training --seed 85703 --check-only --output /tmp/ad3-fused-train-check-2.json
python3 "$bench" review --phase training --check-only /tmp/ad3-fused-train-check-1.json /tmp/ad3-fused-train-check-2.json \
  --output /tmp/ad3-fused-train-check-paired.json
```

Holdout preflights use `--phase holdout` and seeds 51787 and 93427. Timed
training uses the training commands without `--check-only`. The holdout
timed runner and reviewer read `training-paired-m4-max.json` and
`selection.json` from this directory. Generate the selection with
`tools/select_ad3.py` after the training review and before holdout timing.
