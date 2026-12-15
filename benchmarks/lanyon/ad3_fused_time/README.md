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

## Training results

The first tested FFT win against fused CK direct occurred at 64 steps for
32³ isotropic, 16 steps for 32³ full and 4 steps for both 64³ tensors.
At 64 steps, the paired median direct-to-FFT time ratios ranged from
4.07× to 21.74× across the four groups.

Each ratio is the median of 24 within-block ratios of complete-solve times.
The name after a ratio identifies the faster route under the paired rule.
`Direct` means fused CK direct, `Public` means fused public-derived direct,
and `I` means inconclusive.

| Grid | Tensor | Steps | Direct / FFT | Public / Direct | Public / FFT |
| --- | --- | ---: | ---: | ---: | ---: |
| 32³ | Isotropic | 1 | 0.1183 Direct | 1.0129 I | 0.1200 Public |
| 32³ | Isotropic | 4 | 0.3317 Direct | 1.0040 I | 0.3333 Public |
| 32³ | Isotropic | 16 | 1.1377 I | 1.0010 I | 1.1376 FFT |
| 32³ | Isotropic | 64 | 4.0704 FFT | 0.9995 I | 4.0561 FFT |
| 32³ | Full | 1 | 0.2557 Direct | 1.0072 I | 0.2563 Public |
| 32³ | Full | 4 | 0.8246 Direct | 1.0024 I | 0.8309 Public |
| 32³ | Full | 16 | 2.9044 FFT | 1.0004 I | 2.8949 FFT |
| 32³ | Full | 64 | 10.5409 FFT | 0.9996 I | 10.5297 FFT |
| 64³ | Isotropic | 1 | 0.3535 Direct | 1.0018 I | 0.3529 Public |
| 64³ | Isotropic | 4 | 1.1765 FFT | 1.0010 I | 1.1794 FFT |
| 64³ | Isotropic | 16 | 4.2252 FFT | 1.0004 I | 4.2315 FFT |
| 64³ | Isotropic | 64 | 15.4145 FFT | 1.0003 I | 15.4453 FFT |
| 64³ | Full | 1 | 0.4814 Direct | 1.0004 I | 0.4815 Public |
| 64³ | Full | 4 | 1.6473 FFT | 0.9999 I | 1.6458 FFT |
| 64³ | Full | 16 | 5.9464 FFT | 0.9995 I | 5.9504 FFT |
| 64³ | Full | 64 | 21.7419 FFT | 1.0007 I | 21.7882 FFT |

FFT beat fused CK direct in nine cases and lost in six. The 32³ isotropic
case at 16 steps was inconclusive. Against fused public-derived direct, FFT
won ten and lost six. All 16 comparisons between the fused direct routes
were inconclusive. The replay verified all 1,152 training solves.

[Training preflight review](training-preflight-paired-m4-max.json),
[first timing archive](training-timing-m4-max-1.json),
[second timing archive](training-timing-m4-max-2.json),
[paired training review](training-paired-m4-max.json)

## Held-out step counts

The frozen selector passed 10 of 12 cases. It chose fused CK direct in two
32³ cases where FFT won all 24 paired comparisons. At 32 steps with the
isotropic tensor, the chosen route took 2.1241× the alternative's time.
At 8 steps with the full tensor, it took 1.5323×. Both exceeded the
prescribed 1.05× limit, so the selector failed the acceptance rule.

The selection used FFT from 64 steps for 32³ isotropic, 16 steps for 32³
full and 4 steps for both 64³ tensors. The final column shows the selected
route, its median time divided by the alternative CK route's time, and the
score for that case.

| Grid | Tensor | Steps | Direct / FFT | Public / Direct | Public / FFT | Selected / alternative |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| 32³ | Isotropic | 2 | 0.1935 Direct | 1.0075 I | 0.1947 Public | Direct, 0.1935 pass |
| 32³ | Isotropic | 8 | 0.6019 Direct | 1.0028 I | 0.6079 Public | Direct, 0.6019 pass |
| 32³ | Isotropic | 32 | 2.1241 FFT | 1.0007 I | 2.1240 FFT | Direct, 2.1241 fail |
| 32³ | Full | 2 | 0.4477 Direct | 1.0038 I | 0.4489 Public | Direct, 0.4477 pass |
| 32³ | Full | 8 | 1.5323 FFT | 0.9976 I | 1.5286 FFT | Direct, 1.5323 fail |
| 32³ | Full | 32 | 5.5353 FFT | 1.0004 I | 5.5272 FFT | FFT, 0.1807 pass |
| 64³ | Isotropic | 2 | 0.6305 Direct | 1.0008 I | 0.6314 Public | Direct, 0.6305 pass |
| 64³ | Isotropic | 8 | 2.2243 FFT | 1.0006 I | 2.2306 FFT | FFT, 0.4496 pass |
| 64³ | Isotropic | 32 | 8.0648 FFT | 0.9989 I | 8.0448 FFT | FFT, 0.1240 pass |
| 64³ | Full | 2 | 0.8784 Direct | 1.0003 I | 0.8788 Public | Direct, 0.8784 pass |
| 64³ | Full | 8 | 3.1131 FFT | 1.0002 I | 3.1133 FFT | FFT, 0.3212 pass |
| 64³ | Full | 32 | 11.3629 FFT | 1.0005 I | 11.3662 FFT | FFT, 0.0880 pass |

Against each fused direct route, FFT won seven cases and lost five. All
12 comparisons between the fused direct routes were inconclusive. The
replay verified 864 holdout solves. Across training and holdout, the
maximum absolute modal error was `3.44e-15`, and the maximum absolute mean
drift was `4.44e-16`. Each process measured a 41.67 ns Mach tick and a
41.67 ns minimum positive adjacent interval.

The original study reports its own crossovers for the unfused direct
control. Each study draws timing decisions from pairs collected together.
[Original complete-solve results](../ad3_time/README.md)

[Frozen selection](selection.json), [holdout preflight review](holdout-preflight-paired-m4-max.json),
[first timing archive](holdout-timing-m4-max-1.json), [second timing archive](holdout-timing-m4-max-2.json),
[paired holdout review](holdout-paired-m4-max.json), [selector score](holdout-score.json)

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
