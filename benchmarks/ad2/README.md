# Matched 2D advection–diffusion comparison

**Neither coefficient source showed a consistent speed advantage.**
Both descriptive intervals include equal time. The small difference changes
direction when we group the runs by which method went first.

The [pinned Lanyon C file](https://github.com/lanyonai/AdvectionDiffusion/blob/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations/advection_diffusion_iso_2d.c)
provides flux functions. Its main function has no simulation loop.
We compare the CK coefficient formula with coefficients obtained by applying
those functions to basis states. Both use CK's solver. The coefficient formula changes only the setup work. The shared time
loop dominates both totals, so similar times are expected. The setup
figures below are separate medians. This experiment cannot establish
which production solver is faster.

## Results

We report the median of paired **Lanyon-derived time divided by CK time**.
A ratio of 1 means equal time. A larger ratio favors CK. Each row uses the
same 50 translations of one vortex on one Apple M4 Max CPU thread. The
intervals summarize repeatability on this machine and workload only.

<!-- matched data -->
| Condition | CK ms | Lanyon-derived ms | Paired ratio | Descriptive 95% interval | Min–max |
|---|---:|---:|---:|---:|---:|
| Fresh | 408.44 | 409.03 | 1.0036× | 0.9858–1.0107 | 0.8313–1.0637 |
| Reused | 409.40 | 408.52 | 0.9991× | 0.9921–1.0067 | 0.9341–1.0666 |

| Condition | CK first | Lanyon-derived first | Paired median in each process |
|---|---:|---:|---|
| Fresh | 0.9985 | 1.0091 | 1.0060, 1.0023, 0.9919, 0.9734, 1.0195 |
| Reused | 0.9871 | 1.0048 | 1.0026, 0.9939, 1.0114, 0.9977, 0.9911 |

Descriptive median plan setup took 0.296 ms for CK and 0.331 ms for Lanyon-derived coefficients.

| Case | Largest absolute error | Largest relative mass drift | Largest paired difference |
|---|---:|---:|---:|
| Vortex | 0.001288123 | 2.9088e-14 | 1.088e-14 |
| Shear | 0.001620908 | 5.7732e-15 | 6.3283e-15 |
<!-- matched data -->

The separate shear test contributes to the accuracy checks only. Every
measured output passed the 0.01 maximum error limit after adding a 0.0001
reference allowance. The reference uses Fourier modes and fourth-order
Runge–Kutta integration. We checked the differences after increasing the
mode cutoff from 32 to 48 and the step count from 600 to 1,200.
This check gives empirical evidence for these inputs.

## Equal treatment of caches and setup

The [follow-up protocol](MATCHED.md) fixes the two conditions. Both
builders use the same [constructor and time loop](../../solver/ck_ad2.c)
in one binary. Both get the same 256 × 256 grid, steady face velocities,
32 tracer fields, 583 time steps, binary64 operations and checks.
Each builds five coefficients per cell once. Both use the same memory
addresses for the inputs and final destination within a pair.

- **Fresh** includes allocation, construction, validation, all steps, the
  output copy and disposal. Before each call we overwrite the destination
  and read and write 512 MiB of unrelated memory.
- **Reused** times one solve with an existing plan. Before each measurement,
  each method builds a new plan and completes one warm-up solve with
  reordered tracers. We overwrite the destination before the timed solve.
  Both methods reuse coefficients and scratch space. Neither reuses answers.

The [C timer](matched.c) excludes Python dispatch, conditioning, reference
generation and comparisons. We shuffle the translations and balance both
method order and condition order within each of five serial processes.
The interval resamples ten blocks of five consecutive pairs 10,000 times.
The memory sweep reduces carryover. It cannot guarantee empty hardware
caches. The OS controls frequency and core placement.

## Why the earlier headline changed

The [original trial](results-m4-max.json) compared a precomputed update
with per-step face evaluation. The latter included extra arithmetic and
row buffers. Even the two precomputed paths used different update loops.
Rotating a fixed list also left most methods behind the same predecessor.
We withdraw the earlier speedup as evidence of an advantage over Lanyon.
The old record remains available for inspection at commit `dbfd46d`.
Use [the matched measurements](matched-m4-max.json) for the current result.

## Reproduce and check

Use the [solver setup](../../docs/AD2.md) at the repository root.
The first two commands run offline. The integration tests and timing
command download the pinned upstream file and verify its SHA-256 digest.
Add `--source /path/to/advection_diffusion_iso_2d.c` to either command to
use a local copy. Choose a new filename for each run.

```sh
p=.lake/ad2-env/bin/python
"$p" benchmarks/ad2/audit.py
"$p" -m unittest -v tools/test_matched.py
"$p" benchmarks/ad2/check.py
"$p" benchmarks/ad2/trial.py --out .lake/matched.json
"$p" benchmarks/ad2/audit.py .lake/matched.json
```

The offline audit checks source hashes, settings, order, time accounting,
reported metrics and the table. It cannot authenticate elapsed times.
The integration tests exercise both coefficient builders and the direct
flux variants. They change one upstream diffusive term in a separate test
library and check which results change. They also compare several steps
against a separate NumPy update and test vortex convergence on three grids.
The limited method uses its own time step and has no timed comparison.

A separate sanitizer build records the input and timer call order. It
checks that the reuse condition completes the warm-up before timing
the regular input. See the [ARM64 experiment](ARM64.md) for a separate
comparison of two implementations of the update loop.
