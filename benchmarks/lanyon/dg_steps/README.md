# Complete Burgers DG solves

With the original `0.1` step target, synthesized Courant Kernel took less
time than adapted public Gauss in all 24 matched pairs for each 128-cell,
degree-two unlimited sine case. The ratio of public to synthesized solve time was
`1.151–1.340` before the shock and `1.181–1.260` after the shock. Both ranges
passed the frozen two-tick and 2% margins. The pulse comparisons across
providers remain descriptive because their limiter slope-change counts
differed. [Paired results](paired-m4-max.json)

The `0.095` trial target reduced attempts and residual evaluations on the
sine suite, but exceeded the frozen error allowance for the degree-two
pre-shock sine on all three grids and providers. The study retains the
`0.1` target. [Specification](../../../docs/DG-STEPS-PRD.md) · [Accuracy record](accuracy-m4-max.json)

## Driver and numerical checks

The timed control driver uses the original source bytes. The second driver
changes the trial step estimate from `0.1` to `0.095`. Both use the original
stage CFL ceiling of `0.1`, retry limit of 12, halving policy, limiter and
output times. The compiler prefixes the two driver symbol sets. A counted
build measures attempts and residual evaluations, including the evaluated
stages of rejected trials. Its fields and statistics agreed exactly with
the uncounted build across all six paths and 26 configurations.

All 78 control fields matched their original archives byte for byte. Across
all 156 configurations, every solve reached the exact requested time, the
largest completed-step mass balance error was `9.72e−16`, and the largest
same-rule modal difference among providers was `2.73e−13`. The original
entropy, conservation, convergence, limiter, and stencil gates passed.
The nine numerical failures all came from the new matching-provider L1 gate.

| Degree-two sine before the shock | Control mean L1 | `0.095` mean L1 | Increase |
| ---: | ---: | ---: | ---: |
| 64 cells | 3.7723e−7 | 3.9971e−7 | 5.96% |
| 128 cells | 2.8817e−8 | 3.1979e−8 | 10.97% |
| 256 cells | 1.8779e−9 | 2.4256e−9 | 29.17% |

The table gives the synthesized provider's values. Both Gaussian providers
had the same errors to the shown precision. On the 128-cell pre-shock case
the `0.095` estimate completed 108 steps with zero retries. The control
completed 204 steps with 203 retries. The smaller estimate avoided the
halvings and nearly doubled the average accepted step. That change in step
history accompanied the measured increase in error.

| Degree | Control attempts | `0.095` attempts | Control residuals | `0.095` residuals |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 4,300 | 1,747 | 9,382 | 5,241 |
| 2 | 5,600 | 1,661 | 11,438 | 4,983 |

These totals cover the five unlimited sine configurations per degree and
are identical across the three providers.

## Measured solve times

Each cell shows the median milliseconds for run 1 and run 2. The solver uses
128 cells and degree two. The pulse has limiting enabled.

| Problem | Trial target | CK Gauss | Adapted public Gauss | Synthesized CK |
| --- | ---: | ---: | ---: | ---: |
| Sine before shock | 0.1 | 0.728 / 0.739 | 0.678 / 0.682 | 0.559 / 0.562 |
| Sine before shock | 0.095 | 0.295 / 0.297 | 0.277 / 0.276 | 0.232 / 0.227 |
| Sine after shock | 0.1 | 2.544 / 2.568 | 2.382 / 2.398 | 1.951 / 1.953 |
| Sine after shock | 0.095 | 1.173 / 1.168 | 1.100 / 1.091 | 0.907 / 0.896 |
| Pulse before fan interaction | 0.1 | 1.566 / 1.577 | 1.438 / 1.445 | 1.365 / 1.378 |
| Pulse before fan interaction | 0.095 | 1.661 / 1.678 | 1.529 / 1.543 | 1.451 / 1.471 |
| Pulse after fan interaction | 0.1 | 4.421 / 4.458 | 4.126 / 4.136 | 3.854 / 3.875 |
| Pulse after fan interaction | 0.095 | 4.658 / 4.689 | 4.335 / 4.326 | 4.059 / 4.080 |

The pre-shock `0.095` row is descriptive because of the accuracy failure.
The shocked sine passed the accuracy gate, and `0.095` was quicker within
each provider in every paired set. Its smaller-target to control ratios
ranged from `0.418` to `0.477` across all three providers. On the pulse
before fan interaction, the control was quicker for both Gaussian providers,
and the comparison within the synthesized provider was inconclusive. After
fan interaction the control was quicker for the synthesized provider, and
both Gaussian comparisons were inconclusive. All cross-provider pulse
comparisons remained descriptive. For example, the `0.1` early pulse had
960 residual evaluations in each provider, with 16,338, 16,371 and 16,269
limiter slope changes for CK Gauss, public Gauss and synthesized CK.
[Run 1](timing-m4-max-1.json) · [Run 2](timing-m4-max-2.json)

## Timing controls and reproduction

The [host record](host-record.json) gives the Apple M4 Max chip name,
the original report digests and the observed failures. We queried the
chip name after the runs on the same machine. The [independent test](../../../tools/test_dg_step_records.py)
checks both timing records against the nine expected failures in the
2,022-check numerical study. It also checks all 576 timed outputs against
their corresponding untimed fields and work counts. Run
`python3 tools/test_dg_step_records.py` before interpreting the paired summary.


Each process linked all six candidates in one image. The second process
reversed object link order and problem order. The 12 blocks per problem
included each Williams sequence twice. Each measured solve included allocation,
stage work, retries, and the final copy. All six paths used the same projected
input and output buffers for a given problem. The checker verified each timed
field and its statistics outside the clock interval. All 576 timed calls passed
validation.

The Apple M4 Max runs used one calling thread. `mach_absolute_time` resolved
one tick as `125/3 ns` in both calibrations. About 89% of adjacent reads and
90% of empty-wrapper measurements yielded zero ticks. The captures retain
the raw ticks and overhead histograms. The elapsed times include overhead.
Core placement remained under macOS scheduling. Results cover these local
complete solves through the tested driver and components.

Use Python 3.10 or newer, NumPy, and Clang on Apple arm64. The runner verifies
both public source file hashes and the original archives. Supply `--source-dir`
for local copies of the pinned `implementations` folder. The runner exits with
status one when it records the expected numerical failures.

```sh
python3 benchmarks/lanyon/dg_steps/run.py --output /tmp/dg-steps-accuracy.json
python3 benchmarks/lanyon/dg_steps/run.py --timing-seed 47729 --output /tmp/dg-steps-run1.json
python3 benchmarks/lanyon/dg_steps/run.py --timing-seed 83239 --output /tmp/dg-steps-run2.json
python3 benchmarks/lanyon/dg_steps/review.py /tmp/dg-steps-run1.json /tmp/dg-steps-run2.json
```
