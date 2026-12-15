# Mach-clock replication of Burgers volume timing

The synthesized volume took less time than both Gaussian volume paths in all
48 degree-1 and all 48 degree-2 sets under the `512 MiB` sweep condition and
the combined two-tick rule. Both cache-resident comparisons with the public
Gaussian volume were inconclusive under that rule. [Four-run comparisons](four-run-m4-max.json)

## Calibration and execution

The two new processes used seeds `93247` and `172817`. They reused the
original candidate batches, order balance, cache treatment, and full output
checks. The timing wrapper read `mach_absolute_time` around the same batch
call and converted the elapsed ticks with `mach_timebase_info`. Both runs
reported `125/3` ns per hardware tick. The smallest positive adjacent-read
interval was one tick, about `41.667 ns`, in both runs. Each calibration
included 4,096 adjacent clock reads and 4,096 empty batch calls. Both runs
passed all 637 checks. [Apple timebase conversion](https://developer.apple.com/library/archive/qa/qa1398/_index.html) · [Run 1](timing-m4-max-1.json) · [Run 2](timing-m4-max-2.json)

| Calibration | Run 1 zero / nonzero | Run 2 zero / nonzero | Nonzero span |
| --- | ---: | ---: | ---: |
| Adjacent clock reads | 89.38% / 10.62% | 89.84% / 10.16% | One tick |
| Empty batch call | 90.53% / 9.47% | 90.99% / 9.01% | One tick |

The empty-call median was zero at the recorded resolution. Every nonzero
empty call was one tick, stored as `41 ns` after conversion to integer
nanoseconds. The recorded volume times include the timer and call overhead.
Both captures retain calibration histograms and raw ticks for every measured
batch.

The runs were sequential on one Apple M4 Max. Other project benchmarks had
completed or were paused. macOS core placement was uncontrolled. The host
reported 16 MiB and 4 MiB L2 sizes for its performance and efficiency
clusters. The `512 MiB` sweep is assumed to exceed twice the unreported shared
cache capacity. [Original volume protocol](../README.md) · [Replication protocol](../../../../docs/DG-HIGHRES.md)

## New runs under the original strict rule

Each timing cell gives the median nanoseconds per cell for run 1 and run 2.
Ratio ranges include all 24 pairs from the two Mach-clock runs.

| Degree | Condition | Generated | CK Gauss | Public Gauss | Generated / CK Gauss | Generated / public Gauss |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | Cache resident | 0.280 / 0.294 | 0.364 / 0.404 | 0.341 / 0.364 | 0.685–0.865 | 0.727–0.910 |
| 1 | 512 MiB sweep | 0.308 / 0.307 | 0.402 / 0.402 | 0.380 / 0.379 | 0.722–0.807 | 0.756–0.859 |
| 2 | Cache resident | 0.562 / 0.562 | 1.062 / 1.063 | 0.854 / 0.852 | 0.469–0.596 | 0.589–0.738 |
| 2 | 512 MiB sweep | 0.565 / 0.566 | 1.064 / 1.064 | 0.856 / 0.851 | 0.505–0.551 | 0.600–0.699 |

All replicated generated-to-Gauss ratios were below one. The two original
captures and their strict-rule verdicts remain recorded separately.
[Original timings](../README.md#recorded-volume-timings)

## Combined two-tick rule

The combined test requires the same direction in all 48 pairs. It treats
differences of up to `2,000 ns` in the original captures and `84 ns` in the
Mach-clock captures as ties. These thresholds account for the timing
increments. Host scheduling remains uncontrolled.

| Degree | Condition | Generated versus CK Gauss | Generated versus public Gauss |
| ---: | --- | --- | --- |
| 1 | Cache resident | Inconclusive, 26 lower and 22 ties | Inconclusive, 24 lower and 24 ties |
| 1 | 512 MiB sweep | Lower in all 48 pairs | Lower in all 48 pairs |
| 2 | Cache resident | Lower in all 48 pairs | Inconclusive, 47 lower and one tie |
| 2 | 512 MiB sweep | Lower in all 48 pairs | Lower in all 48 pairs |

The measurements apply to these volume batches. The shared-driver check
establishes numerical agreement across the original 26 test configurations.

## Reproduce

Run from the repository root on Apple arm64 with Python and NumPy. Omit
`--timing-seed` for the correctness checks and timebase query alone. The
comparison script takes the two original captures followed by the two
Mach-clock captures.

```sh
python3 benchmarks/lanyon/dg_synthesis/highres/run.py --timing-seed 93247 --output /tmp/dg-highres-1.json
python3 benchmarks/lanyon/dg_synthesis/highres/run.py --timing-seed 172817 --output /tmp/dg-highres-2.json
python3 benchmarks/lanyon/dg_synthesis/highres/compare.py \
  benchmarks/lanyon/dg_synthesis/timing-m4-max-1.json \
  benchmarks/lanyon/dg_synthesis/timing-m4-max-2.json \
  /tmp/dg-highres-1.json /tmp/dg-highres-2.json
```
