# Two-dimensional Burgers test record

## Before timing

We fixed the [protocol](BURGERS2-PRD.md) before measuring solver performance.
We chose one shared Gauss grid per cell so each nonlinear field value serves
both directions. We also fixed the order of operations for the step count.
At the requested time the ratio T/0.08 equals 1.25 in binary64. All paths
take 30, 60 and 120 steps on the three grids.

- The [component checks](../benchmarks/lanyon/burgers2_probe/README.md) ruled out both public volume functions. Both public face variants passed with a stated guard for simultaneous zero traces. We retained the failed rows.
- An early negative test expected a piecewise constant pair of opposite unit states to exceed the stage bound. The degree-one step stayed within it. We replaced this test input and checked the new bound excursion with independent quadrature. Both degrees now exercise rejection. The solver bounds and accuracy gates stayed fixed.
- The [accuracy record](../benchmarks/lanyon/burgers2/results-m4-max.json) passed the original full-field convergence tests. A repeat on the same machine gave identical JSON. A preliminary untimed run with all three providers reached the requested final time on every 48² case.
- After review we skipped identically zero derivative terms in the Gauss path. We also precomputed the Gauss weight products and applied the same non-aliasing declarations to both kernels. This avoids extra floating-point work in the baseline. We repeated the accuracy checks before timing.
- The initial timing harness checked two runs against one another. Review identified the need to bind the results to specific sources, check the actual calls and rederive eligibility from the measurements. We added these checks before collecting timings. Validation counters run outside the measured library.

The first two preflights in commit `aadb402` used opposite link orders.
Both passed, with zero timed blocks. Review identified a possible
source-name collision in the compiler search path. Neither source name
existed in the searched project directories. For the second preflight
we use absolute paths to the verified copies and check the dry run
before collecting timings.

## Timing policy

Run seed 79193 first and 83527 second. Retain both records and report
every failed or inconclusive comparison. If a process fails to write a
record, log the failure before any new attempt. A preflight with zero
timed blocks is a validation run. Exclude it from timing statistics.

## Recorded attempts

Commit `35ee5fb` fixed the [version 2 manifest](../benchmarks/lanyon/burgers2_time/frozen-manifest.json)
and the [dry-run review](../benchmarks/lanyon/burgers2_time/preflight-v2-paired-m4-max.json).
Both dry runs passed. Together they checked 36 warm-ups and 36 replays
with callback counts. The table contains every timing attempt.

| Seed | Link and problem order | Timed calls | Outcome |
|---|---|---:|---|
| [79193](../benchmarks/lanyon/burgers2_time/timing-m4-max-1.json) | Forward | 216 | All verified |
| [83527](../benchmarks/lanyon/burgers2_time/timing-m4-max-2.json) | Reverse | 216 | All verified |

The [paired review](../benchmarks/lanyon/burgers2_time/paired-m4-max.json)
retains all 288 comparisons. Two comparisons share the same generated
CK call in each block. These comparisons are dependent. Each problem
and comparison uses 24 pairs. Both the two-tick and 2% margins held for
every pair. No attempts were discarded or repeated.
