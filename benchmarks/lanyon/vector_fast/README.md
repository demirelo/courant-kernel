# Faster exact wave-speed selection

CK reduced the median time to check 288 interfaces from about 65 ms
to about 18 ms on one Apple M4 Max. This comparison measures two
implementations of CK's exact endpoint search. It measures neither
a complete PDE solve nor Lanyon's service.

## What changed

The [original search](../vector_lf/synthesis.py) searches the binary64
number line for the smallest value covering both endpoint speeds.
The [new search](fast.py) starts with a floating-point estimate.
It accepts that estimate only if the exact tests pass and the next
smaller value fails, or if the speed is zero. It can move up or down
by four representable numbers. If the estimate fails, CK runs the
original search. Both paths validate inputs, construct a certificate
and compute the two signed fluctuations from supplied physical fluxes.

The [acceptance run](verified.json) used 4,176 faces from the
[standard vector audit](../vector_lf/README.md) and the
[2D Euler supplement](../euler_waves/README.md). Both paths matched
every archived result and certificate bit for bit. The new path
matched on the first estimate 3,730 times. It needed one adjustment
445 times and two adjustments once. It used 16,182 exact endpoint
tests against 524,362 in the original search. The acceptance runner
counted the actual calls independently of the reported work.

The [proof](../../../CourantKernel/FastWave.lean) gives necessary and
sufficient real inequalities for the supplied fast magnetosonic
formula. The Python implementation uses rational arithmetic for
the decisions. The proof does not certify the Python implementation
or bound waves between the two endpoints.

## Matched times

| Run | Original median | New median | Paired speedup | 95% interval | Forced fallback cost |
|---|---:|---:|---:|---:|---:|
| [1](campaign-1.json) | 65.69 ms | 18.18 ms | 3.65× | 3.54–3.68× | +10.6% |
| [2](campaign-2.json) | 64.05 ms | 17.64 ms | 3.62× | 3.56–3.66× | +11.4% |

Each process ran 12 matched pairs in each mode after a warm-up.
Both methods ran first six times. The paired speedup is the median
of original time divided by new time within each pair. The intervals
use 20,000 bootstrap samples stratified by order. Both order medians
and both lower limits exceeded the 1.20 threshold. All 6,912 measured
standard calls used the estimate or a neighbor. The separate stress
mode forced four adjustments and fallback on all 6,912 calls.
Its cost uses the median of new time divided by original time.
Both stress medians were between 1 and 1.35, and both order medians
in each run were below 1.35. These limits apply to the batch medians.

Each batch selected four pairs per direction from the fixed pool of
40. Pairs can recur across batches. All 52 ordered batch hashes differed,
including the warm-ups. The methods shared inputs and physical flux
arrays. Neither method used an answer cache. The timers include the
search, validation, certificate creation, both fluctuations and result
collection. They exclude input generation, physical flux calculation,
comparisons and hashing. The optimized time includes search statistics.
The runner used one Python thread on CPython 3.12.12. It recorded system
load averages near four on a 16-core machine without reserving a core or counting native operating system threads.

The [plan](../../../docs/VECTOR-FAST-PRD.md) defines the distribution
and gates. Commit `460ba89` froze the [schedules](freeze.json), source
identities and timing code before the two runs. The SHA-256 digest
of the schedule file starts with `18611c19`. The runner checks the
loaded modules and rechecks each input batch after timing. The
[record audit](audit_times.py) regenerates the schedules, telemetry,
intervals and decisions. Timings themselves are observations.

## Reproduce

Run from the project root using CPython 3.12. Use a new directory
for every attempt. The last two commands run new timing campaigns.

```sh
set -e
v=benchmarks/lanyon/vector_fast
mkdir -p .lake
out=$(mktemp -d .lake/wave-search.XXXXXXXX)
python3 -B -m unittest discover -s "$v" -v
python3 -B "$v/verify_fast.py" --out "$out/checked.json"
python3 -B "$v/audit_times.py"
python3 -B -X pycache_prefix="$out/cache1" "$v/measure.py" --seed 2026121501 --out "$out/run1.json"
python3 -B -X pycache_prefix="$out/cache2" "$v/measure.py" --seed 2026121502 --out "$out/run2.json"
```
