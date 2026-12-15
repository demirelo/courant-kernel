# Synthesized Burgers DG volume terms

The generator computes each weak-volume coefficient over the rationals. It
convolves the Legendre polynomials, integrates the even monomials, and merges
the symmetric index pairs. It emits the resulting sparse C11 expressions with
one binary64 rounding per nonzero constant. The Lean identities compute the
real weak volumes with an exact polynomial primitive. The Python test checks
the restricted C expressions against the identities and rejects changed-bit
and moved-product mutations.
[Specification](../../../docs/DG-SYNTHESIS-PRD.md) · [Generated C](../../../solver/burgers_volume_generated.h) · [Lean identities](../../../CourantKernel/ModalFlux.lean) · [Expression tests](../../../tools/test_burgers_volume.py)

For degrees 1 and 2, the mode-zero weak volume is zero. The mode-one volume is
`a0² + a1²/3` for degree 1 and `a0² + a1²/3 + a2²/5` for degree 2. The
degree-2 mode-two volume is `2a0 a1 + 4a1 a2/5`.

## Numerical verification

All 432 checks passed. Across 256 signed modal inputs per degree and every
projected input from the original Burgers DG cases, the largest scaled volume
error among the three paths was `2.06e−15`. The scale is the larger of one and
the sum of absolute polynomial terms for each output mode. The tolerance is
`1e−12` on that scale. The independent oracle integrates the flux and test
derivatives with an eight-point Gauss rule. The generated and original native
solvers used the same driver and limiter in all 26 configurations. Their
largest final modal difference was `8.56e−14`. The largest completed-step mass
balance gap was `9.72e−16`. [Accuracy record](accuracy-m4-max.json)

## Volume timing protocol

The benchmark calls the generated CK formula, the original CK Gauss volume,
and the pinned public Gauss volume through identical batch loops. All three
use the pinned degree-specific array-of-structures layouts, with 16-byte
cells for degree 1 and 24-byte cells for degree 2. Apple Clang uses `-O3`,
`-mcpu=apple-m4`, `-ffp-contract=off`, `-fno-fast-math`, and `-fno-lto`. The
recorded assembly shows floating-point multiplies, stores, and no function
calls in each of the six compiled batch functions. The monotonic timer measures
one complete batch call. Each candidate writes every output mode, including
mode zero. The verifier poisons and validates the full output outside the timer.

Each independent process uses 12 measurement sets per degree and cache
condition. All six candidate orders occur twice. The candidates share the
same modal data and addresses within each set. Each set and the warm-up have
distinct input bytes. Each hot batch fits inside the smaller reported L2 at
512 KiB for degree 1 and 768 KiB for degree 2, counting input and output.
The benchmark pre-touches both buffers before each hot call. The streaming
buffers total 128 MiB and 192 MiB, respectively. The benchmark sweeps 512 MiB
before each streaming call. macOS does not report a last-level cache size on
this host, so the streaming condition is identified by the sweep size. The
protocol assumes the sweep exceeds twice the last-level cache size. The runs
use one C calling thread. macOS core placement is uncontrolled.

The direction rule requires every individual ratio from both runs to fall on
the same side of one. Results describe the volume operation on this Mac.

## Recorded volume timings

Each cell in the first three timing columns gives the median nanoseconds per
cell for run 1 and run 2. Ratio ranges include all 24 paired sets for the
degree and condition. A ratio below one means the generated batch took less
time. [Run 1](timing-m4-max-1.json) · [Run 2](timing-m4-max-2.json)

| Degree | Condition | Generated | CK Gauss | Public Gauss | Generated / CK Gauss | Generated / public Gauss |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 1 | Cache resident | 0.305 / 0.305 | 0.427 / 0.427 | 0.366 / 0.366 | 0.625–0.857 | 0.667–1.000 |
| 1 | 512 MiB sweep | 0.330 / 0.356 | 0.429 / 0.437 | 0.405 / 0.419 | 0.753–0.865 | 0.783–0.896 |
| 2 | Cache resident | 0.610 / 0.610 | 1.099 / 1.099 | 0.916 / 0.916 | 0.471–0.667 | 0.529–0.857 |
| 2 | 512 MiB sweep | 0.617 / 0.581 | 1.138 / 1.097 | 0.922 / 0.880 | 0.495–0.615 | 0.619–0.733 |

The generated batch took less time than CK Gauss in every set. It also took
less time than public Gauss in every degree-2 and degree-1 sweep set. The
degree-1 cache-resident comparison against public Gauss was inconclusive under
the direction rule. The cache-resident spans measured 4 to 21 µs in 1 µs
increments. Four degree-1 sets tied at the recorded precision. Both captures
passed 636 checks and retain all sets, including ties.

Before timing, host samples showed about 75% to 85% idle CPU with routine
background services active, including one process using about one core. Other
project benchmarks were paused. These are measurements of two process runs on
one host under those conditions.

The separate Mach-clock replication retains both original records and applies
a two-tick rule across all four runs. [Replication and combined results](highres/README.md)

## Reproduce

Use Python 3.10 or newer with NumPy and a C11 Clang compiler. The script checks
the Git blob and SHA-256 of both public C files. Supply `--source-dir` to use
their local `implementations` folder. Use `--asm-dir` to retain the compiler's
assembly. The timing procedure uses the Apple arm64 compiler target.

```sh
python3 tools/synthesize_burgers.py --check
python3 benchmarks/lanyon/dg_synthesis/verify.py --output /tmp/dg-accuracy.json
python3 benchmarks/lanyon/dg_synthesis/verify.py --timing-seed 19494 --output /tmp/dg-volume-run1.json
python3 benchmarks/lanyon/dg_synthesis/verify.py --timing-seed 61547 --output /tmp/dg-volume-run2.json
python3 benchmarks/lanyon/dg_synthesis/review_runs.py /tmp/dg-volume-run1.json /tmp/dg-volume-run2.json
```
