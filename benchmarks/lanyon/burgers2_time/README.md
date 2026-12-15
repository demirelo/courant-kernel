# Complete 2D Burgers DG solves

The benchmark measures six 48 × 48 periodic solves to `t = 0.1`. Degree 1 and
degree 2 each run the smooth single mode, signed mixed wave and stationary
transverse wave. One driver advances the projected modal fields with
fixed-step SSPRK3, four transverse face nodes, and no limiter. The
conservative step expression is `ceil((T / 0.08) × (nx + ny))`. Each complete
solve has 120 accepted steps, 360 residual evaluations, and 3,317,760 face
nodes per direction. [Experimental specification](../../../docs/BURGERS2-PRD.md)

Two comparisons use three provider combinations. The volume comparison
uses CK's generated exact moments or CK's shared Gauss evaluation on the
same face routines. The public face comparison uses the generated CK
volume with either CK faces or the pinned public reconstruction and local
Lax–Friedrichs functions. The public adapter applies the continuous
numerical flux value at a simultaneous zero, where the pinned wave formula
divides by zero. Each public volume failed its equivalence gate and is
absent from timing. [Pinned component checks](../burgers2_probe/results.json)

## Timing conditions

Each process links all providers, the common driver and the timer into one
library. All objects use Clang `-O3 -mcpu=apple-m4 -fno-lto
-ffp-contract=off -fno-fast-math`. The second process reverses object link
order and problem order. One calling thread runs on Apple M4 Max. The
[frozen manifest](frozen-manifest.json) binds the compiler version, flags,
pinned Git blobs, sources, protocol, accuracy and public probe records.
Each public adapter includes a verified file at its absolute path. The
public adapter builds suppress four warning classes from the pinned C
source. All providers use the same optimization flags. The runner and
reviewer check the manifest and refuse to overwrite an archive.

Both check-only runs validated all six problems before timing. For each
provider, a separate library counted 829,440 volume calls, 6,635,520 trace
calls per axis and 3,317,760 flux calls per axis. The counted solve returned
the same field and work as the uninstrumented validation solve. The timing
library excludes the counter code. The original preflights used the first
manifest. The v2 review also checks the warm-up work and absolute include
paths. [First v2 preflight](preflight-v2-m4-max-1.json),
[second v2 preflight](preflight-v2-m4-max-2.json),
[paired v2 preflight review](preflight-v2-paired-m4-max.json)

For each problem, the same input and output buffers serve all providers.
Each uses the same distinct warm-up input and the same pre-touch after the
output is filled with nonfinite values. Every timed call includes solver
allocation and setup, all residual and stage work, and the final write.
Input preparation, buffer conditioning and output validation stay outside
the Mach-clock interval. The archives retain raw ticks and clock calibration.

Each process runs 12 blocks, with all six provider orders repeated twice
when three providers are eligible. A comparison requires complete and
correct solves, equal step and face-node work, unchanged inputs and maximum
absolute modal differences of at most `1e-9`. The reviewer checks every raw
timed field digest and work report against its validated solve and checks the
volume pair against the independent accuracy archive. A directional
decision requires all 24 paired differences to exceed both two ticks and 2%
of the larger time. The results describe these local complete solves.

## Reproduce

Run from the repository root on Apple M4 Max with Python 3, NumPy and Clang.
Pass `--source-dir DIR` to use local copies of the pinned C files. Use
`--check-only` to validate fields and work without measuring solves.

```sh
python3 benchmarks/lanyon/burgers2_time/run.py --seed 79193 --check-only \
  --output /tmp/ck-burgers2-preflight-1.json
python3 benchmarks/lanyon/burgers2_time/run.py --seed 83527 --check-only \
  --output /tmp/ck-burgers2-preflight-2.json
python3 benchmarks/lanyon/burgers2_time/review.py --check-only /tmp/ck-burgers2-preflight-1.json \
  /tmp/ck-burgers2-preflight-2.json --output /tmp/ck-burgers2-preflight-paired.json
python3 benchmarks/lanyon/burgers2_time/run.py --seed 79193 --output /tmp/ck-burgers2-time-1.json
python3 benchmarks/lanyon/burgers2_time/run.py --seed 83527 --output /tmp/ck-burgers2-time-2.json
python3 benchmarks/lanyon/burgers2_time/review.py /tmp/ck-burgers2-time-1.json \
  /tmp/ck-burgers2-time-2.json --output /tmp/ck-burgers2-paired.json
```
