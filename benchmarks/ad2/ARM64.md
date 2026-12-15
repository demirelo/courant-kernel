# Hand-written ARM64 versus optimized C++

The compiler won all 24 pairs in this small experiment. This comparison
tests one implementation on an Apple M4 Max. Other assembly schedules,
processors and algorithms can give different results.

| Initial state | C++ median | Assembly median | Median paired assembly time / C++ |
|---|---:|---:|---:|
| After a 512 MiB memory sweep | 385.23 ms | 455.47 ms | 1.175× |
| After a separate solve | 388.40 ms | 452.37 ms | 1.171× |

Both paths advanced 32 tracers on the same 256 × 256 periodic grid for
583 steps. We timed the update loop only. We excluded coefficient setup,
allocation, validation and the final copy. **These times cannot be compared
directly with the end-to-end [matched experiment](README.md).**

[The code](arm64.cpp) specializes both paths for 32 tracers. The C++17
compiler uses native CPU tuning at optimization level 3. It already emits
two-lane binary64 vector multiplies and adds. The hand-written ARM64
instructions use paired loads and stores and four independent two-lane
accumulators. Both paths preserve operation order and disable contraction.
All 48 measured outputs matched the native CK result bit for bit.

We warmed both code paths, then tested twelve vortex translations.
Each condition used each path first six times. Both paths used the same
buffers, coefficients and time loop. Before each measurement we either
read and wrote 512 MiB of unrelated memory or solved once using reordered
tracers. Neither procedure controls hardware cache state exactly.

The [raw data](arm64-m4-max.json) store the inverse ratio, C++ time divided
by assembly time. The table uses medians of the individual inverse pairs.
This short run uses one process and one compiler. It does not establish a
general limit on assembly performance.

## Reproduce on Apple Silicon

Use the [solver environment](../../docs/AD2.md) with Apple Clang.
Choose a new output filename.

```sh
.lake/ad2-env/bin/python benchmarks/ad2/arm64_trial.py --out .lake/arm64.json
clang++ -std=c++17 -O3 -mcpu=native -ffp-contract=off -fno-fast-math -fPIC \
  -S benchmarks/ad2/arm64.cpp -o .lake/arm64.s
```

A separate local diagnostic copied the same 16 MiB field between two
buffers 583 times with NumPy. The median of seven runs after warm-up was
131 ms. This measures copying alone. It cannot identify the limiting
resource in the stencil. A useful next test would advance several time
steps per cache-resident tile and measure the cost of extra boundary work.
