# Local Lean build timings

These measurements compare commit `3c21401` with R10 commit `1470985` on one Mac.
They predate the R11 framework and its seven additional acceptance modules.
Both builds used Lean 4.31.0 and the same pinned, precompiled dependencies.
Times exclude installation, downloads, Python checks and GitHub Actions setup.

| Workload | Original | R10 | Ratio |
|---|---:|---:|---:|
| Clean project build and all Lean checks | 461.91 s | 40.62 s | 11.4× |
| Repeat checks with unchanged sources | 380.58 s | 2.52 s | 151× |

The clean original run spent 81.33 s building the library and 380.58 s running
48 acceptance modules in separate processes. The repeat baseline uses the
same measured loop time with an already built library. It omits the cost of
a second library build. The original loop always rechecks every test.

The clean R10 run spent 38.723 s building the library and 51 acceptance
modules together and 1.892 s checking coverage. Five unchanged runs including
coverage took 2.667, 2.733, 2.494, 2.498 and 2.517 s. The table uses the
median. Lake reused previously checked modules. A source edit can invalidate
many modules, especially if it changes the grid definitions.

The local build alone took a median of 1.359 s for five unchanged runs.
In a separate copy, adding a different small proof to `Tests/R2Stability.lean`
rebuilt only that module. Three builds took 9.654, 3.007 and 3.050 s.

Each clean measurement and the original test loop ran once. Other development
work overlapped parts of the baseline. Treat the ratios as local observations.
They measure proof checking and cache reuse. They do not measure solver execution.

## Repeat the comparison

Use separate fresh checkouts. Run `lake exe cache get` in each before timing.
For the original checkout, time `lake build --wfail` and the acceptance loop
from its README separately. For R10, time the following commands in Bash.

```bash
set -euo pipefail
lake build --wfail CourantKernel Tests
modules=()
while IFS= read -r -d '' file; do
  modules+=("$file")
done < <(find Tests CourantKernel -type f -name '*.lean' -print0)
lake build --wfail --no-build CourantKernel.lean "${modules[@]}"
```

The last command verifies that Lake has current artifacts for each source file.
CI also rejects an empty test tree. Repeat with the same sources and build
directory to measure the cost of an unchanged run.
