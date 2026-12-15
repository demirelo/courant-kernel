# Rounding the Orszag–Tang initial field

The [primary calculation](../mhd2/README.md) missed the symmetry limit
at 1024². Its largest error was 1.18 × 10⁻⁷. The limit was 10⁻⁷.
The original result and default initialization stand. The
[follow-up protocol](../../../docs/MHD-ROUNDING-PRD.md) fixes a new
initialization and two perturbations before collection. All runs use
the original C solver on the periodic unit square with eight work
partitions, γ = 5/3, cleaning speed 3 and final time 0.5.

## Results

All four independently rounded fields retained exact half-turn
symmetry through the final step. Each grid passed every check. CK can
use these fields as additional reference inputs for this vortex.
Both 1024² energy perturbations also passed all checks.

| Grid or energy seed | Accepted steps | Initial half-turn error | Final half-turn error | Normalized div B | Maximum integral drift | All checks |
|---|---:|---:|---:|---:|---:|---|
| 128² | 1,098 | 0 | 0 | 0.000753 | 3.38e-14 | Pass |
| 256² | 2,195 | 0 | 0 | 0.000332 | 5.16e-14 | Pass |
| 512² | 4,389 | 0 | 0 | 0.000143 | 1.52e-12 | Pass |
| 1024² | 8,778 | 0 | 0 | 5.86e-05 | 4.17e-12 | Pass |
| 2026121503 | 8,778 | 1.11e-16 | 2.559e-08 | 5.86e-05 | 4.17e-12 | Pass |
| 2026121504 | 8,778 | 1.11e-16 | 5.697e-08 | 5.86e-05 | 4.17e-12 | Pass |

At 1024² the rounded input differs from direct evaluation by at most
3.61 × 10⁻¹⁶ across all fields. For the rounded sequence, mean absolute
density differences after averaging each finer field onto its coarser
grid were 0.010672, 0.006881 and 0.003825. The observed orders were
0.633 and 0.847. These measure agreement between successive grids.
An exact physical solution would be needed to measure the true error.

Each sensitivity run changes energy in every cell by one representable
value. A fresh low bit from PCG64 selects the direction at each cell.
The resulting initial half-turn error grew by factors of 2.305e+08 and 5.131e+08.
These two trials give no general bound on sensitivity. The
[replay report](results.json) gives component differences and the
two decisions separately. The [original records](study/summary.json)
identify the raw files. A successful audit can confirm a failed test.

## What CK checks

- [Initialization](initial.py) encloses the analytic means using Arb
  at 160 bits. It checks the exact binary64 rounding boundaries and
  evaluates each index directly. No cell comes from a reflected cell.
  It checks independent axis formulas and 256 full cells per grid.
- [Replay](audit.py) uses antiderivatives at 85 decimal digits to
  check every initial component. It verifies the step sequence,
  digests and terminal fields, and computes the gates again. The
  table uses the original integral summation. The replay also checks
  the decision with accurate summation. It relies on the native report
  for stage extrema, maximum Courant sum, partitions, retries and
  slope resets. The archive contains the library digest only.
- [Lean](../../../CourantKernel/MHDPlane.lean) proves symmetry for
  the real discrete update with a supplied list of step scales. For
  the physical interpretation, density and pressure must stay positive.
  The proof gives no guarantee about the step controller, binary64
  rounding, asymmetric inputs or the continuum solution.

This study gives no timing ratio. The [pinned public components](../mhd2/README.md#pinned-components)
reject the cleaning speed of this calculation.

## Reproduce

From the source root, use a fresh virtual environment with Python 3.12.
The recorded host used Python 3.12.12 and Apple Clang 21 on an M4 Max.
For saved-output replay, extract the validation ZIP to `validation`.
Use a new report path on each run.

```sh
python3 -m pip install 'numpy==2.5.5' 'python-flint==0.9.0'
dir=benchmarks/lanyon/mhd_rounding
python3 -B -m unittest discover -s "$dir" -v
python3 -B "$dir/run.py" --replay --out validation/study --audit replay.json
```

For a fresh collection, run on macOS. Allow about 1 GiB for data.
The driver runs the collector and then checks the saved output.
Use its checked report for acceptance. The collector alone produces
a provisional summary.

```sh
CC=clang python3 -B "$dir/run.py" --out new-study --audit new-audit.json
```

Exit code 0 means both decisions passed. Code 1 means at least one
decision failed. Code 2 indicates an invalid audit or incomplete
collection. Inspect the report and raw records for the cause.
