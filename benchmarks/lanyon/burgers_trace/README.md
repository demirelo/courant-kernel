# Burgers native and Lean Float replay

The [M4 Max archive](results-m4-max.json) records 25 cases and 4,484
frames. Native C and independent Lean Float agreed on all 1,606,869
cell values and 8,968 transfer values, including every sign of zero.
Repeated native calls to `ck_burgers_step` agreed bit for bit with
`ck_burgers_solve` on each final field and cumulative boundary transfer.

The replay used the four [original fixture schedules](../burgers/run.py)
on 64, 128, 256 and 512 cells. The largest final-field difference from
the [original native archive](../burgers/m4-max.json) was zero.
Additional cases exercised seeded signed inputs, signed zeros and constant
states with both boundary types. The original solver and fixture sources
match the SHA-256 digests in the original archive.

| Check | Largest value across cases |
| --- | ---: |
| Total variation rise in a complete step | 4.44e-16 |
| Input range violation | 0 |
| Physical mass residual in a complete step | 1.11e-16 |
| Physical mass residual after accumulated transfer | 1.67e-16 |
| Cell difference from independent conservative flux evaluation | 2.22e-16 |
| Transfer difference from independent conservative flux evaluation | 3.47e-18 |

Each of the four steps in the open gain case added mass. The integrated
gain was 0.05795069893870735. Each of the four steps in the reversed
open case removed mass. The integrated loss was 0.048808554708172976.
Both cases used a domain of length 1.3 and changed their endpoint
averages. The periodic cases reported zero boundary transfer.

The runner derives the expected step count from the decimal fixture inputs.
It then checks the binary64 step duration and scale returned by the native
plan. The exact rational product of the stored scale and speed bound stayed
at or below one third. In the three-cell rounding case that product was
1351079888211149/4503599627370496. It exceeded both exact decimal 0.3 and
the binary64 value of 0.3. The other cases were at or below both nominal values.

Each trace record contains a little-endian 64-bit step index, two binary64
words for that step's boundary transfer and the running total, and one
binary64 word per cell. The record for step zero contains the input and two
positive zeros. The archive binds both traces and the fixture of each case
by SHA-256 and records the compiler actions for both builds.

The replay checked 200 native API rejections for invalid input while
preserving the caller's output and the last recorded transfer. The two
fixture readers also rejected nonfinite or out-of-range values and wrong
input lengths. Tests altered field words, transfer words, step indices and
schedule values. Separate sign-only mutations checked the zero-sign reports
for all three quantities.

## Replay

Run from the repository root with Python 3.11 or newer, NumPy, Clang and
the Lean toolchain from `lean-toolchain` on `PATH`.

```sh
python3 benchmarks/lanyon/burgers_trace/run.py --output /tmp/burgers-replay.json
```

Use a new output path. The runner checks the Clang compile actions for
`-ffp-contract=off` and disabled fast math. It checks the observed cases
against the [native execution requirements](../../../docs/BURGERS-VERIFY-PRD.md).
