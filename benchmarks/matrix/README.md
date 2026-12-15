# Matrix compiler calibration

Run from the repository root with Clang, Lean, Python 3.12 and NumPy.
Use new paths for each output. The compiler checks Lean by default.

```sh
printf '%s\n' '{"version":1,"matrices":[[[0,-1],[-1,0]]]}' > pair.json
python3 -B tools/compile_waves.py --spec pair.json --output pair
python3 -B tools/matrix_float.py --spec pair.json --nx 7 --steps 3 --c-source pair/waves.c --output replay.json
python3 -B tools/matrix_accuracy.py --output calibration.json
python3 -B tools/matrix_float.py --suite --output synthetic-replay.json
```

Read `pair/waves.h` for the solver interface. Inspect the generated
`Waves.lean`, `InstanceSignatures.lean` and `manifest.json` for the real
arithmetic statements and their axiom checks. The compiler accepts only
the [specified signed blocks](../../docs/MATRIX-WAVE-COMPILER.md).
The native comparison checks the recorded binary64 words. The proofs
do not cover arbitrary compiled machine code.

## Calibration history

1. Two signed-pair cases passed.
2. The negative-speed case and opposite-axis controls also passed.
3. The stationary three-component case exposed a Lean proof failure.
   The proof did not simplify component indices above one.
4. The compiler rejected a change to its source during calibration.
5. All four synthetic systems passed after the index proof fix.
   This run includes the stationary mode and six travelling modes.

Each numbered JSON file keeps that attempt. The failure messages replace
local interpreter and temporary paths with placeholders. The compiler
inventory subsequently added imports of the axiom audit. The independent
synthetic replay records 8,411 matching words on 15 cases and detects
seven live mutations. See the [trial protocol](../../docs/MATRIX-TRIAL.md)
for the separate generalization test. No calibration measures speed.

## Trial results

Commit `a49d0ca` froze the compiler, trial driver and protocols. The first
run passed with unchanged sources. The family was known in advance. The
[trial](trial/results.json) used three concrete systems created after
the freeze. For each system Lean checked 30 theorem statements about
that instance. The native and Lean Float traces matched on 3,850
binary64 words in total.

| System | Words | Last limited order | Last centered order |
|---|---:|---:|---:|
| Unit acoustics | 1,050 | 1.902 to 1.903 | 2.001 to 2.005 |
| Signed permutation of acoustics | 1,050 | 1.902 to 1.903 | 2.001 to 2.005 |
| Five coupled components | 1,750 | No accuracy study | No accuracy study |

Both acoustic systems preserved the stationary mode exactly. The largest
component mean drift was below 4.65 × 10⁻¹⁴ across the travelling modes.
Each order uses the 128 to 256 refinement. The synthetic system tests
noncommuting directions. No speed comparison was made.

To repeat the trial, use the frozen source versions and a new output path.

```sh
python3 -B tools/matrix_trial.py --output trial-replay
```

The trial checks source hashes before and after the run. The recorded
binary64 comparisons are local to each run. Different math libraries
can change the last bits of trigonometric initial values.
