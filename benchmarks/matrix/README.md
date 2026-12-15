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
