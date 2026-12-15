# Compile a periodic advection problem

Start with the [short input](../../../examples/pulse-short.json) or the
[explicit input](../../../examples/pulse-explicit.json). Both describe a
square pulse on a periodic unit line. The compiler resolves the first
input to the method and boundary conditions in the second input.

## Run the solver

Use Python 3.11 or later, Clang and the repository Lean toolchain.
Start from the repository root. Use fresh output paths.

```sh
set -e
lake exe cache get
lake build --wfail CourantKernel Tests
out=$(mktemp -d)
python3 tools/compile_pulse.py build examples/pulse-short.json --output "$out/demo"
"$out/demo/demo.sh" "$out/result.f64le"
cmp "$out/result.f64le" "$out/demo/trace-generated.f64le"
python3 tools/compile_pulse.py verify "$out/demo"
python3 tools/compile_pulse.py suite --output "$out/tests"
```

The result contains 144 consecutive fields, starting at time zero. Each
field contains 64 little-endian binary64 cell averages in increasing
index order. The verifier checks archive digests and rebuilds in a
temporary directory. It runs the new binaries. It reports differences
in compiler binary hashes separately. A manifest alone cannot
authenticate a third-party executable.

To change the problem, specify at least three cells and a constant
velocity. Set a positive final time and a target Courant number strictly
between zero and one. Set the pulse height and distinct endpoints in
the unit interval. A left endpoint greater than the right endpoint
wraps the pulse through zero. Use strings such as `"9/10"` for rational
numbers. The compiler checks finite stored values, step bounds and
the exact Courant inequalities on the stored parameters. It limits a
complete trace to 4,194,304 cell values.

## What the compiler generates

The [graph](m4-max/graph.json) defines one minmod predictor scheme.
It specifies periodic neighbor reads and the ordered operations for
planning, reconstruction, waves and the final update. The
[C emitter](../../../tools/pulse_c.py) and the
[Lean emitter](../../../tools/pulse_lean.py) read the same graph.
The generated C uses the existing runtime driver. No kernel contains a
precomputed answer or a switch for the deployment pulse.

[Lean](../../../CourantKernel/Pulse.lean) proves that the generated real
update equals the independent limited wave update on every periodic
state. It conserves mass. Under the Courant condition, the sum of the
absolute differences between adjacent cells cannot increase.
[Deployment tests](../../../Tests/PulseDeployment.lean) prove the
condition and apply the 143-step results for velocities +1 and −1.
They cover the exact time step 2/143 and the exact real value of the
stored step. The [replay](pulse_machine.py) compares the Lean constants
against the bits of the native plan.

The separate binary64 tests compare every C field with the independently
written CK wave1 solver and with the generated Lean Float program. Those
checks apply to the recorded runs. The proof covers real arithmetic.
It does not certify a compiler, arbitrary floating-point executions or
the error against the continuous PDE.

## Local pulse results

Generated CK matched handwritten CK within the 2% band in both
directions on one Apple M4 Max. Against CK's adapter for Lanyon's
public C components, generated CK took less time in all 96 pairs.
The median paired ratios were 2.808–2.814. The test measures local
execution with the same numerical method and driver.

The table gives the median baseline time divided by generated CK
time for each process. Parentheses give the order-stratified 95%
bootstrap interval. Each row includes 48 pairs across the two processes.

| Baseline | Velocity | Process 1 | Process 2 | Decision |
|---|---:|---:|---:|---|
| Handwritten CK | +1 | 1.0024 (1.0011–1.0054) | 1.0034 (1.0023–1.0065) | Match |
| Handwritten CK | −1 | 1.0034 (1.0014–1.0057) | 1.0057 (1.0035–1.0073) | Match |
| Adapted public C | +1 | 2.8125 (2.8072–2.8160) | 2.8077 (2.8056–2.8098) | CK faster |
| Adapted public C | −1 | 2.8140 (2.8093–2.8308) | 2.8093 (2.8053–2.8115) | CK faster |

The two processes measured 196,608 solves. The shortest batch took
3.915 ms. Median times per solve ranged from 7.71 to 7.75 µs for
generated CK and 21.66 to 21.77 µs for adapted public C. The two CK
kernels had distinct addresses and different instruction sequences.

Generated C, handwritten CK and Lean Float agreed bit for bit across the 620 recorded
fields in 17 cases. The largest absolute difference from the adapted
public components was below 1.78 × 10⁻¹⁵. After two trips around the
unit line the pulse had a mean absolute error of 0.048223 against the
exact cell averages. Both smooth sine waves showed a final refinement
order of 2.069.

Six clean output directories gave the same normalized input, graph,
generated sources and field bits. The full command took 12.54–13.13 s
with a median of 12.76 s. The median emission time was 2.34 ms.
The command also refreshed dependency builds, compiled the programs,
checked the Lean proofs and compared the outputs. These phase costs
cannot establish hosted generation speed.

### Reporting correction

Both processes finished and all pairs passed validation. The report
then stopped with a missing `public_first` key. The original formatter
renamed that key to `baseline_first` before applying the decision rule.
The correction moves the rename after the decision. It preserves
the two input files, seeds, bootstrap procedure and 2% threshold.
No timed solve was repeated or removed. An independent calculation
reproduced all eight intervals and the four decisions.

See the [original reporting source](m4-max/pulse_protocol.py.txt),
[archived source and run hashes](pulse_archive.py),
[frozen inputs](m4-max/freeze.json), [build and proof records](m4-max/reproducibility.json),
[accuracy checks](m4-max/accuracy.json), [first run](m4-max/run-1.json),
[second run](m4-max/run-2.json) and [final decisions](m4-max/paired.json).

## Check the comparison

The [protocol](../../../docs/PULSE-COMPILER-PRD.md) uses the
[published pulse task](https://lanyon.ai/research/linear-benchmarking/).
It measures structured generation locally. It does not measure hosted
prompt interpretation, generation or panel scores.

The [adapter](../wave1/lanyon_wave.c) calls
[pinned public C components](https://github.com/lanyonai/AdvectionDiffusion/blob/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations/linear_advection_1d.c).
It uses CK's predictor and includes adaptation costs. All three paths
share a driver, time integrator, strict compiler options, storage layout
and allocation policy. The harness fills the input and output pages
before each batch. Each solve creates and destroys its own plan. The
operating system controls the processor core and hardware caches.

Run the archive checks on any supported host. To repeat the six builds,
use a fresh directory.

```sh
line=benchmarks/lanyon/pulse
python3 -B -m unittest discover -s "$line" -v
python3 -B "$line/reproduce.py" "$out/reproduction"
```

The timing harness requires macOS on arm64 and the audited machine
code. Set `pins` to the directory containing the pinned
`linear_advection_1d.c`. A different machine-code digest requires a new
inspection and study. The linked-code check traces the clock boundary,
allocation and indirect calls. A deliberately substituted solver must
fail the inspection and an independent call counter.

```sh
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B "$line/pulse_measure.py" prepare "$out/timing" --pins "$pins" --evidence "$out/reproduction/evidence.json"
python3 -B "$line/pulse_measure.py" 1 "$out/timing"
python3 -B "$line/pulse_measure.py" 2 "$out/timing"
python3 -B "$line/pulse_protocol.py" "$out/timing"
```

Each process measures 24 pairs per condition, with 12 in each order.
Each member of a pair solves 512 problems. The starting position
rotates through all 64 shifts eight times. The archive stores each
distinct endpoint once per method and velocity. Replay reconstructs
every ordered batch and checks hashes of input and output fields,
all 512 plan records, statuses and normalized kernel addresses.
The procedure retains every observation and stops on failure.

## Signed zero and historical timings

The live generator and wave1 now choose the negative sign for the minimum
of opposite zeros and the positive sign for the maximum. Linux C libraries
can return a different sign for these ties. The binary64 replay checks
the sign bit in both plans.

The published measurements use velocities +1 and −1 and predate this
change. The m4-max directory retains the original emitter, wave1 source
and replay checker as text. Replay verifies the old and current digests
separately. The recorded times apply to the original build only.
