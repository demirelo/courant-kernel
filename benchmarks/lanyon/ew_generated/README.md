# Two signed Euler waves on the four-region test

**Consistent win against adapted public C on the local explicit-wave test.** The median ratio of adapted public C time to generated CK time
was 1.739× on the 800 × 800 grid. The eight ratios ranged from
1.625× to 1.857×. The median was 1.778× with CK first and 1.703×
with adapted C first.

The [detailed benchmark](https://lanyon.ai/research/linear-benchmarking/)
asks the solver to use both fluctuations to advance the solution.
Lanyon also scores this property in its
[nonlinear study](https://lanyon.ai/research/nonlinear-benchmarking/).
CK generates two implementations of this Euler update. The
[shared flux](../eu_generated/README.md) computes one numerical flux at
each face. This study implements both signed waves, including in
the public comparison path. The paths in this study use one
[traversal](sweeps.c.inc) and the existing adaptive time integrator.

## How the compiler selects a wave pair

The [search](../../../tools/ew_synthesis.py) derives each fluctuation
from the local Lax–Friedrichs flux. For the conserved jump ΔU and
normal flux jump ΔF, the two results are

* w⁻ = (ΔF − a ΔU) / 2
* w⁺ = (ΔF + a ΔU) / 2

Here a is the larger of the two endpoint speeds. For each interior
cell, the rate uses w⁺ from its left face, the flux change across
its own traces and w⁻ from its right face. The sweep multiplies the
sum by the negative inverse cell width. The exterior waves are zero
at copied boundaries. A one-cell line has zero rate.

The [seven candidates](synthesis.json) include three eligible schedules
with costs 7, 7 and 10 for the scalar wave expression. The tie rule
selects the form that shares both jumps and halves the two results.
The cost counts arithmetic operations in the graph. The compiler
rejects the equivalent shared face representation for this mode.
It also rejects a sign error, a reversed flux jump and an unused wave.
The [C](../../../tools/ew_emit_c.py) and [Lean](../../../tools/ew_emit_lean.py)
emitters use the same graph for both waves, the internal change, the
carry, the scaled rate and accumulation over axes.

## What passed

* [Lean](../../../CourantKernel/GeneratedEulerWaves.lean) checks 12
  real-arithmetic statements including the individual signs and the
  complete local rate identity with the shared form. Copied neighbors
  give zero endpoint slopes. The result covers both axes, interior
  cells, endpoints and singleton lines. It does not prove the global
  time integration, convergence, floating-point safety or compiler.
* [Independent Lean Float](../../../Tests/EulerWavesDeployment.lean)
  matched all 30,160 generated component words and 1,012 sweep words.
  The [replay](verification.json) covers seven grids, signed zero,
  trace corrections and all 14 executed changes to sign, direction,
  term use or public dispatch. Each change caused a detectable error.
* [Complete checks](checks.json) include 21 small solves per path,
  both exact 1D problems on both axes, constant flow, rotation,
  partition agreement and a low-pressure case that triggers a retry.
  Both paths use 7,591 steps with zero retries on the 800 × 800 grid.
  Minimum density was 0.138 and minimum pressure was about 0.029.
  Diagonal symmetry held exactly for both density and pressure. All
  four integrated balance errors were below 9.29 × 10⁻¹⁴.
* On that grid the largest absolute differences between the two paths
  were below 1.081 × 10⁻¹¹ for the conserved fields and 3.406 × 10⁻¹²
  for pressure. Both were within 1.55 × 10⁻¹¹ of the original shared
  CK fields for those quantities. Each threshold was 5 × 10⁻⁸.
  The reference is another numerical solution. No exact answer is
  available here for the full interaction.

We averaged each group of four fine cells before computing pressure.
The table gives the mean absolute change from the coarser solution.
Both methods gave the same entries at the precision shown.

| Grids | Density | Pressure |
|---|---:|---:|
| 100² to 200² | 0.024482 | 0.024147 |
| 200² to 400² | 0.020137 | 0.020925 |
| 400² to 800² | 0.016769 | 0.017431 |

## Local execution times

[Plan](../../../docs/EULER-WAVE-TIMING.md) · [Frozen inputs](m4-max/freeze.json)
· [Process 1](m4-max/run-1.json) · [Process 2](m4-max/run-2.json)
· [Paired results](m4-max/paired.json) · [Assembly review](review.json)

| Process | Pair | First | Generated CK (s) | Adapted C (s) | Ratio |
|---:|---:|---|---:|---:|---:|
| 1 | 1 | CK | 34.077 | 63.280 | 1.8570× |
| 1 | 2 | CK | 36.518 | 65.783 | 1.8014× |
| 1 | 3 | Adapted C | 38.513 | 66.343 | 1.7226× |
| 1 | 4 | Adapted C | 37.012 | 65.406 | 1.7671× |
| 2 | 1 | CK | 38.108 | 66.895 | 1.7554× |
| 2 | 2 | Adapted C | 39.071 | 65.767 | 1.6833× |
| 2 | 3 | CK | 38.437 | 65.935 | 1.7154× |
| 2 | 4 | Adapted C | 40.143 | 65.236 | 1.6251× |

System load averages cover one, five and fifteen minutes.
Process 1 started at 15.25 / 20.08 / 17.48 and ended at 12.59 / 14.81 / 15.78.
Process 2 started at 12.59 / 14.81 / 15.78 and ended at 18.82 / 19.87 / 18.37.

Each ratio divides the adapted public time by CK time using integer
nanoseconds before display rounding. The rule for a consistent win
requires all eight ratios above 1.02. A consistent loss requires all
below 1/1.02. A match requires every pair inside the closed band.
Other outcomes are inconclusive. The results describe this machine
without a population confidence claim.

The two processes used seeds 233113 and 909241. Both orders ran twice
in each. We warmed both paths on the same separate 100² case. Each
timed call used the original input, fresh solver allocations, a reset
output and eight work partitions. Both methods used the same addresses
within each pair. The clock covered all solver work through teardown.
No solver results or plans carried over. We left hardware caches under
system control. Each call reproduced the bytes of its own preflight
field and diagnostics. We kept all pairs, including slow ones.

The [public source](https://github.com/lanyonai/CompressibleEuler/blob/a736aa5f8b17efd225c4692404e2442361d06729/implementations/compressible_euler_2d.c)
provides reconstruction, fluxes, wave speeds and the two fluctuation
functions for each axis. Both builds share the same compiler options,
driver, guard and partition policy. The public calls expand to 16 flux
component differences, 20 evaluations of the face speed and 80 square
root expressions per interior face in the C source. CK reuses the
physical trace data and evaluates four flux component differences.
These counts exclude the original trace preparation. Clang removes
repeated expressions. Each complete compiled sweep has three square
root instruction sites for CK and five for the public path. Static
sites do not measure the number of instructions executed.

This measures local execution including adapter costs. It cannot
isolate the benefit of synthesis or compare with an independently
optimized upstream driver. It does not measure Lanyon’s hosted cost,
generation speed, prompt handling or review scores. The earlier
shared-flux comparison used different components and separate timing
runs. Its ratio cannot measure the cost of the wave requirement.

## Reproduce

Use Clang, Python 3.12 with NumPy and the pinned Lean toolchain from
the project root. The live Float checks and the reviewed binary use
Apple arm64. The replay uses the archived data. Keep the public input
at the path below for the tests.

```sh
set -e
line=benchmarks/lanyon/ew_generated
rev=a736aa5f8b17efd225c4692404e2442361d06729
file=compressible_euler_2d.c
dir=.lake/public-pde/CompressibleEuler/$rev/implementations
mkdir -p "$dir"
pin="$dir/$file"
curl -fsSL "https://raw.githubusercontent.com/lanyonai/CompressibleEuler/$rev/implementations/$file" -o "$pin"
python3 -B tools/ew_synthesis.py --check --pin "$pin"
python3 -B tools/ew_emit_c.py --check
python3 -B tools/ew_emit_lean.py --check --check-mutation
python3 -B "$line/ew_verify.py" --source "$pin" --check-report "$line/verification.json"
PYTHONPATH="$line" python3 -B -m unittest -v test_ew_synthesis test_ew_full
out=$(mktemp -d)
python3 -B "$line/ew_full.py" "$out/small" --source "$pin"
python3 -B "$line/ew_verify.py" --source "$pin" --output "$out/verification.json"
python3 -B -m unittest discover -s "$line" -v
```

For the four-grid calculation, supply the original 800² NumPy file
from the [Euler study](../euler/README.md#reproduce) as REF. The
runner checks the digest and writes new files in a fresh directory.

```sh
python3 -B "$line/ew_full.py" "$out/full" --source "$pin" --reference "$REF"
python3 -B "$line/ew_timing.py" inspect "$out/full"
```

The [timer](ew_timing.py) requires the reviewed library, report
and assembly. A new build can have a different binary digest. Review
the resulting files and register a new comparison before collecting
new timings. The offline tests need no timed execution.
