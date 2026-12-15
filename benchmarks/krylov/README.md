# A variable-flow trial

Use ordinary repetition for these two workloads. Mean-centered Arnoldi
improved mass conservation over the first prototype. It cost more time
than the original method in every comparison below.

| Flow | Plan | CK repetition / Arnoldi, ms | Adapted repetition / Arnoldi, ms |
|---|---|---:|---:|
| Vortex | Fresh | 2.185 / 7.113 | 2.176 / 6.986 |
| Vortex | Reused | 2.081 / 6.823 | 2.087 / 6.956 |
| Shear | Fresh | 2.159 / 2.971 | 2.168 / 3.001 |
| Shear | Reused | 2.064 / 2.870 | 2.073 / 2.884 |

Each time is the median of 12 runs on an Apple M4 Max. A single binary
uses either the CK coefficient builder or the [adapted public
components](../ad2/README.md) in the same two algorithms. This measures
local algorithm cost. Lanyon did not publish this Arnoldi solver or
these trials. [Frozen design](../../docs/KRYLOV-PRD.md) ·
[All cases and source hashes](results.json)

Each case uses one tracer on a 128 × 128 grid over 146 steps. The trial
covers all 24 method orders per cache condition across both flows. Each
flow gets a subset of 12. A fresh run sweeps 512 MiB before plan creation
and includes disposal. A reused run first solves a different input. Both
methods produce the full output and check their inputs. Neither reuses
solutions. The measured solver includes estimation and fallback. Reference
generation, logging and independent verification run outside both timers.

All 96 reduced solves used Arnoldi. The maximum absolute difference from
repetition was 0.000187. The largest discrepancy from a refined Fourier
reference was 0.004078 or less. No native estimate fell below the measured
difference. The maximum relative mass drift fell from 2.42e-5 in the
[uncentered trial](uncentered.json) at b4c1d7d to 8.0e-15 or less.
The current checker adds a post-trial mass regression limit of 1e-11.
It checks the centered trial only.

## Verification scope

The [C implementation](../../solver/ck_krylov.h) constructs a new basis
for each tracer, projects the stored operator, advances the small system
and restores the input mean. It retries individual tracers with ordinary
steps when a numerical check fails. The runtime estimate is a diagnostic.

[Lean](../../CourantKernel/Residual.lean) proves an exact error bound for
nonnegative rational rows with bounded sums. It propagates a budget by
multiplying by the largest row sum and adding the largest step defect.
The independent Python verifier uses exact integers for products and
rounds the replay state down and its error budget up. It adds the final
difference from the supplied output. The verifier checks an output
against the supplied stored rows, initial field and step count. The caller
must establish that these describe the intended problem. This check does
not establish the origin of a record, native arithmetic correctness or
continuum accuracy.

Run from the repository root with Python 3.10+, NumPy and a C11 compiler.
Use a new file for each record. The runner and the demonstration accept
`--source PATH` for an offline copy of the pinned C source.

```sh
python3 benchmarks/krylov/check.py
python3 benchmarks/krylov/run.py --out /tmp/ck-trial.json
python3 benchmarks/krylov/check.py /tmp/ck-trial.json
python3 benchmarks/krylov/certify.py --provider ck --out /tmp/ck.npz
python3 benchmarks/krylov/certify.py --provider lanyon --out /tmp/adapted.npz
python3 tools/verify_krylov.py /tmp/ck.npz --tolerance .001
python3 tools/verify_krylov.py /tmp/adapted.npz --tolerance .001
```

The two independent vortex examples gave upper bounds below 0.000072.
The demonstration rejects a changed output and requires exact agreement
with repetition on a rough input after forced fallback at degree one.
