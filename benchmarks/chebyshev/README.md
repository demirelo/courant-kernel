# Chebyshev acceleration for two steady flows

CK used less time than repeated stepping on all 192 paired comparisons
in a first run and again on a second run. The gain applies to both
coefficient builders in this shared driver. The trial measures the effect
of the algorithm on a 128 × 128 problem. It cannot establish a speed
ratio against the hosted Lanyon solver.

| Flow | Rows | Plan | Repeat / polynomial, ms | Paired median ratio | Repeat / polynomial, ms, second run | Second ratio |
|---|---|---|---:|---:|---:|---:|
| Vortex | CK | Fresh | 2.849 / 2.080 | 1.372× | 2.195 / 1.601 | 1.374× |
| Vortex | Adapted | Fresh | 2.861 / 2.092 | 1.370× | 2.200 / 1.614 | 1.377× |
| Vortex | CK | Reused | 2.762 / 1.955 | 1.407× | 2.108 / 1.498 | 1.410× |
| Vortex | Adapted | Reused | 2.745 / 1.962 | 1.409× | 2.122 / 1.507 | 1.415× |
| Shear | CK | Fresh | 2.858 / 2.094 | 1.373× | 2.208 / 1.605 | 1.370× |
| Shear | Adapted | Fresh | 2.866 / 2.098 | 1.362× | 2.214 / 1.617 | 1.367× |
| Shear | CK | Reused | 2.755 / 1.960 | 1.410× | 2.128 / 1.509 | 1.408× |
| Shear | Adapted | Reused | 2.752 / 1.961 | 1.407× | 2.120 / 1.506 | 1.403× |

The two runs used one fixed schedule. Each row contains 24 pairs per run. Ratios use the median of the paired time
ratios. Absolute times moved between trials. All output hashes agreed.
Use ratios within each run. Both runs used an Apple M4 Max, one CPU thread
and the same compiler settings for all methods. Each flow used two modes
at six phases twice. No tracer result, basis, or transform carried over.
Fresh runs included creation and disposal after a 512 MiB sweep. Reused
runs advanced a different tracer first. Both arms included the full solve,
including all native error estimates and any retries. Independent checks
ran outside the timers. See [design](../../docs/CHEBYSHEV-PRD.md),
[first run](results.json) and [replication](replication.json).

## Accuracy

All 384 polynomial solves across the two runs used degree 56 with zero
fallbacks. The largest difference from the corresponding repeated solve
was 0.000268 or less. The largest native estimate was below 0.000279.
The maximum discrepancy from the separate Fourier reference was below
0.004078 across all methods. Relative mass drift was below 8.0e−15.

The separate exact check replays one phase of mode (2,1) per flow and
provider. It verifies each recorded basis defect and a second, independent
integer recurrence. Both checks bound the difference from the exact
discrete solution for the stored weights. Four checks cannot certify every
timed output. The [analysis manifest](evidence.json) pins the analysis
files and diagnostic records after the runs. The runner pins the solver
and timing sources at measurement time.

| Flow | Providers checked | Upper bound from basis defects | Upper bound from direct replay |
|---|---|---:|---:|
| Vortex | Both | 0.000175356 | 0.000157451 |
| Shear | Both | 0.000278826 | 0.000267461 |

## Use your own data

From the repository root, install NumPy, use Python 3.10 or later and
make a C11 compiler available as `cc`. The local solver works offline.

```sh
python3 tools/chebyshev.py --demo --verify --out /tmp/shear.npy
python3 tools/chebyshev.py --input flow.npz --diffusivity .002 --time 1 \
  --degree 56 --tolerance .001 --verify --out result.npy
```

Supply binary64 arrays `initial[N,N,batch]`, `east[N,N]` and `north[N,N]`
in an NPZ file. Indices follow y, x, tracer order. Supply cell averages
and steady face velocities on a periodic unit square. Each cell has width
1/N. The [AD2 operator](../../docs/AD2.md) chooses at least one step,
rounding 4 D T N² / 0.9 up to a whole number, and takes equal steps
through the requested time. The default divergence tolerance is 1e−11.
Negative stencil weights and nonfinite data fail validation.

The solver constructs a different polynomial for each horizon. Its
three-term recurrence requires one more basis vector than the degree to
estimate the discarded term. Rapid basis growth can make this approach
unsuitable. The [native API](../../solver/ck_cheb.h) reports whether each
tracer used the polynomial or ordinary steps. Short and very long horizons
use repetition. The diagnostic is an absolute error estimate.
With `--verify`, the CLI replays every step for every tracer with integer
products and writes the file only if every discrete error bound meets the
tolerance. This costs more than the native solve and scales with the
number of cells, tracers and steps. The check trusts the exported rows
and step count. It gives no continuum error guarantee.

## Reproduce the comparison

```sh
python3 benchmarks/chebyshev/run.py --out /tmp/trial.json
python3 benchmarks/chebyshev/check.py /tmp/trial.json
python3 benchmarks/chebyshev/certify.py --trial /tmp/trial.json \
  --provider ck --shear --out /tmp/ck-shear.npz
python3 tools/verify_chebyshev.py /tmp/ck-shear.npz --tolerance .001
python3 benchmarks/chebyshev/audit.py /path/to/original/records
```

The benchmark downloads a pinned source file. Pass `--source PATH` to
the runner and certificate generator for offline use. The last command
checks the two archived trials against all four original NPZ files.
The verifier checks new records independently. A compiler or library
change can affect the bits of a new run. The [Lean identity](../../CourantKernel/Chebyshev.lean)
covers one step with arbitrary basis residuals. The [walk theorem](../../CourantKernel/Walk.lean) identifies the exact
coefficient recurrence and applies the trajectory bound to every step.
It assumes bounds for the individual residuals. The Python driver, rounded coefficients,
C compiler and floating-point instructions remain outside those proofs.
