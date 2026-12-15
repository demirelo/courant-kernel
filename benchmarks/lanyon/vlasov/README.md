# Fixed electrostatic transport

CK passed the native transport checks in all six phase-space variants and
the 1x1v double-well refinement study. All six pinned Lanyon flux probes
passed. The public C files contain driver placeholders. This comparison
covers the raw flux components and the local CK driver. [Public scenario](https://github.com/lanyonai/ElectrostaticVlasov/blob/f43676e2eb1c39917747ef373b8402aa60867016/README.md) · [Pinned C sources](https://github.com/lanyonai/ElectrostaticVlasov/tree/f43676e2eb1c39917747ef373b8402aa60867016/implementations) · [Local protocol](../../../docs/VLASOV-PRD.md)

## Reproduce

Run from the repository root with a C11 compiler, Python 3 and NumPy. Install
Matplotlib to save the optional phase plot. Use `--source-dir` with a local
copy of the pinned `implementations` directory to run offline. The runner
checks the Git blob digest before compiling each adapter.

```sh
python3 benchmarks/lanyon/vlasov/run.py \
  --output benchmarks/lanyon/vlasov/results.json \
  --phase-plot benchmarks/lanyon/vlasov/well-phase.png
python3 benchmarks/lanyon/vlasov/failure_test.py \
  --output benchmarks/lanyon/vlasov/failure-results.json
```

The native code advances Cartesian cell averages using conservative unsplit
minmod upwind transfers and SSPRK2. Streaming speeds use velocity cell
centers. Accelerations use the fixed electric field at configuration-space
cell centers and a finite charge-to-mass ratio. The CFL sum is at most 0.5,
and both Euler states are checked for finite nonnegative values. The runner
checks the final mass against the initial mass minus integrated outward flux.
Velocity axes have zero inflow. Configuration axes are periodic for the
translation tests and have zero inflow for the well and boundary tests.

## Direction and conservation

All 18 smooth cases used eight cells per axis and unequal axis spacings. Each
variant ran with zero, positive and negative constant acceleration to
`t = 0.125`. The reference integrates the initial profile along the exact
backward characteristics. The initial profile is a product of positive
periodic cosine profiles and compact C² velocity profiles. The reference
integrates the spatial cosine exactly over each cell and uses Gauss–Legendre
quadrature over the translated velocity support. Increasing the velocity
quadrature from 16 to 24 nodes changed the reference by at most `7.00e-17`
in volume-weighted L1.

The table gives CK error as a fraction of the error obtained by keeping the
initial state fixed. Every active axis also beat its stationary control when
checked by its marginal. The largest stationary marginal change was
`8.50e-16` in volume-weighted L1.

| Variant | Free streaming | Positive acceleration | Negative acceleration |
|---|---:|---:|---:|
| 1x1v | 0.143 | 0.317 | 0.316 |
| 1x2v | 0.143 | 0.368 | 0.369 |
| 1x3v | 0.143 | 0.397 | 0.398 |
| 2x2v | 0.190 | 0.360 | 0.361 |
| 2x3v | 0.190 | 0.389 | 0.389 |
| 3x3v | 0.192 | 0.382 | 0.382 |

The isolated packet tests used a seeded electric field that varies in every
spatial dimension. They measured centroids immediately after the first Euler
stage. The largest absolute displacement error was `1.36e-16` and the smallest
expected displacement was `0.04260` cells. Transposing the spatial field
indices broke the centroid gate in each variant with at least two spatial
axes. Swapping the first two field components broke the 3x3v gate. For each
packet, two explicit Euler calls produced finite, nonnegative stage fields.
The RK solve matched the average of the initial field and the second Euler
field exactly. The measured Courant sum was at least `0.5(1 − 1e−12)` and
at most `0.5`. Outflow tests exercised both ends of the position and velocity
intervals. The largest absolute mass-balance residual across the runs was
`2.78e-17`.

## Double well

The 1x1v setup uses `U(x) = (x² − 1)²/4` on `[-2, 2]²`, `q/m = 1` and
`t = 0.5`. The C² bump is centered at `(−1, 0.25)` with radii `0.36` in
position and `0.46` in velocity. Its support has an energy upper bound below
`0.44`. The numerical Hamiltonian integral weights the computed cell averages
by exact cell averages of `H = v²/2 + U(x)`.

| Cells per axis | Volume-weighted L1 error | Relative energy drift |
|---:|---:|---:|
| 32 | 0.0300650 | 15.0587% |
| 64 | 0.0100892 | 4.6829% |
| 128 | 0.0037278 | 1.2684% |
| 256 | 0.0011185 | 0.3241% |

The final observed order was `1.737`. Refining the reference from 48 to 96
backward RK4 steps and from four to eight Gauss nodes per axis changed the
256-cell reference by `6.03e-10` in volume-weighted L1. Charge and field
reversal together preserved the CK result exactly on all four grids. The
phase plot shows the occupied part of the local simulation domain. [Phase plot](well-phase.png)

## Pinned flux components

Each adapter probed every axis on 128 seeded asymmetric states and checked
the field component count. The maximum normalized flux error was
`3.13e-16`, and all electric-field fluxes were exactly zero. The probe
detected a swapped axis and a flipped acceleration. An extra newline in the
2x3v C file triggered a Git blob mismatch before compilation. The other
five pinned probes passed. The failure test also injected one Euler failure
and one full-solve failure. The runner wrote both status codes to JSON and
completed the independent cases with unchanged results. The archive includes
per-axis errors, per-case statuses, source digests and numerical results. [Raw results](results.json) · [Failure replay](failure-results.json)
