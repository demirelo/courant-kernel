# Brio–Wu shock tube

CK solves the 1D ideal MHD shock tube on `[0, 1]` to `t = 0.1`. The discontinuity
starts at `x = 0.5`. On each side, the cell averages are the constant initial
states. The left and right densities are `1` and `0.125`, pressures are `1`
and `0.1`, and `By` is `1` and `−1`. The calculation uses `Bx = 0.75`,
`γ = 2`, `μ₀ = 1`, zero initial velocity and `Bz`, and nearest-cell outflow
ghosts. The [public scenario](https://lanyon.ai/research/ideal-mhd/) gives the
1024-cell resolution. The [local protocol](../../../docs/MHD-PRD.md) specifies
the full grid and time schedule.

## Reproduce

Run from the repository root with a C11 compiler, Python 3 and NumPy. The
runner verifies the Git blob digest before compiling. Pass `--source` with a
local copy to reproduce from the pinned C file offline. Pass `--profile`
with a path to write the 1024-cell conserved fields and pressure as CSV.
`--quick` uses a 4096-cell reference for a smoke check.

```sh
python3 benchmarks/lanyon/mhd1/run.py --output benchmarks/lanyon/mhd1/results.json
```

CK reconstructs conservative minmod slopes, flattens a slope if either trace
has nonpositive density or pressure, and updates by differences of local
Lax–Friedrichs interface fluxes. At an interface the speed bound is the maximum
standard `|ux| + cf` of both traces. SSPRK2 starts at target CFL `0.35`, checks
the CFL and positivity of the stage states, retries rejected steps at half the
step size, and clips the last step to the target time. The solver integrates
the boundary flux with the two RK stage weights. It uses no floors or clipping
of the solution.

## CK results

Each column gives mean absolute error against the native 16384-cell solution.
The runner first reaverages the conserved fields on each coarse grid, then
calculates pressure. These errors measure self-convergence against a finite
reference.

| Cells | Density | Pressure | `By` | Accepted steps |
|---:|---:|---:|---:|---:|
| 256 | 0.010864 | 0.011008 | 0.014163 | 277 |
| 512 | 0.006950 | 0.006347 | 0.008730 | 555 |
| 1024 | 0.004067 | 0.003578 | 0.004921 | 1111 |
| 2048 | 0.002242 | 0.001890 | 0.002631 | 2224 |
| 16384 | Reference | Reference | Reference | 17803 |

All five resolutions reached `t = 0.1` with no retries or slope flattening.
The lowest accepted density and pressure were `0.116916` and `0.087180`.
The maximum accepted CFL was `0.350300`. Mass stayed within `1.5e-15` of
`0.5625` and the largest absolute residual after accounting for integrated
boundary flux was `1.3e-15`. `Bx`, `mz` and `Bz` retained their initial values
exactly. The JSON includes native solve times from a single local run.

| Wave marker | 1024 cells | 16384 cells | Detection rule |
|---|---:|---:|---|
| Left fast rarefaction head | 0.31201 | 0.32022 | First density departure above 0.001 from the left state in `[0.26, 0.38]` |
| Left compound transition | 0.46777 | 0.46985 | Steepest `By` fall in `[0.44, 0.54]` |
| Contact | 0.55957 | 0.55981 | Steepest density fall in `[0.54, 0.60]` |
| Right slow shock | 0.64551 | 0.64307 | Steepest pressure fall in `[0.60, 0.70]` |
| Right fast rarefaction head | 0.87451 | 0.86850 | Last density departure above 0.0001 from the right state in `[0.83, 0.93]` |

The fast head positions calculated from the undisturbed left and right
characteristic speeds are `0.32077` and `0.86837`. The threshold positions
include numerical broadening. The compound marker identifies the steep
transition next to the rarefaction. It gives one position for that feature.

An independent NumPy update checked one SSPRK2 step with seven nonzero
boundary flux changes and two slope flattenings. State and boundary errors
were `2.22e-16` and `1.36e-20`. A separate stress test rejected one step after
the independent first-stage pressure fell below zero. CK recovered in two
half steps. A constant state, aliased input and output, and rejection of
nonuniform `Bx`, invalid pressure, invalid density and nonfinite input also
passed. A rejected input left the output intact. [Archived results](results.json)

## Pinned components

The pinned physical flux and both minmod traces passed the 256-pair and
256-stencil probes at tolerance `1e-12 × max(1, |reference|)`. The stencils
had 615 nonzero slopes. CK's largest normalized error for its flux, speed
and both signed fluctuations was `9.76e-16`. Substituting only the pinned
physical flux and minmod traces into the CK driver changed the 1024-cell
conserved fields by at most `2.78e-14`.

The pinned fast wave expression uses the shifted speed `ux − |B|/sqrt(ρ)`
in its magnetic term. Its discriminant also differs from the standard MHD
fast-wave discriminant, which depends on the normal field. The pinned speed
was lower on 199 sampled interfaces and higher on 57. All 256 interface
speeds and both sets of signed fluctuations had errors above tolerance. For
the initial Brio–Wu interface the standard and pinned bounds were
`3.6836658566746006` and `3.5355339059327373`. On the left state alone the
standard and pinned speeds were `1.7922839180029244` and `1.4142135623730956`.
[Pinned speed implementation](https://github.com/lanyonai/IdealMHD/blob/beeff1a31d5b738edb877b08d8a32ce390509cb2/implementations/ideal_mhd_1d.c#L119)

The generated source contains a driver placeholder. The measured discrepancy
is specific to the pinned public source. The archive contains no comparative
timing or hosted solver reproduction.
