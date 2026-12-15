# Scalar wave checks at zero speed

Every one of the 72 scalar directions returned nonfinite fluctuations at
zero speed. The compiled functions accepted the states and parameters
and returned the expected physical fluxes and speeds. The failure arose
in the wave calculation. The separate guarded adapter returned the two
expected zeros in each such test.

These results concern the pinned C functions in the
[component index](../COVERAGE.md). They give no failure rate for
applications. A simulation driver can handle the singularity before
calling the component. The public hosted workflow remains untested.

## What the audit measured

The [inventory](results.json) covers all 72 pinned files. Of these,
65 provide standard Lax–Friedrichs functions on 134 axes. Six files
expose scalar functions under DG-specific names on eight axes.
Their normalized wave, speed and fluctuation bodies match the scalar
counterparts. The remaining 2D Euler file supplies a separate wave
propagation interface. All 71 eligible adapters compiled. The numerical
tests in this study cover only the 42 Burgers and advection files.
Of those, 36 standard LF files account for 64 directions. Six files
with DG-specific names account for the remaining eight directions.

| Scalar interface | Files | Axes | Raw passes | Raw NaNs | Guarded passes |
|---|---:|---:|---:|---:|---:|
| Burgers | 21 | 36 | 1,296 | 108 | 1,404 |
| Linear advection | 21 | 36 | 2,808 | 1,404 | 4,212 |

For each axis we tested 39 ordered pairs, including signed zeros,
equal values, opposite signs, reversals and seeded inputs. The advection
study used three normal velocities, 5/16, −7/16 and zero. It included
unequal states at zero velocity. The [source check](formula.py)
verifies both divisions and the speed and clipping expressions in each
pinned body. It checks a restricted C spelling on these specific files.

For a jump Δu, flux jump Δf and speed α, the two waves contain
(Δu ± Δf/α)/2. At zero speed the public expressions evaluate 0/0.
For Burgers the speed is max(|L|, |R|), so zero speed requires two
zero traces. For advection the speed is |a|, so a stationary velocity
can give zero speed on arbitrary traces. In these scalar cases the
division-free fluctuations (Δf ± α Δu)/2 both vanish when α is zero.
The [adapter](native_lf.py) checks the predicates and the physical flux
before applying the separate guard. It retains the original flux and
speed bits and leaves every nonzero-speed split unchanged.

The [reference](scalar.py) evaluates exact fractions. The sum of the
two fluctuations must equal Δf. A second test compares each fluctuation
with the split implied by the speeds returned by the public function.
A third checks the speeds against the independent formula. The test
rejects the substitution of a minimum for a maximum even if the first
two checks agree. Every nonzero-speed pair passed all three checks.
Every zero-speed pair passed the speed test and failed the raw sum
and split tests. Equal-state outputs must be exactly zero. The remaining
error limit is 10⁻¹² times one plus the absolute reference value.

## A single periodic step

The [line test](step.py) advances eight cells with Δt/Δx = 1/8.
It uses the pinned fluctuations at all eight interfaces, including
the last-to-first face. A separate rational calculation uses one
conservative flux per face. Burgers uses a local Lax–Friedrichs flux.
Advection uses the upwind flux in the signed direction.

| Family | Raw passes | Raw failures | Guarded passes |
|---|---:|---:|---:|
| Burgers | 36 | 36 | 72 |
| Linear advection | 72 | 36 | 108 |

The raw functions gave the exact rational field and mass in 108 of
180 steps. The guard gave the exact result in all 180 steps, including
those same 108 steps. The 72 remaining raw steps failed. In the Burgers failure case the zero pair
crosses the periodic boundary. In the advection failure case all eight
faces have zero speed. In those 36 guarded advection steps the
adapter supplies both zero fluctuations at all eight faces. The [full records](samples.json.gz) preserve
each failure, predicate status, parameter set and observed face value.
The study covers the convective terms only. It excludes diffusion,
viscosity, modal evolution, reconstruction, timing and vector-system
numerical claims.

## Reproduce

Use Python 3.11 or newer and Clang. The inventory downloads the
[pinned files](../upstream.json) on first use. Run from the project root.

```sh
set -e
mkdir -p .lake
out=$(mktemp -d .lake/lf.XXXXXXXX)
export CK_PDE_CACHE=.lake/public-pde
python3 benchmarks/lanyon/inventory.py --cache "$CK_PDE_CACHE" --out "$out/inventory.json"
python3 -B benchmarks/lanyon/lf_audit/run.py --cache "$CK_PDE_CACHE" --out "$out/report"
python3 -B -m unittest discover -s benchmarks/lanyon/lf_audit -v
python3 benchmarks/lanyon/coverage.py
```

A successful audit reproduces the raw failures and rejects a change
in the declared outcomes. Two builds on the M4 Max produced identical
summaries and compressed sample files. The [test plan](../../../docs/LF-AUDIT-PRD.md)
defines the checks and their limits.
