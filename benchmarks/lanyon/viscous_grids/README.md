# Viscous Burgers flow on periodic squares and cubes

CK finished faster in all 384 measured pairs on one Apple M4 Max.
Both methods returned identical output bits in every pair. On 64³
cells the median solve took **202–204 ms for CK** and **239–240 ms
with the public components**. These runs used strictly positive
or strictly negative diagonal waves and scalar viscosity.

Each entry gives the median of 24 paired ratios of public time
to CK time. Parentheses give the 95% bootstrap interval.

| Grid | Background | Steps | Process 1 | Process 2 |
|---|---:|---:|---:|---:|
| 64² | +½ | 38 | 1.2222 (1.2141–1.2544) | 1.2563 (1.2431–1.2786) |
| 64² | −½ | 38 | 1.2469 (1.2251–1.2593) | 1.2657 (1.2486–1.2714) |
| 128² | +½ | 112 | 1.2054 (1.1925–1.2108) | 1.1948 (1.1926–1.1976) |
| 128² | −½ | 112 | 1.2051 (1.1950–1.2127) | 1.1984 (1.1914–1.2054) |
| 32³ | +½ | 22 | 1.2297 (1.2239–1.2353) | 1.2298 (1.2288–1.2360) |
| 32³ | −½ | 22 | 1.2216 (1.2173–1.2312) | 1.2294 (1.2240–1.2352) |
| 64³ | +½ | 57 | 1.1796 (1.1701–1.1867) | 1.1780 (1.1754–1.1802) |
| 64³ | −½ | 57 | 1.1879 (1.1778–1.1932) | 1.1720 (1.1680–1.1815) |

All eight comparisons cleared the 2% margin in both processes and
both execution orders. The harness retained all 768 measured solves.
The system selected the CPU core and controlled the hardware caches.
The results apply to this build and host.

Across 63 analytic cases, the last refinement orders ranged from
1.814 to 1.986. On the finest signed diagonal grids, the mean absolute
errors against the continuous reference were 2.81 × 10⁻⁵ in 2D and
1.34 × 10⁻⁴ in 3D. The maximum stage difference from an independent
calculation of the same discrete method was 4.45 × 10⁻¹⁶ or less.

The [first process](m4-max/run-1.json) and [second process](m4-max/run-2.json)
record every pair. The [paired estimates](m4-max/paired.json) use 10,000
bootstrap resamples per condition and process, stratified by order.
We ran both solvers through 69,100 observed fields across 200 shifted
comparisons before timing. The smallest signed cell magnitude exceeded
0.3866. The first untimed manifest became stale when the synthesis
report added assumptions and source hashes. We rebuilt it and repeated
all checks before collecting any timings.

## Problem and scope

On the unit square or cube, CK solves the scalar equation

```text
uₜ + ∑ᵢ ∂ᵢ(u²/2) = ν ∑ᵢ ∂ᵢ²u.
```

The [plan](../../../docs/VISCOUS-GRIDS-PRD.md) fixes the time step,
data and decision rule. The two public sources provide the
[2D](https://github.com/lanyonai/BurgersEquation/blob/dd9b081228ea598daa1a097726a84246f94c075d/implementations/viscous_burgers_isotropic_2d.c)
and [3D](https://github.com/lanyonai/BurgersEquation/blob/dd9b081228ea598daa1a097726a84246f94c075d/implementations/viscous_burgers_isotropic_3d.c)
components. Both receive the same periodic mesh and integration
driver as CK. The comparison covers local solves. Lanyon's hosted
tests also grade generation, proofs and other tasks.

## Formulas and proofs

The [search](../../../tools/synthesize_viscous_grids.py) checks
the original formulas in all five directions. It tests the signs of
the speed bounds, the two maximum branches, the normal difference and
all transverse coefficients. The [result](synthesis.json) selects
(Δf ± α Δu)/2 with α = max(|L|, |R|) and ν (uᵢ₊₁ − uᵢ)/Δx.
Here L and R are limited face traces. Diffusion uses cell values.
At a zero pair the CK fluctuations vanish. The original components
divide by zero. A separate guarded adapter handles this case in
accuracy tests. All timed public calls use the original functions.

The [generator](../../../tools/generate_viscous_grids.py) emits
one traversal for both methods. Each direction uses the same
input field. Each Euler stage adds all directional flux differences.
[Lean](../../../CourantKernel/ViscousGrids.lean) proves equivalence
to the average of d one-dimensional steps of length d Δt. Mass
telescopes on the periodic grid. The real update preserves the
initial range through repeated SSPRK2 steps for ν > 0, Δx > 0,
Δt ≥ 0, |u₀| ≤ M and

```text
d (3 M Δt/Δx + 2 ν Δt/Δx²) ≤ 1.
```

The C driver checks this inequality on the exact stored inputs.
[Boundary tests](test_cfl.py) compare its integer arithmetic with
unbounded fractions. The real proof excludes rounding, compiler
behavior and any general error rate. It gives no multidimensional
variation bound.

## Independent checks

The [reference fields](fixtures.py) use the [Cole–Hopf
solution](../../../CourantKernel/ColeHopf.lean) U on a line. Lean
checks the PDE for U(t,xᵢ) and U(d t,∑ᵢ xᵢ). We used ν = 1/64,
T = 1/16 and backgrounds 0 and ±1/2. The axial cell averages use
logarithms at cell endpoints. The diagonal averages use 64 harmonics
with one sinc factor per dimension. The omitted tail is less than
10⁻³⁰. Arb interval calculations also check three cells against
independent quadrature. This numerical bound is separate from the
Lean proof.

The [validation record](m4-max/validation.json) covers 63 analytic
cases and 36 small-grid cases. It includes 21,069 observed fields,
249 component probes and 30 rejection checks. We checked both Euler
stages and each blend against a [conservative reference](reference.py).
The raw components passed all 63 analytic cases. On 15 small-grid
cases, a zero-speed face produced NaNs. The driver rejected the
result and preserved the caller's output. The small grids include
a localized patch and nonsymmetric signed values. Each of 35 changes
to a direction, periodic seam, slope, sign or viscosity formula
produced a detectable difference.

## Equal work and cache conditions

The [manifest](m4-max/freeze.json) binds 200 signed inputs to
the checks and the measured image. Each signed input uses a
translation of the diagonal field. The signed cell values stayed
in [1/4, 3/4] after multiplication by the background sign. In
binary64 the values are multiples of 2⁻⁵⁴. Adjacent differences
have magnitude at most 1/2 and are exact. The minmod half slope
is exact. Monotone rounding keeps both traces inside the cell
range. These tests therefore exclude a zero wave speed.

Both methods traverse every cell. Each process uses a separate
warm-up and 24 pairs per condition, with each method first 12 times.
The harness restores identical input bytes and fills the same
output buffer with NaNs before each call. One [C timer](clock.c)
includes input checks, allocation of eight arrays, all steps,
output and release. It excludes fixture generation and verification.
No solution or plan persists between calls. The system controls
CPU placement, hardware caches and allocator reuse.

The [counted build](m4-max/counts.json) verifies every direction
separately. Each stage visits every cell for reconstruction,
fluctuations, diffusion and update. The measured build uses no
counters. The [adapter](adapter_gradient.inc) supplies the full
periodic stencil with unwrapped coordinates. The [diagnostic
build](m4-max/normal.s) removes transverse reads from solver calls.
All instructions in the [measured paths](m4-max/stages.s) match
the diagnostic listing, including operands and addresses. Only
two untimed probe functions differ. All five pairs of sweeps have
the same number of non-stack load and store sites. Stack traffic
can differ. CK has no division sites in those sweeps. The public
x sweep has six and the other public sweeps have eight each. These
are static counts. They do not isolate the effect on elapsed time.

## Reproduction

Use the [replay guide](../../../docs/REPLAY.md) to recreate the
proof, synthesis and accuracy checks. Use Python 3.12 with NumPy
and python-flint. For a new run, set `pins` to the pinned Burgers
implementations directory. Use a new output directory. A changed
instruction listing requires a new audit.

```sh
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
grid=benchmarks/lanyon/viscous_grids
folder=.lake/new-viscous-grids
python3 -B "$grid/timing.py" prepare "$folder" --source-dir "$pins"
python3 -B "$grid/timing.py" 1 "$folder"
python3 -B "$grid/timing.py" 2 "$folder"
python3 -B "$grid/analysis.py" "$folder"
```
