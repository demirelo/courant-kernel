# Signed linear transport on a periodic cube

We solved the transport equation uₜ + a·∇u = 0 on a unit cube
with constant velocity. Both methods used the same unsplit SSPRK2
driver and a minmod slope in each direction. We changed the functions
that reconstruct the field and compute fluxes at the cell faces.
Our comparison uses the [pinned public C components](https://github.com/lanyonai/AdvectionDiffusion/blob/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations/linear_advection_3d.c).
It measures local solves. The hosted generation and grading tasks
remain outside this comparison.

## Results

CK finished first in all 384 measured pairs. In each pair the final
fields matched bit for bit. The methods took about 164 and 188 ms
respectively for a 64³ solve.

Forward uses (1, −1/2, 1/4). Reverse changes all three signs.
The table gives paired median ratios of public time to CK time.
Parentheses give the 95% intervals. Larger than one favors CK.

| Field | Grid | Velocity | Process 1 | Process 2 | Decision |
|---|---:|---|---:|---:|---|
| Mixture | 32³ | Forward | 1.230 (1.217–1.234) | 1.243 (1.240–1.247) | CK faster |
| Mixture | 32³ | Reverse | 1.231 (1.222–1.239) | 1.243 (1.240–1.245) | CK faster |
| Patch | 32³ | Forward | 1.233 (1.230–1.241) | 1.242 (1.239–1.245) | CK faster |
| Patch | 32³ | Reverse | 1.218 (1.214–1.235) | 1.242 (1.239–1.244) | CK faster |
| Mixture | 64³ | Forward | 1.142 (1.139–1.147) | 1.144 (1.139–1.148) | CK faster |
| Mixture | 64³ | Reverse | 1.141 (1.137–1.150) | 1.142 (1.138–1.144) | CK faster |
| Patch | 64³ | Forward | 1.147 (1.137–1.153) | 1.144 (1.143–1.147) | CK faster |
| Patch | 64³ | Reverse | 1.143 (1.140–1.146) | 1.142 (1.135–1.146) | CK faster |

**Four comparisons withheld.** For (1, 0, −1/2) the original public
functions divide by zero on the second axis. The guarded version sets
both fluctuations to zero on a stationary axis. Apple Clang replaced
the corresponding face loop with bulk zero fills. The
[plan](../../../docs/ADVECTION-CUBE-PRD.md) requires equal traversal.
We kept all accuracy records and withheld timing for both fields on
both grids. No timing includes a guard or a compiler workaround.

## How CK obtained the update

At a face, let L and R be the reconstructed states and v the normal
velocity. The [search](../../../tools/synthesize_advection_cube.py)
tests candidate coefficients for the jump R − L. It compares exact
Laurent polynomials for v positive and negative. The
[record](synthesis.json) gives the terms for each axis. The resulting
left and right fluctuations are min(v,0)(R−L) and max(v,0)(R−L).
Their continuous extension gives zero at v = 0. The
[generator](../../../tools/generate_transport_cube.py) also reproduces
the previous Burgers cube code byte for byte.

[Lean](../../../CourantKernel/AdvectionCube.lean) expresses the real
Euler stage as a convex combination of one-dimensional updates
weighted by absolute speed. It proves mass conservation, identity
for zero velocity and preservation of the initial range for a Courant
sum at most 1/3. This covers repeated SSPRK2 steps. The theorem
does not verify C compilation, rounding or continuous PDE error.

## Accuracy

We advanced N steps to time 1/8 on 16³, 32³ and 64³ grids.
We compared cell averages with the exact translation of a smooth
mixture and a cube patch. The ten velocities include both signs
on each coordinate axis and an all-zero control. The lowest orders
from 32³ to 64³ were 1.501 for the mixture and 0.547 for the patch.
The limits were 1.3 and 0.35. The stationary solution stayed unchanged.

The [validation record](m4-max/validation.json) contains 60 translation
cases and 12 rational cases on grids with 1, 2, 3 and 5 cells on each
edge. All 164 observed solves matched their plain endpoints bit for bit.
The largest discrepancy against the independent flux calculation was
5.56 × 10⁻¹⁶ or less. The 120 public probes include signed zero,
subnormal and small nonzero speeds. The tests also check failure
without changing the caller's output.

## Timing rules

The [frozen manifest](m4-max/freeze.json) identifies the M4 Max,
binary, build options, validation and 300 translated cases including
warm-ups and exclusions. The two methods agreed numerically on all
300 final fields. Each timed output had to match its own prior hash.
All methods use one thread. Both calls in each pair use the same
input and output addresses. Before each call the harness restores
the initial field and fills the output with NaNs. Timing includes
allocation, integration, output and release of the workspace.
It excludes preparation of the input and checking of the output.
No solution or plan persists across calls. The operating system
controls CPU placement and caches.

The [disassembly](m4-max/sweeps.s) includes the solve wrappers,
shared driver, stages and sweeps. CK has no floating-point division
in its sweeps. The public x, y and z sweeps each have two scalar
division sites and respectively one, two and two vector division
sites. These are static counts. Both paths retain vector arithmetic.
Both have 9, 17 and 14 backward branches by axis. These counts
alone cannot prove equal work. We also checked 36 direct calls
to the actual sweeps with poisoned scratch fields and matched the
outputs of the [counter build](m4-max/counts.json) against the
unmodified binary. The counters measure each of three loops per
direction, with 2N⁴ iterations per loop over a solve.

[Process 1](m4-max/run-1.json) and [process 2](m4-max/run-2.json)
each ran a separate warm-up for every comparison. Each measured
24 periodic shifts per comparison, 12 in each execution order.
We took the median of the public time divided by CK time in each
pair. Each 95% interval uses 10,000 bootstrap resamples stratified
by order. A win requires both intervals and all four order medians
above 1.02, or below 1/1.02 for a public win. A match requires
all six to lie inside that band. Other results are inconclusive.
The [decisions](m4-max/paired.json) apply separately to each case.

## Replay

Use the [replay guide](../../../docs/REPLAY.md) to obtain the pinned
files, regenerate the expressions and repeat the numerical checks.
Run `python3 tools/test_advection_cube_records.py` to check the
archived measurements without compiling C. Use Python 3.12 for
the original random schedules.

For a new local campaign on the audited host, set `pin` to the
pinned public C source and choose an unused directory. The machine
check requires the exact reviewed instructions. A different listing
requires a new review before timing.

```sh
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
cube=benchmarks/lanyon/advection_cube
folder=.lake/new-advection-cube
python3 -B "$cube/timing.py" prepare "$folder" --source "$pin"
python3 -B "$cube/timing.py" 1 "$folder"
python3 -B "$cube/timing.py" 2 "$folder"
python3 -B "$cube/analysis.py" "$folder"
```
