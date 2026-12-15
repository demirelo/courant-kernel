# Viscous Burgers flow on a periodic line

CK finished first in all 384 measured pairs. The two methods in
each pair produced **identical output bits**. At 128 cells the
medians were about 78 μs with CK and 106 μs with public functions.
At 256 cells they were about 505 μs and 688 μs.

These are local runs on one Apple M4 Max. We supplied the driver
and initial data. Lanyon's [Burgers study](https://lanyon.ai/research/burgers-equation/)
covers generation and other numerical problems. These times do
not measure that hosted service.

## Four problems, two public implementations

Each entry gives the median public time divided by CK time for 24 pairs.
Parentheses give the 95% bootstrap interval.

| Cells | Background | Public file | Process 1 | Process 2 |
|---:|---:|---|---:|---:|
| 128 | +½ | Isotropic | 1.3616 (1.3607–1.3624) | 1.3622 (1.3614–1.3629) |
| 128 | +½ | Full | 1.3637 (1.3631–1.3643) | 1.3632 (1.3630–1.3643) |
| 128 | −½ | Isotropic | 1.3611 (1.3608–1.3612) | 1.3620 (1.3609–1.3627) |
| 128 | −½ | Full | 1.3631 (1.3629–1.3642) | 1.3633 (1.3629–1.3643) |
| 256 | +½ | Isotropic | 1.3639 (1.3633–1.3642) | 1.3643 (1.3641–1.3648) |
| 256 | +½ | Full | 1.3628 (1.3624–1.3630) | 1.3635 (1.3627–1.3641) |
| 256 | −½ | Isotropic | 1.3637 (1.3634–1.3642) | 1.3645 (1.3640–1.3651) |
| 256 | −½ | Full | 1.3627 (1.3622–1.3630) | 1.3638 (1.3632–1.3642) |

All eight comparisons passed the [decision rule](../../../docs/BURGERS-PLANE-PRD.md#decision-rule).
Both intervals and all four execution-order medians exceeded 1.02
in each case. We retained all observations in
[process 1](m4-max/run-1.json) and [process 2](m4-max/run-2.json).
The [summary](m4-max/paired.json) includes each order median and the
results of 10,000 bootstrap samples stratified by order.

We used the [isotropic file](https://github.com/lanyonai/BurgersEquation/blob/dd9b081228ea598daa1a097726a84246f94c075d/implementations/viscous_burgers_isotropic_1d.c)
and the [full viscosity file](https://github.com/lanyonai/BurgersEquation/blob/dd9b081228ea598daa1a097726a84246f94c075d/implementations/viscous_burgers_full_1d.c).
Both specify the same scalar coefficient in one dimension. Lines 115
and 493 give the flux and centered gradient in each file. We treated
these as two implementations of the same four problems. They supply
no independent evidence about tensor diffusion in higher dimensions.

## What changed

The [symbolic search](../../../tools/synthesize_viscous_line.py)
tests eight candidates per signed fluctuation and sixteen for diffusion.
It matches exact expressions from each pin in the four sign and
maximum regions. Write Δu = R − L and Δf = (R² − L²)/2 at a face,
with reconstructed traces L, R and speed α = max(|L|, |R|).
The [selected pair](synthesis.json) is (Δf ± α Δu)/2.
When both traces vanish, CK gives zero. The public formulas divide
by zero. A separate adapter checks this extension. All timed calls
use the original functions with strictly signed states.

The [generator](../../../tools/generate_viscous_line.py) emits the
spatial code. CK multiplies by the reciprocal cell spacing for
the centered viscous flux. The [assembly](m4-max/stages.s) shows
zero division sites in the CK stage and four scalar and two
vector sites in each public stage. The shared driver computes the
spacing and its reciprocal. All three stages retain six backward
branches and vector arithmetic. None calls another function.
The compiler placed the CK and isotropic stages at offset 8 modulo
64 bytes and the full stage at offset 44. We kept the default
layout. These results apply to that build. No experiment isolates
the speed effect of division alone.

## What the proofs cover

The [analytic reference](../../../CourantKernel/ColeHopf.lean)
solves uₜ + u uₓ = ν uₓₓ. Lean proves the derivative identity,
unit periodicity and the endpoint-log formula for each cell average.
The solution uses a cosine mode in the Cole–Hopf transform with
constant background b. At ν = 1/64 the field and its cell averages
differ from b by at most π/16. Thus M = |b| + 1/4 bounds the initial
cell averages.

The [finite-volume proof](../../../CourantKernel/ViscousLine.lean)
writes each real Euler stage as a convex combination of an inviscid
stage and neighbor averaging. For Δt ≥ 0, Δx > 0 and ν > 0 use

```text
3 M Δt/Δx + 2 ν Δt/Δx² ≤ 1.
```

The real update preserves mass and range and does not increase
periodic total variation. The results extend to repeated SSPRK2
steps and include the limiting case of pure averaging. The proofs
do not certify compiler correctness, binary64 arithmetic or an
asymptotic error rate.

## Accuracy and failure checks

The [validation record](m4-max/validation.json) covers 12 analytic
cases and 22 rational cases. We used 32, 64, 128 and 256 cells,
backgrounds 0 and ±1/2, viscosity 1/64 and target time 1/4. Two
interval calculations at 192 and 256 bits agreed on the rounded
cell averages. Across all five implementations the last refinement
orders for mean absolute error were 1.9593 to 2.0109. The required
order was 1.5. All 150 observed solves reproduced the plain endpoint
bits. We checked 44,985 states including the initial fields.
The suite also includes 28 public probes and 40 rollback checks.

The C solver tests the stability inequality on the exact stored
binary64 inputs using integer arithmetic. The signed cases take
223 and 729 steps on the two timed grids. The latter give a stored
final time of 0.24999999999999997 for both methods. We evaluate the
reference at 1/4. The [tests](test_cfl.py) include cases where one
additional positive term changes a mathematically admissible step
to an inadmissible step but a binary64 sum rounds to one.

## Equal work

The [manifest](m4-max/freeze.json) covers the code, one binary,
the reviewed instructions, and 200 checks of translated inputs.
Each timing process uses 24 shifts per comparison and separate
warm-up shift 25. Twelve pairs start with each method. Every
preflight checks the two Euler stages and the blend against an
independent conservative reference. The smallest signed cell value
in the direction of the background exceeded 0.3866. Minmod therefore
keeps all face traces away from zero.

Both calls use the same addresses. The harness restores the initial
field and fills the output with NaNs before each solve. A common
[C clock](clock.c) measures a fresh solve including validation,
allocation of eight arrays, evolution, output and release. It excludes
input generation and result checks. CK recomputes each solution for
each public comparison. No plans or solutions persist across calls.
The operating system controls processor placement and cache state.
The [counted build](m4-max/counts.json) checks reconstruction, wave
faces, diffusion faces and updates. Its endpoints matched the timed
image bit for bit. The measured image also passed direct stage tests
with all six destination arrays initially filled with NaNs.

## Reproduction

Use the [replay guide](../../../docs/REPLAY.md) to fetch the pins,
regenerate formulas and test the numerical and formal claims. Replay
archived decisions with `python3 tools/test_viscous_line_records.py`.
For a new experiment on the audited host, use a new directory, Python
3.12, NumPy and python-flint. Set `pins` to the pinned Burgers
implementations directory. A changed instruction listing requires
a fresh review.

```sh
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
line=benchmarks/lanyon/viscous_line
folder=.lake/new-viscous-line
python3 -B "$line/timing.py" prepare "$folder" --source-dir "$pins"
python3 -B "$line/timing.py" 1 "$folder"
python3 -B "$line/timing.py" 2 "$folder"
python3 -B "$line/analysis.py" "$folder"
```
