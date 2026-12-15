# Three-dimensional Burgers flow

CK finished faster in all six local comparisons on one Apple M4 Max. On the positive
mixture the original public functions took 1.16 to 1.25 times as long
as CK across both grids and processes. These ratios describe this local
component substitution. Hosted generation and grading remain unmeasured.

The [public source](https://github.com/lanyonai/BurgersEquation/blob/dd9b081228ea598daa1a097726a84246f94c075d/implementations/inviscid_burgers_3d.c)
supplies numerical functions. The [shared driver](../../../solver/burgers_cube.c)
runs on the periodic unit cube. Each direction has scalar flux u²/2.
The solver uses minmod reconstruction, local Lax–Friedrichs fluctuations
and two unsplit Euler stages with the SSPRK2 blend. The step scale
Δt/Δx is approximately 0.1. All timing cases advance to t = 0.1.

## Complete solves

Each cell below gives the median of 24 paired ratios of public time
to CK time. Brackets give a 95% bootstrap interval. A ratio above
one favors CK. We apply the [decision rule](../../../docs/BURGERS-CUBE-PRD.md)
separately to all six conditions.

| Input | Grid | Public functions | Process 1 | Process 2 | Decision |
|---|---:|---|---:|---:|---|
| Positive mixture | 32³ | guarded | 1.380 [1.375, 1.383] | 1.374 [1.370, 1.376] | CK faster |
| Positive mixture | 32³ | raw | 1.252 [1.248, 1.255] | 1.253 [1.244, 1.255] | CK faster |
| Cube patch | 32³ | guarded | 1.352 [1.348, 1.360] | 1.352 [1.347, 1.358] | CK faster |
| Positive mixture | 64³ | guarded | 1.252 [1.250, 1.254] | 1.249 [1.247, 1.252] | CK faster |
| Positive mixture | 64³ | raw | 1.164 [1.161, 1.167] | 1.163 [1.161, 1.164] | CK faster |
| Cube patch | 64³ | guarded | 1.244 [1.242, 1.246] | 1.240 [1.237, 1.246] | CK faster |

The [freeze record](m4-max/freeze.json) binds one binary, its sources,
the pin, the compiler flags and the untimed output hashes. The recorded
Apple M4 Max binary had no calls in the three spatial stages. The
generated stage contained no floating-point divisions. The raw and
guarded stages each contained six division instructions.

- Both methods use the same time integrator, traversal and allocation
  policy. Each measured call validates its input, allocates seven
  fields, advances 32 or 64 full steps, checks and writes the entire
  output, and frees the allocation. Both paths run on one thread.
- Each pair uses the same input bytes and the same caller addresses.
  Before each call, the harness copies the input and fills the output
  with NaNs. It checks both digests against the untimed calculations
  after the timer stops. No path retains a plan or a computed solution.
- The harness translates each field by (j,3j,5j) cells for j from 0
  through 23. Shift 25 supplies separate warm-up data. The two processes
  use the same fields and different randomized orders. The positive
  field also supplies both raw and guarded comparisons. Each process
  has 12 pairs in each order per condition. We did not reserve a core
  or flush the hardware caches. Load averages appear in both records.
- We retained [process 1](m4-max/run-1.json) and
  [process 2](m4-max/run-2.json). The [analysis](m4-max/paired.json)
  uses 10,000 bootstrap samples stratified by order. Some conditions share bootstrap random streams. We do not pool their results. A CK win requires
  both lower limits and all four order medians above 1.02. A public
  win uses the reciprocal rule. A match requires all intervals and
  order medians within the band. All other outcomes are inconclusive.

## Why the zero case matters

The [generator](../../../tools/generate_burgers_cube.py) evaluates
the signed fluctuations directly. The pinned functions first divide
by max(|L|,|R|). With two zero traces, each axis returned NaNs for
every tested signed-zero pair. A complete raw zero-field solve failed
without writing output. The [guarded adapter](adapter.c) returns zero
for just that pair. The patch requires this guard. The smooth positive
mixture permits an unmodified public comparison. Its trace lower
bound stayed above 0.126 in every timing fixture.

## Accuracy and proof

The [checks](m4-max/validation.json) cover 28 numerical cases and
four rational cases. Across 68 native solves they observed 9,674
fields, including both Euler stages and each completed step. No
observed field exceeded its initial range. The largest mean drift
was 2.22 × 10⁻¹⁶. The largest difference between CK and a separate
conservative evaluation was 1.56 × 10⁻¹⁵ or less. Each axis agreed
with the line solver within 8.89 × 10⁻¹⁶. All 150 untimed comparisons
agreed within 8.89 × 10⁻¹⁶. After reversing each translation, the
maximum absolute change from the corresponding unshifted output was zero.

| Wave | Mean error at 16³ | 32³ | 64³ | Orders |
|---|---:|---:|---:|---:|
| Traveling, t = 0.025 | 0.018368 | 0.006894 | 0.001965 | 1.414, 1.811 |
| Stationary, t = 0.1 | 0.088656 | 0.051532 | 0.018300 | 0.783, 1.494 |

For the traveling wave the [reference](reference.py) solves the
characteristic equation before shock formation. Doubling the tensor
quadrature order from 8 to 16 changed cell means by less than
3.01 × 10⁻¹⁵. The stationary wave depends on x+y−2z. Its directional
derivatives sum to zero. Both waves passed the final order limit of 1.3.

The [Lean theorems](../../../CourantKernel/BurgersCube.lean) show that
one real Euler stage averages three directional line stages at triple
scale. The real update preserves periodic mass. It preserves the range
for |u| ≤ M initially and 0 ≤ Δt/Δx with 3 M Δt/Δx ≤ 1/3 on each step.
The guarded fluctuation identity includes the zero pair. The proofs
give no rounding bound for C and no guarantee that a compiler preserves
the formulas.

## Checks added after timing

Before timing, CK used independent conservative flux differences to
check the generated path. The guarded and raw paths used the generated
output for comparison. After timing, the [supplement](supplement.py)
checked each applicable provider directly against the independent
calculation. It used the same binary. We kept every original duration.

The [supplemental report](m4-max/supplement.json) confirms that the
ordinary entry points, the instrumented versions and the frozen archive
agree bit for bit on all 68 outputs. The guarded stages differed from
the independent reference by at most 1.56 × 10⁻¹⁵. A zero pair on each
axis in isolation caused the raw solve to fail and leave output intact.
The guarded solve passed. The 48 nonzero probes at 10⁻³⁰⁰ and at the
smallest positive binary64 value gave identical fluctuation bits
with and without the guard. Tests also reject an incorrect x neighbor,
an incorrect slope and synthetic timing records with missing stages.

## Reproduce

Run from the repository root with Clang and Python 3.12 with NumPy.
The inventory populates the local cache. The tests recompute the
archived decisions. Use macOS on Apple Silicon for a new timed trial.
Use a new directory and keep both processes in sequence.

```sh
cube=benchmarks/lanyon/burgers_cube
python3 benchmarks/lanyon/inventory.py --cache .lake/public-pde --out .lake/cube-inventory.json
python3 tools/generate_burgers_cube.py --check
python3 -B -m unittest discover -s "$cube" -v
python3 tools/test_burgers_cube_records.py
python3 -B "$cube/verify.py" --output .lake/cube-check.json
```

```sh
set -e
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
out=.lake/cube-campaign
python3 -B "$cube/timing.py" prepare "$out"
python3 -B "$cube/timing.py" 1 "$out"
python3 -B "$cube/timing.py" 2 "$out"
python3 -B "$cube/supplement.py" --library "$out/burgers-cube.dylib" --output "$out/supplement.json"
python3 -B "$cube/analysis.py" "$out"
```
