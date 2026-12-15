# Two-dimensional Burgers flow

On the positive mixture, the unguarded Lanyon component path took
1.28 times as long as CK at 64² and 1.32 to 1.35 times as long at 128².
CK finished faster in each of six local comparisons on one Apple M4 Max.
The two paths share one time integrator. They differ in the functions
that evaluate the spatial terms. The [pinned public file](https://github.com/lanyonai/BurgersEquation/blob/dd9b081228ea598daa1a097726a84246f94c075d/implementations/inviscid_burgers_2d.c)
supplies the Lanyon functions. Its main function has no simulation
driver. The results apply to this binary, host and workload.

## Complete solves

Each number is the median of 24 paired time ratios, public time divided
by CK time. Each bracket gives a 95% bootstrap interval for that run.
Both solvers advance to time 0.1. The 64² grid takes 43 steps. The 128²
grid takes 86 steps. Each step uses two Euler stages.

| Input | Grid | Public path | Run 1 | Run 2 |
|---|---:|---|---:|---:|
| Smooth positive mixture | 64² | Guarded | 1.398 [1.337, 1.409] | 1.322 [1.306, 1.389] |
| Smooth positive mixture | 64² | Raw | 1.279 [1.233, 1.304] | 1.276 [1.230, 1.296] |
| Moving square patch | 64² | Guarded | 1.382 [1.330, 1.389] | 1.314 [1.298, 1.391] |
| Smooth positive mixture | 128² | Guarded | 1.441 [1.427, 1.496] | 1.483 [1.445, 1.494] |
| Smooth positive mixture | 128² | Raw | 1.352 [1.316, 1.368] | 1.320 [1.293, 1.375] |
| Moving square patch | 128² | Guarded | 1.450 [1.410, 1.479] | 1.460 [1.441, 1.477] |

Each condition met the [decision rule](../../../docs/BURGERS-PLANE-PRD.md).
Both interval lower bounds and all four order-specific medians had to
exceed 1.02. The [paired results](m4-max/paired.json) include the separate
medians for each order and the median solve times.

### What changed in the kernel

The public functions form two waves with a division by the largest
absolute trace value. They then multiply the waves by signed speeds.
CK cancels the division in real arithmetic and evaluates the signed
fluctuations directly. The [generator](../../../tools/generate_burgers_plane.py)
emits both axes. The compiled CK stage has zero floating-point division
instructions. Both public stages have four. All three stages have
zero calls. All three entry points pass the stage address to the same
[driver](../../../solver/burgers_plane.c). These instruction counts
do not isolate the cost of division from other compiler effects.

The [symbolic check](../../../tools/synthesize_burgers_plane.py) reads
the pinned C expressions for both directions. It treats the wave speed
as an independent nonzero variable and normalizes the products with
exact rational coefficients. Each resulting [expression graph](synthesis.json)
has no reciprocal. The checker compares the expressions to the generated
header and tests the zero-speed branch separately. Its scope is the
selected component expressions and source bindings. It does not prove
that a compiler preserves the algebra or the rounding behavior.

When both traces vanish, the raw public functions produce NaNs. The
[adapter](adapter.c) supplies zero fluctuations in this case. The patch
has a zero exterior, so its comparison uses this guard. On the positive
mixture we also measured the public functions without the guard. The
minimum reconstructed trace across these raw comparison inputs exceeded
0.187. CK retained its advantage without the guard.

### What each measurement includes

The [timer](timing.py) includes the native call, validation of the
initial state, allocation, both stages of every time step, writing
the final field to caller memory and freeing scratch space. Before
each call the harness copies the same initial values into the same
input buffer and fills the same output buffer with NaNs. The timing
excludes these operations and the subsequent checks. No solve receives
previous outputs, a saved plan or pregenerated solution values.

The [frozen manifest](m4-max/freeze.json) records the binary and source
digests. We validated 300 distinct inputs in a separate process before
timing. Each measurement process ran six warm-up pairs and 144 measured
pairs. Per condition, CK ran first 12 times and the public path ran
first 12 times in randomized order. Each timed call used one thread.
All 576 measured solves returned the expected work counts and final
field hashes. The largest stage or completed field difference in the
timing checks was 1.56 × 10⁻¹⁵ or less. The [first](m4-max/run-1.json)
and [second](m4-max/run-2.json) records include all durations. The
[analysis](analysis.py) resamples pairs within each order 10,000 times.
The intervals describe these local measurements. They cannot establish
a ranking on different processors or for a hosted Lanyon workflow.

### Attempt record

We ran one timing campaign on 15 December 2026. We completed validation
before starting the timers. The first measurement process started at
03:04:19 CET. The second ended at 03:04:23 CET. Both completed without
a retry, exclusion or failed pair. This is an operator record. The
archives verify internal consistency. They cannot rule out unrecorded
runs. The frozen SHA-256 digest of the shared library was
`2615d140cb3aeef4079d683e8fdf775551e0ba9215e197d2bc8b75bcdc8ae1c2`.

## What CK verifies

The [Lean model](../../../CourantKernel/BurgersPlane.lean) adds x and y
changes computed from the same input. It proves that each Euler stage is
the mean of two one-dimensional stages with twice the scale. For initial
absolute values at most M, nonnegative step duration and 2 M Δt/Δx ≤ 1/3,
every complete step preserves the initial range. The solver supports
periodic and copied endpoints independently on each axis. Physical mass
changes by the accumulated boundary transfer and stays constant for a
periodic square. Data constant along either axis reduce to a line solve.

The proofs concern exact arithmetic. They provide no general 2D total
variation or entropy convergence result. The native implementation
checks the Courant condition with outward rounding and can reject
some values close to the limit.

The [correctness suite](correctness-m4-max.json) checks 42 numerical
cases and three rational stencil cases. The 95 native solves supplied
5,343 observed frames. Tests include copied endpoints with mass gain
and loss, data depending on just one coordinate, a sign-changing
mixture, and zero and constant states. A separate conservative flux
calculation checks the stages. The rational controls detected a changed
sign, a shifted neighbor and a missing within-cell flux term.

| Smooth case | Mean error at 32² | At 64² | At 128² | Last order |
|---|---:|---:|---:|---:|
| Wave along x + y | 0.006509 | 0.002004 | 0.000527 | 1.926 |
| Stationary wave along x − y | 0.014093 | 0.004134 | 0.001125 | 1.878 |

Both implementations give the displayed errors. The moving wave
uses characteristic speed 2u and quadrature at two resolutions before
shock formation. The stationary wave has an exact time-independent
solution. These are observed rates on the stated grids.

## Reproduce

Run from the repository root with Python 3.11 or newer, NumPy and
Clang. Linux builds use LLD. The source inventory requires network
access on first use.

```sh
set -e
mkdir -p .lake
out=$(mktemp -d .lake/burgers-plane.XXXXXXXX)
suite=benchmarks/lanyon/burgers_plane
python3 benchmarks/lanyon/inventory.py --cache .lake/public-pde --out "$out/inventory.json"
python3 tools/generate_burgers_plane.py --check
pin=.lake/public-pde/BurgersEquation/dd9b081228ea598daa1a097726a84246f94c075d/implementations/inviscid_burgers_2d.c
python3 tools/synthesize_burgers_plane.py --pin "$pin" --output "$out/synthesis.json"
cmp "$suite/synthesis.json" "$out/synthesis.json"
python3 "$suite/verify.py" --output "$out/verification.json"
python3 tools/test_burgers_plane_records.py
python3 "$suite/analysis.py" "$suite/m4-max/run-1.json" "$suite/m4-max/run-2.json" --out "$out/paired.json"
cmp "$suite/m4-max/paired.json" "$out/paired.json"
```

The following separate experiment requires macOS on Apple Silicon for
disassembly and host identification. Each process verifies the frozen
binary before collecting samples. Use an empty campaign directory.
A failed timed check invalidates the campaign.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 "$suite/timing.py" prepare "$out/new"
python3 "$suite/timing.py" 1 "$out/new"
python3 "$suite/timing.py" 2 "$out/new"
python3 "$suite/analysis.py" "$out/new/run-1.json" "$out/new/run-2.json" --out "$out/new/paired.json"
```
