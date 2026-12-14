# Synthesis of a periodic 2D advection–diffusion plan

## Product and proof boundary

Generate a solver for the centered AD2 rule on a periodic unit square.
Support arbitrary finite binary64 fields in [y,x,tracer] order. Validate
faces, time step and weights with the native AD2 plan constructor. Return
all final cell averages. No clipping, reduced grid, changed time step,
initial-condition recognition or answer caching.

Enumerate two algorithms. Repeat the five-point update K times or compile a
frequency multiplier for every spatial mode. For a row (c,e,w,n,s), the
symbol is c + e exp(iθx) + w exp(−iθx) + n exp(iθy) + s exp(−iθy).
Generate the Kth power of each symbol by squaring. Apply the forward
transform with a negative phase and normalize the positive-phase inverse.
Implement in-repo single-thread C11 binary64 radix-2 transforms. Limit
extra storage to 64 N² + 128 N + 4096 bytes with checked arithmetic. The plan fixes
the faces, grid, batch, D, T, and K. Store multipliers for reuse across
different inputs only.

Eligibility requires exactly constant faces and weights, N a power of two
at least 8. Prefer the transform when K > 8 log₂ N + 4 + 2 bit_length(K)/B,
B the tracer count. This heuristic estimates work. It gives no optimality
guarantee. Otherwise keep the original AD2 execution. Forced power rejects
ineligible inputs. AUTO falls back on unavailable storage or unsafe spectral
arithmetic. Reject nonfinite inputs. Expose selected and executed algorithm,
eligibility, reason, threshold, steps, diagnostics and numerical limits with
a reusable C plan and Python CLI accepting NPZ.

Lean must prove full finite Fourier inversion over complex additive
characters, the rational AD2 cast into a spatially uniform complex stencil,
diagonalization, the exponentiation identity, equality to K centered steps
for every rational field, and mass conservation. State the exact theorem
and numerical assumptions separately. No proof of C, the FFT implementation,
roundoff or continuum accuracy. Test both signs and axes, negative and zero
symbols, impulses, random signed data, Nyquist, constants, nearly uniform
faces, invalid data, plan reuse, in-place calls, and a third asymmetric
admissible test builder unrelated to either coefficient formula. Compare
with NumPy FFT and native repetition. For arbitrary test inputs scale
comparison and range tolerances by the initial maximum absolute value.
Exact zero inputs must stay zero. Report any small negative excursions.

## Matched experiment

Use the same pinned Lanyon components, validation, [conditioning rules](../benchmarks/ad2/MATCHED.md)
and compiler flags as before. Build once with one CPU thread. For both
the CK formula and the Lanyon-derived row time both repeated and AUTO
execution. Use forced repeat versus AUTO. Call the active builder on
all N² cells and derive the symbol solely from its stored five coefficients.
The only provider difference is coefficient construction.
Report algorithm gains within each provider. Report provider ratios
separately for identical algorithms. Do not interpret either as beating
a service. Check upstream dependence by perturbing a temporary test file.

For each case time all four arms under both conditions. Fresh timing includes
all setup, checks, allocation, execution and disposal. Write 512 MiB of
unrelated memory before each fresh call. Reuse times one solve after a
separate complete untimed solve on reordered tracer data with the same plan.
Record warm-up duration, setup time, chosen and actual path. Use the same
input, output and layout for all arms. Verify input digests. Timing excludes
common input generation, compilation, cache conditioning and comparisons.

Use the previous 256 × 256 grid, D = 0.002, T = 1, K = 583, 32 tracers.
Take every velocity in the table below times four phase offsets
0, π/16, π/8, 3π/16 added to the original 0, π/4, π/2, 3π/4 phases per mode.
The analytic comparator integrates the exact translated, damped complex
plane wave over each cell. Before timing, these are absolute differences
between the K-step and analytic complex amplification factors for each mode.
The physical amplitude scales these by at most one half.

| vx | vy | (1,0) | (2,0) | (3,0) | (3,2) | (3,-2) | (4,1) | (5,0) | (6,0) |
|---|---|---|---|---|---|---|---|---|---|
| 0 | 0 | 0.000001 | 0.000016 | 0.000055 | 0.000186 | 0.000186 | 0.000138 | 0.000120 | 0.000104 |
| 0.125 | 0 | 0.000488 | 0.001537 | 0.002319 | 0.001688 | 0.001688 | 0.002161 | 0.001794 | 0.001074 |
| 0 | -0.125 | 0.000001 | 0.000016 | 0.000055 | 0.000957 | 0.000957 | 0.000452 | 0.000120 | 0.000104 |
| 0.125 | -0.0625 | 0.000488 | 0.001537 | 0.002319 | 0.000667 | 0.003068 | 0.001599 | 0.001794 | 0.001074 |
| -0.15625 | 0.09375 | 0.000764 | 0.002407 | 0.003643 | 0.000842 | 0.005291 | 0.002400 | 0.002844 | 0.001712 |
| 0.09375 | 0.140625 | 0.000274 | 0.000861 | 0.001292 | 0.003935 | 0.000369 | 0.002416 | 0.000985 | 0.000584 |

Seed 412657. Randomize 24 cases across six serial processes of four.
Use all 24 permutations of the four arms in each condition, balancing
positions per process and predecessors overall. Independently shuffle
orders per condition. Balance condition order by process. Each process
warms each arm and condition once. Report paired median ratios, ranges,
order effects and descriptive 95% intervals from 10,000 resamples of six
whole process blocks (seed 714209). No pooling or speed gate. Record raw
measurements, compiler, flags and source hashes. Check in CI.

Require maximum absolute analytic error ≤0.01, pairwise gap ≤1e-10,
relative mass drift ≤1e-11 per tracer, and values within [−1e-11,1+1e-11]
for these smooth cases. Require actual power execution in timed AUTO.
Check the original vortex and shear separately for repeated fallback.
Withhold timings on any failed gate.
