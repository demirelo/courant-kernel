# Complete three-dimensional advection–diffusion timing

Measure 16 cases on Apple M4 Max. Use the isotropic and full tensors on
32³ and 64³ with 1, 4, 16 and 64 equal SSPRK3 steps. Each pair receives
identical binary64 coefficients, step size, grid, step count and input
buffer. Fix all case definitions before measurement. The first tested
transform win in each tensor and grid group is the first tested step
count that passes the paired decision rule.

Time forced CK direct stepping, forced CK FFT and public-derived direct
stepping through one shared driver and one native library per process. The
public-derived path probes the public face functions at the start of each
solve to obtain the row. It then uses the same optimized repeated loop as
CK direct. Archive the executed method, probes and actual algorithm-specific
counts. Use the raw public face assembly for separate correctness evidence.
Compare CK FFT with CK direct to test the CK algorithm improvement, CK
direct with public-derived direct to compare setup using the same repeated
loop, and CK FFT with public-derived direct to compare both complete local
routes. The CK direct comparison defines the reported CK crossover.

Compile all measured code with the same Clang release and C11 optimization
flags in the PRD. Reuse the Mach clock wrapper, input and output pre-touch,
order balance and paired decision code from the frozen Burgers benchmark.
Archive the relative source order, exact flags and compiler release.
Reverse object and problem order in the second process. Spawn two
nonoverlapping processes seeded 31159 and 74177. Run 12 blocks for each
case and process, with each of the six orders used twice.

Before measurement, validate each route on all 16 cases. Bind each
initial field and output to an independent accuracy record, or verify the
full field against an independently defined exact discrete reference and
archive the resulting metrics and hashes. Require complete finite solves,
unchanged inputs, configured steps and algorithm-specific operation counts.
Require each maximum absolute final discrepancy to be at most
1e-9 max(1, norm-infinity of the input) and mean drift at most 1e-11 for the
order-one cases. Verify the same outputs with the reversed link order.
Run a distinct warm-up field of the same shape through each method. Record
the warm-up outputs and work. Check the clock's raw adjacent-read and
empty-call histograms and require a tick and minimum positive adjacent
interval below 100 ns. Take the measured interval around one native solve
call, including its allocations, setup, computation, final writes and
cleanup. Clear the shared output buffer and touch the same buffers before
each call. Compute hashes and other validation after the clock stops.

Commit a freeze before measurement. Bind the PRD, timing harness, native
sources, reused clock and order code, compiler, flags, case definitions
and correctness evidence. Review the preflight archives with both seeds.
Retain each attempt in a new archive. Replay checks for structural
integrity, source eligibility, work, output digests, calibration,
chronology and exact seeded orders. A direction requires all 24 matched
differences to clear both two ticks and 2% of the larger elapsed time.
Report losses and inconclusives. Keep timing decisions local to the exact
complete solves measured here.
