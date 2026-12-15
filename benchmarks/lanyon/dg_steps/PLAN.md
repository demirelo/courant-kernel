# Complete-solve Burgers DG experiment

Use the frozen [specification](../../../docs/DG-STEPS-PRD.md). Build from the
archived original DG and synthesized volume sources. Verify the existing source
hashes and the two public Git blob and SHA-256 identities at build time.

## Drivers and numerical gates

Copy the original driver into a temporary build directory. The control copy
must be byte-identical to the original. Build the smaller-target copy after
replacing just `cfl_limit` with `0.095` in the unique initial trial step
expression. Check the reverse replacement and record the diff and both
hashes. Leave stage checks and all retries at the original limits. Expose the
two methods through one dispatcher. Use the original native operations, the
original guarded public adapter functions, or the synthesized volume with
native traces and flux.

Build a separate untimed copy with the same two counters in each rule. Count
entry into the trial step and each actual residual evaluation, including
partially completed rejected steps. Compare the counted and uncounted outputs
and statistics before using the counters. Keep the original source and the
timed drivers free of this added instrumentation.

Reuse the original independent stencil, constant, convergence, conservation,
entropy, shock, and limiter checks through the existing Python verifier.
Evaluate all 26 original configurations with each provider and rule. Preserve
all failures, including error regressions and unequal workloads. Verify the
matching-provider 5% L1 gate and compare total attempted steps and residual
evaluations on the unlimited sine suite for each degree and provider. Before
comparing providers, require successful status, exact requested time, the
specified final modal agreement, and equal counts of accepted steps, retries,
residuals, limiter slope changes, and rescalings. The original verifier's
provider comparison is also retained as part of the frozen numerical check.
Record descriptive times for ineligible comparisons. For a step-rule
comparison, require both rules to pass accuracy. Work may differ by design.

## Timing and decisions

Measure the 128-cell degree-two pre-shock and post-shock sine and both limited
pulse configurations. Use one Mach-clock interval per complete call through
the single dispatcher, including allocation, solve work and final copy.
Calibrate before timing, record the minimum positive interval below 100 ns
and the empty-call distribution, and retain raw ticks. Validate each complete
output after the clock stops against that provider and rule's untouched
validation result.

Give all six candidates the same input and output pointers within each
problem. Touch their cache lines in the same order and fill outputs with
nonfinite values before each call. Use the same distinct warm-up input for all
six candidates. Each call starts with a fresh allocation inside the original
solver. A measured call receives only the initial cell averages and higher
modes, configuration, and empty output buffer.

Use the six Williams sequences from cyclic shifts of `0,1,5,2,4,3`.
Verify that every candidate occurs once at each position and every ordered
pair occurs once as immediate neighbors over the six sequences. Repeat each
sequence twice and seed the order with 47729 or 83239 in separate processes.
Link all six candidates in one image per process. Reverse object link order
and problem order in the second process. Require unanimity across 24 paired
results, with each absolute time difference greater than both two raw timer
ticks and 2% of the larger time. Compare providers under the same rule and
rules within the same provider. This experiment measures complete local solves
under the documented driver choices.
