# Replay the four public wave problems in one command

Make the four existing local wave comparisons independently auditable
from a single entry point. Use generated pulse advection, generated
Maxwell, explicit-wave Burgers and explicit-wave Euler. Use the local
adapted public results as the primary comparisons. Mark the Maxwell
projection and its method difference, Burgers zero-speed handling,
Euler outflow choices and grid limitations. Do not use the shared-flux
results to meet the wave requirement.

Use the existing archived validation routines wherever possible.
Run each family in an isolated subprocess from the repository root.
Require the expected named configurations and records, all paired
raw timing records, exact counts, both run orders, positive times,
the original numerical gates and decision rule for each family.
Recompute the archived statistics from each family's raw times.
For Euler check its overall median, range and both order medians.
For other studies check the per-process statistics and their original
decision rules. Read numerical gates from archived evidence without
performing any new solves. Require the archived sources
and generated code used by the comparisons to match. Never benchmark
or select a new winner. Fail on missing evidence, changed records,
unsuccessful child process or unknown adapter type. Test actual file
mutations in a temporary copy. No time pooling or ranking by a single
speed score.

Produce JSON and a readable table with direct evidence paths, one row
per public condition, comparator, measured ratios, sample counts,
method assumptions, numerical checks and proof scope. List prompt
generation, budget and cost, hosted solver execution, human or model
judging and unobserved tasks as unavailable. Keep the numerical
archive check distinct from a live Lean build and a native solve.
Provide a command and CI step for each supported check. Make no
claim that this reproduces the hosted service or all possible PDEs.

Require a pinned inventory for each family's expected sources and evidence files, reject missing or altered rows including deleted conditions and changed baselines. Preserve original decisions including inconclusive results. Report the distinction between hardware-specific archival checks and portable tests. Keep separate public comparisons for all four families. Include independent negative tests for changed measurements, missing cases, failed audit and wrong adapter.

## Command

Run `python3 -B tools/check_wave_benchmarks.py --output PATH` with NumPy
and a new directory PATH. Write schema version 1 to PATH/results.json
and the table to PATH/README.md. Return 0 only after all four checks
and both writes succeed, 2 for usage errors and 1 for any failed check
or output error. Keep incomplete output out of the requested location.
Include Euler's assembly, preflight and recorded load averages, and
show the observed timing drift in the Euler row. Name the trust
boundary of the local file inventory. It detects changes against
the checked-in records and cannot authenticate a different checkout.

Require exact equality with the archived statistics. Treat an existing
output path as a usage error with exit code 2.
