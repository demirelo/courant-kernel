# Compare generated Euler on the complete quadrant

Use the original 800 by 800 four-quadrant Riemann experiment with
final time 0.8, gamma 1.4, 8 work partitions and copied boundaries.
Use the existing public C component adapter. Keep the pressure guard,
wave speed schedule, both RK stages, rejection policy, validation,
partitioning, allocations and copying identical. Each solve lasts
roughly half a minute on the host. Preregister a fixed 8 pairs,
four in each of two processes, 2 AB and 2 BA per process, shuffled
with fixed distinct seeds. The 24-pair short-kernel rule does not
apply to these long runs. Report all individual times, order medians,
paired ratios and load before and after. No optional stopping,
deletion, replacement or rerun on a timing failure.

Before timing require both component test suites and direct Float rate
replay. Use one strict Clang C11 -O3 -flto -fno-fast-math
-ffp-contract=off library linking one generated solve and the original
public C adapter, shared compile flags, separately named functions
and checks of compiler options, assembly, runtime identity and
negative dispatch control. Require two fresh untimed complete solves
(one per path) with equal policy counters and final fields and pressure
within the original 5e−8. Require generated output bit equality with
the original archived 800² CK run including its pinned .npy digest.
Check positive states, symmetry and all four boundary balances. Freeze
the input, output and diagnostic hashes per method with sources, assembly
and library before timing. Preserve any failed campaign.

Warm both paths at 100² separately on a different grid before timing.
Use identical pre-touched input and output addresses for each pair,
poison output and report before each solve. Clock only a complete fresh
solve including preparation, allocations, validation and teardown in C
using CLOCK_MONOTONIC_RAW. Pass a runtime pointer. No plans, results
or solver arrays may carry over. Require every timed call to reproduce
all input, field and diagnostic bytes. No hardware cache flushing,
thread affinity or background load filtering. Specify partitions
as requested, without claiming physical core count.

The ratio is adapted public C time divided by generated CK time.
Call a consistent win only if all eight ratios exceed 1.02. A
consistent loss requires every ratio below 1/1.02. A match requires
all eight inside the band. Otherwise report inconclusive. Report
the observed range and medians without a population confidence claim.
No hosted or prompt-generation comparison.
Any failed byte check, lost pair or interrupted process voids the
campaign. A new campaign requires a new reviewed preregistration.
This comparison cannot isolate the incremental benefit of synthesis.
It compares generated CK with adapted public components in the CK
driver. It provides no measurement of upstream solver performance.
Use schedule seeds 811620 and 403207. Use the original 0.05 warm-up
end time on 100². Count 8 work partitions on both paths.
