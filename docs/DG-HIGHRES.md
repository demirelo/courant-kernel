# Burgers volume timing replication

The [original protocol](DG-SYNTHESIS-PRD.md) produced two complete timing records with times in increments of 1,000 ns. Some cache-resident calls took only a few increments. Keep those records and the original verdicts.

Repeat every degree and condition twice with seeds 93247 and 172817. Use the same build, full workloads, order balancing, cache treatment, validation and decision rules with a single timer substitution. Measure elapsed raw ticks with mach_absolute_time and the machine timebase. Record the smallest positive interval from repeated adjacent timer reads, the fraction of zero deltas and the overhead distribution. Do not subtract overhead. Retain all sets and report a timer failure.

For a combined directional claim require all 48 pairs in that degree and condition, including every original pair, to have the same direction. Treat a difference no larger than two timer ticks as a tie. Use 1,000 ns for the original records. For the new pair of runs use each run's smallest positive measured interval rounded up to whole nanoseconds, at least one hardware tick. Count a tie or conflicting direction as inconclusive. This is a measurement resolution check. It does not establish an uncertainty interval for host scheduling.

Report volume kernel times only. Do not extrapolate to a complete solver or to solver generation.

Require a minimum positive timer interval below 100 ns for a valid replication. Record the timer name and timebase. The host reports no shared cache capacity. A 512 MiB sweep exceeding twice that capacity remains an assumption. Label the condition by sweep size.
