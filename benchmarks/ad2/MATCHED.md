# Matched comparison protocol

This follow-up replaces the speed headline from the first experiment.
We selected the comparison after seeing the original results. The unit of
comparison is a method of constructing five coefficients for the same
centered numerical rule. Lanyon supplies functions, not a complete solver.
This test cannot rank two products.

## Conditions fixed before collecting the new data

- Keep the [original problem and error limits](../../docs/AD2-PRD.md).
  Use the same single-threaded binary, validation, memory layout, time
  schedule and native CK update routine. One builder uses the CK formula.
  The other evaluates the pinned Lanyon linear face maps on basis states.
  Both build the coefficients once. Neither path caches outputs.
- Measure **fresh** and **reused** solves separately. Fresh time includes
  construction, one solve and destruction. Before each fresh solve, touch
  512 MiB of unrelated memory. This reduces cache carryover. It cannot
  guarantee a hardware cache flush.
- For reuse, create each plan from scratch and run one complete untimed
  solve with a different tracer order on separate data. Immediately time
  one solve with the regular input. Both paths reuse the coefficients and
  scratch arrays once. Neither path can reuse the previous result.
- Both paths use the same input, face and output buffers and a common timer.
  Exclude Python input preparation, output comparisons and cache conditioning.
  Preallocate and overwrite the destination with NaNs before each trial.
  Check the input bytes and compare every measured output to the reference
  and its paired output. Fail closed on any failed check.
- Use the 50 original vortex translations in shuffled order. Use ten
  consecutive blocks of five pairs. Alternate 3/2 and 2/3 first positions
  per block, shuffled independently for each condition. Balance which
  condition runs first the same way. Seed 822073. Run one full unmeasured
  warm-up for both implementations and conditions. Test shear separately.
- Report both paired medians of Lanyon-derived time divided by CK time,
  all individual measurements, min and max, and descriptive 95% percentile
  intervals from 10,000 resampled blocks of five pairs (seed 714209).
  Report medians by first position. Claim a practically meaningful advantage
  only if the entire interval exceeds 1.05 or falls below 1/1.05 and both
  order strata agree on direction. Treat all other results as inconclusive
  for a material speed advantage. No pooling across conditions.
- Use Apple M4 Max with the original flags. Record hashes, compiler, operating
  system and settings. The OS controls frequency and core placement. This
  repeated workload cannot characterize other grid sizes or flow families.
