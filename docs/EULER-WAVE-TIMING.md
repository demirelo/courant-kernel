# Time complete explicit wave solves on the four-region grid

Apply the [numerical requirements](EULER-WAVE-SYNTHESIS.md) before timing.
Reuse the [R38 timing protocol](EULER-GENERATED-TIMING.md) with the
following changes.

* Both paths now consume left and right waves plus an internal change
  at every reconstructed cell. The public adapter calls the pinned
  left and right fluctuation functions directly. It uses the same
  generated sweep and original adaptive driver. Time both without
  modifying the arithmetic of either path for the comparison.
* The two explicit schedules have different binary64 arithmetic.
  Require each path to match its own complete preflight, including the
  corresponding 800² refinement field and diagnostics. Require both
  to match the archived R38 conserved field and pressure to 5e−8 in
  maximum absolute error. This replaces the R38 bit-equality gate
  between different solvers. Require the same bound between them.
  Preserve all other R38 field and policy checks.
* Use independent process schedule seeds 233113 and 909241. Each
  process runs two pairs in each order. Retain every pair. For each
  pair divide the elapsed time with the adapted public code by the
  elapsed time with the generated CK code. Use unrounded nanoseconds. A consistent win requires
  all eight ratios above 1.02. A consistent loss requires all below
  1/1.02. A match requires all in the closed interval. Otherwise
  report inconclusive. Report every time and ratio, order medians,
  seeds, load averages, preflight checks and failures. No optional
  stopping, filtering, replacement or rerun. Void the campaign if
  any check fails, including on interruption. Archive any failure.
* Inspect the assembly of the linked library before measuring.
  Bind both addresses, sweeps and the clock call. Check that the
  rate uses the two signed contributions, the trace flux change and
  the carried wave. Include the work done by the separate upstream
  routines. State the additional source calls and distinguish them
  from execution after LTO. This comparison includes adapter costs.
  Do not infer an improvement over the previous shared-flux solver,
  a result for the hosted service or a general benefit of synthesis.
