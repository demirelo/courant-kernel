# Compare generated Maxwell updates on a periodic square

After the [synthesis requirements](MAXWELL-SYNTHESIS-PRD.md) pass,
measure the generated x and y operators in the original CK driver.
Use the original Maxwell fixture function for the diagonal TM wave
with wave numbers (2, 2), amplitude one, phase zero on a 100 by 100
grid. Separately measure the existing 64 by 64 mixed fixture. Use
T = 0.137, target CFL 0.4, 69 and 44 steps respectively. Store and
check all six field components. Require the original accuracy checks.
Use the two existing matched comparators independently for each grid.

* Compare to handwritten CK. Require identical complete fields in bits.
* Compare to the existing CK adapter for public C with characteristic
  reconstruction and projected traces. Include all adapter work. Use
  the original pinned file and verify SHA-256 and Git blob. Require
  finite fields within 10⁻¹¹ of generated CK in maximum absolute norm.
  Also retain the stricter original Maxwell threshold below 3 × 10⁻¹³.
  The unprojected public LF method has different longitudinal dynamics.
  Keep its accuracy results separate.

## Plans, work and verification

Build all paths into a single library with strict Clang C11, O3,
LTO, no fast math and no contraction. Check the actual frontend options,
loaded pointers, linked allocation, call sites, stencil loops and
arithmetic. Require each operator to have stencil loops with backward
branches, vector arithmetic, no calls and no external exits other than
return. Use one runtime Euler function pointer with the same plan
constructor, validation, traversal, buffers, RK stages, output copy and
destructor. Each path copies the same plan data and Euler pointer
inside the clock before destruction. Audit every returned pointer and plan against the binary
and configuration. One clock brackets the complete fresh solve
including allocation and destruction. No plans, results or partial
computations may pass between solves. Count 2 × steps invocations per
untimed path. Require a driver that substitutes another Euler operator
to fail the dispatch audit even when the fields match.

Use the shift j along x, from j = 0 to 23 for measured pairs. Move
all components together. Use j = 25 for warm-up. Require all 25
inputs distinct per grid. Precheck all shifts, retain an unshifted
input and output per method and grid, and require every result to
equal the corresponding rotation in bits. Check the full input, output,
plan and pointer for each measured solve. Prepare the same pre-touched
input and NaN output memory at the same addresses for both members.
Allow OS management of caches and scheduling. Record load before and
after without filtering.

## Decisions

Freeze sources, proof and accuracy records, binary and disassembly
before either process. Follow the [paired decision
rule](BURGERS-PLANE-PRD.md#decision-rule) and [failure
policy](BURGERS-PLANE-PRD.md#failure-policy-and-scope). Use four
decisions, 24 pairs per condition and process, twelve in each order.
Use two processes, balanced randomized order, separate warm-up per
condition, one CLOCK_MONOTONIC_RAW call pair per solve, and a 0.5 ms
minimum duration. Stop on any short or invalid measurement. Keep all
observations. Use 10,000 paired resamples stratified by order.
The numerator is the baseline and the denominator is generated CK.
Report code identity and descriptive timings alone if a pair of
operators shares an address or matches in normalized machine code.
Report losses and inconclusive decisions. The comparison covers
local operators on this host. Make no hosted or generation claim.
