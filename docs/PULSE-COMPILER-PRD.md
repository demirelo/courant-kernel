# Generate a pulse solver and its verification from one specification

## Purpose

Start with the [published square
pulse](https://lanyon.ai/research/linear-benchmarking/). Use the same
physical case as the [local line
study](../benchmarks/lanyon/wave1/README.md). The user should get runnable
C, a Lean model, checked theorems and field data from one command. This
single-scheme generator supports scalar linear advection on a periodic
unit line. It takes structured input. Do not claim natural language
understanding, hosted generation speed or panel scores.

## Inputs and generated files

Provide a short problem specification with exact rational parameters and a
second specification that also states the method and boundaries. Resolve
both to the same typed graph. Publish the defaults. Reject unknown fields,
duplicated keys, inconsistent options, out-of-domain data and unsupported
equations before generation. Validate finite stored binary64 parameters,
dimensions and allocation bounds. Use N ≥ 3, positive time, a finite
constant velocity and 0 < target CFL < 1. Keep the step count positive,
including at zero speed. Use a runtime plan for all paths. Forbid
specializing the kernel to the fixture, sign, speed or grid. Include the
binary64 plan expressions as graph nodes and compare against the
independent wave1 plan. Use round-to-nearest, no fast math, no contraction
and no excess precision. Use Lean Float primitives with the same operation
order. Build any generated backend C with the same strict options.

Match wave1. Round input rationals to binary64 once. Compute dx = 1/N,
steps = max(1, ceil(((abs(a)/dx)*T)/target)), dt = T/steps, scale = dt/dx,
c = abs(a)*scale and predictor = 1−c, in that order. If c > 1, require
steps < 2⁵³ before incrementing once and recompute from dt. Require
finite, positive spacing, step and scale, integer counts N and steps ≤ 2⁵³
and c ≤ 1. Check abs(a) dt ≤ dx and abs(a) scale ≤ 1 with exact fractions
of stored numbers. Reject unrepresentable or out-of-range plans. The real
model takes a, dt and dx as parameters. It does not model the rounded
computation of a plan.

Generate a typed, acyclic expression graph for the periodic
reconstruction, predicted traces, signed fluctuations, within-cell flux
and final cell update. Represent the offsets and wrap convention
explicitly. Share this graph across the C, Lean real and Lean Float
emitters. Preserve arithmetic order and branches, including minmod ties.
Permit a fixed, reviewed loop and allocation driver. Bind each emitted
operation to its source node. Do not insert precomputed outputs, a special
pulse path or an exact-shift shortcut. Write a manifest with source,
specification, generated code, toolchain, flags, graph and evidence
digests. Verify by regeneration and fresh builds. Never execute an
unverified supplied binary.

## Verification

Prove in Lean that the generated real update equals the independent
[LimitedWave.advance](../CourantKernel/LimitedWave.lean) for every state
and signed velocity. State mass conservation and nonincrease of periodic
total variation on the emitted definition for repeated steps under the
real CFL condition. Require the standard CK axiom audit and warning-fatal
Lean checks. Reject proof holes, added axioms, native_decide, unused
kernels and trivial demo parameters. Separate the real theorems from
binary64 tests. No theorem here certifies a compiler.

Run the generated C on the actual fields. Compare every step bitwise with
the generated Lean Float replay and the independently written wave1 solver
under strict arithmetic. Check stored plan values and initial field bits
too. Check an independent conservative update and periodic wrap. Require
maximum field difference ≤ 10⁻¹¹, range excess and mean drift from the
initial state ≤ 10⁻¹² and per-step variation growth ≤ 3 × 10⁻¹³.

Include a fixed mutation suite that changes a sign, an offset, a seam, a
slope, the predictor, the within-cell term, the live dispatch, a generated
proof, a stored bit and a manifest field. Require wrong sign, offset,
slope, predictor and within-cell graph mutations to fail the independent
Lean identity or conservative oracle, even if both emitters agree. Require
a seam error to fail trace replay, dead dispatch to fail the linked-code
inspection, broken proofs to fail Lean, a flipped field bit to fail
independent replay and a changed manifest to fail digest checks.

## Cases and timing

For the deployment case use N = 64, speed 1, T = 2, target CFL 9/10 and
height one on [1/4,1/2). Require 143 steps. Include speed −1, a
seam-crossing pulse, zero velocity, constant and nonsymmetric fields,
limiter ties, N = 3, 5 and 17, and cell averages of a sine for speed
±0.73, T = 0.37 and target 0.9. Use the exact average of sin(2π(x−at)) on
cell i, namely sinc(π/N) sin(2π((i+1/2)/N−at)), with sinc(x) = sin(x)/x.
Require decreasing mean absolute sine errors and a final order ≥ 1.5 on N
= 32, 64, 128 and 256.

For both specification forms, run the deployment case in three isolated
output directories. Check identical normalized graphs, sources and field
bits. Record generation, compilation, proof checking, execution and
verification costs separately. Record the reused compiler and mathlib
dependencies. Call these six reproducibility runs.

Measure only after all correctness checks pass. Use four decisions here in
place of the six in the planar study. For each velocity ±1, compare
generated CK with existing wave1 and separately with CK-adapted public
components. Use the [existing
adapter](../benchmarks/lanyon/wave1/lanyon_wave.c) with the unchanged
[public
file](https://github.com/lanyonai/AdvectionDiffusion/blob/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations/linear_advection_1d.c).
Verify the Git blob against the repository inventory. Include adapter
costs. Require identical driver, layout, validation, allocation and work.
Use the same wave1 plan function for all timed paths after verifying its
bits against the graph. Audit plan and update dispatch, inlining and loop
work in the frozen library. If two kernels share an address or have
identical machine instructions, report code identity, record whether the
linker merged the symbols and publish descriptive timings only. Compare
branch targets by relative offset and preserve all other operands. Do not
infer a speed difference between identical paths.

Use the [decision rule](BURGERS-PLANE-PRD.md#decision-rule) and [failure
policy](BURGERS-PLANE-PRD.md#failure-policy-and-scope) including the
frozen binary, two balanced processes, 24 pairs per condition per process,
full retention and a campaign stop on error. Use baseline time divided by
generated time. Each member of a pair is one batch of 512 fresh solves of
the 64-cell pulse. Use one C clock with CLOCK_MONOTONIC_RAW around the
batch. If any batch takes less than 0.5 ms, stop the campaign, retain the
data and withhold all timing verdicts. For variant j from 0 to 23 start
successive solves at periodic shifts (j+k) modulo 64 for k = 0 to 511. Use
variant 25 for warm-up. The 24 batches have distinct orderings. Every
shift occurs eight times in each batch. Precheck all 64 shifts and keep
all outputs. Before timing require a maximum field difference ≤ 10⁻¹¹
between the CK-adapted public components and generated CK on every test
case and every shift. Check each timed field bit for bit against its own
method's untimed result. Use the same pre-touched inputs and NaN-filled
output pages before each batch. Prevent loop elimination with one opaque
call per solve. Require the initial digest, all statuses, step counts and
all 512 output fields to agree with untimed checks. Never reuse plans or
solutions. Publish losses and inconclusive results. Make no inference
about hosted speed.
