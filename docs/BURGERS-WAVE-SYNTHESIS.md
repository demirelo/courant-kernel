# Generate a Burgers update with explicit fluctuations

[Lanyon’s detailed specification](https://lanyon.ai/research/linear-benchmarking/)
asks for explicit directional fluctuations. Honor this constraint in
a separate generation mode. Preserve the original shared-face study
and its eight decisions.

## Compiler

Expose a constrained choice of direct or optimized output. Use the
same typed reconstruction, direct_face and direct_update expressions
that the Burgers search costed. Emit C that computes both fluctuations,
the physical flux difference within a cell, and the resulting update.
Use periodic wrap or copied endpoints. At an open edge set the two
waves across the cut to zero. Generate from the selected graph.
The bit order constraint admits only the existing direct candidate. Reject factorizations or expansions that change this order.
Use a separate manifest. Record hashes of both schedules and the C and Lean files. Keep the
accepted optimizer and all frozen hashes intact. Add independent
regeneration and wrong-schedule tests.

## Proof

Prove a scalar algebra theorem with arbitrary physical flux values,
state jumps and speeds. Show that the sum of the incoming right-going
wave on the west face, incoming left-going wave on the east face and
internal flux difference equals the difference of the corresponding
shared face fluxes. Include an open-cut specialization with physical
boundary flux and zero exterior waves. Require equal interior and ghost
traces and fluxes at an open face. Prove this for copied endpoints.
Emit the net boundary flux, prove equality of SSPRK2 steps and
stage-weighted transfer, then transfer repeated mass balance. The scalar identity applies
component by component even when speed depends on all field components.
Check the actual generated Lean terms against BurgersLine for both
boundary choices. Prove the repeated evolution coincides with the
shared-face implementation over reals. Include a nonconstant
positive-scale check, a failing graph mutation, and signature and
axiom audits. Leave general Euler stability outside this result.

## Tests and timing

Use independent Lean Float replay for the new arithmetic order,
including zero signs, transfer and final fields for all 16 canonical
cases and adversarial cases. Execute sign, neighbor, volume, seam,
limiter, cut and driver mutations. Compare the generated and native
wave paths in bits. Require bit equality including signed zeros for
the two stage fields, final field and integrated boundary mass.
Enforce the existing 1e−10 gate for the other two paths. Require the original analytic gates. Use the
[Burgers comparison rules](BURGERS-SYNTHESIS-PRD.md) in a new frozen
campaign, identical 128-solve blocks and twelve decisions.
Compare to handwritten CK as a null control, the shared-face
operator to measure the cost of the constraint, and adapted public C
for the local speed comparison. Use all four cases for each baseline.
Use a distinct schedule seed and insert the three baselines into the
same randomized protocol. Preserve the same
negative controls and all warmed and measured observations. Report
code identity where applicable. Record null timing differences as diagnostic only. Disable floating-point
contraction and fast math in every path. No cross-campaign timing ratios.
Do not infer full prompt fidelity, hosted performance or generation cost.
