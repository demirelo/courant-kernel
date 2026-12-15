# Audit the two remaining Euler directions separately

Freeze the primary vector archive and its exclusions. Use a distinct
companion report and the same judge, precision, controls, gas fixtures
and compiler as VECTOR-LF-PRD, with the 2D Euler model and both x and y.
Use a strict allowlist for the pinned file, revision and blob. Check the
wave_propagation signature and call its original functions under their
own names. Reuse the existing adapter generator through a temporary
dataclass copy of the pin to permit code generation, retaining the
original routine prefix. Assert generated calls use only that prefix
for wave functions and record the original classification in the report.
No source rewriting. Require the pin to pass all predicates. Check
algebra numerically against LF without asserting universal equivalence.
Predict all 80 ordered pairs pass physical flux, speed equality, sum
and conditional split. Expect both eight-cell lines to pass the step,
CFL, positivity and conservation checks. Include independent CK
certificate checks and preserve any raw mismatch. Two fresh compiles
must reproduce identical details. Include tests for wrong pin, wrong
prefix, wrong method identity and missing directions. No timing claims.
Require 40 pairs per axis, including nonzero transverse velocity with
a nonzero transverse flux and jump on both x and y. Check the allowlist,
signature and predicates against the original pin. Require the temporary
copy to differ in exactly one field, classification. Reject a second
field change in a negative test including a change to source bytes.
