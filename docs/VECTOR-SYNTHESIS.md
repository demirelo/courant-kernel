# Generate and check vector LF fluctuations

Use the same 70 directions and inputs as VECTOR-LF-PRD. Preserve
raw and zero-guarded data. Add an independent CK lane on every input.
Report GR results only for the local matrix with c=1 and aligned
shift. Give no credit for published GR equivalence. No timing claims.

Generate a binary64 split with no division by wave speed. Use the two
native physical flux arrays after comparison to the independent
polynomials. Form (ΔF − s ΔU)/2 and (ΔF + s ΔU)/2 on every field.
Keep status checks, treat any nonfinite value in required inputs
as an error and never reuse the raw splits or raw speed for CK.
Call this a hybrid with the shared public flux. Use the same external
judge and independent conservative step. Require all comparisons,
CFL and gas positivity, and exact zero for equal states.

Synthesize s as the least nonnegative finite binary64 value that
bounds both endpoint radii. Use binary search on binary64 bit patterns
or a candidate plus exact refinement. Test the previous representable
number for strict minimality unless s=0. Use unbounded exact Fraction
arithmetic for the predicate, including pressure, no binary64 interval
assumptions. Refuse inadmissible states and overflow. Use t=s−|u_n|
and S=a²+b², P=a²b_n² for gas MHD. Require t≥0, 2t²≥S,
t⁴−St²+P≥0, and s≥chi for MHD cleaning only. Include a negative control
on the slow branch. Check all certificates against a separate high
precision endpoint formula for these fixtures. Include an undersized
speed control (one ULP) in every nonzero case. Prove the reduction
from the exact fast-root inequality to the branch and polynomial tests
in Lean. Scope the proof to ordered arithmetic and the supplied endpoint
formula. No assertion about arbitrary Riemann solutions, intermediate
states, binary64 programs or long-time stability.
For every candidate require s≥0 and use these predicates per endpoint.

- Vlasov. For a spatial normal check s ≥ |v_n|. For a velocity
  normal check s ≥ |q E_n / m|.
- Flat Maxwell. Check s ≥ c and, when cleaning, s ≥ c chi and s ≥ c gamma.
- GR Maxwell. For c=1 and parallel shift require s ≥ alpha + |beta_n|
  and, for cleaning, s² ≥ alpha chi² and s² ≥ alpha gamma².
- Euler. Set t = s − |u_n|. Require t ≥ 0 and t² ≥ gas_gamma p/rho.
  Isothermal Euler requires t ≥ vt.
- MHD. Use the predicate above with a² = gas_gamma p/rho, b² = |B|²/rho,
  b_n² = B_n²/rho. Prove in Lean that for a²≥0 and 0≤b_n²≤b²
  the three t tests are equivalent in both directions to
  t ≥ sqrt((S + sqrt(S² − 4P))/2).

The exact Fraction predicate for both endpoints must reject each
immediate predecessor of a positive selected speed. Use the relative
band only for comparison with the independent high precision oracle.
