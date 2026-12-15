# Check public wave routines for vector systems

Audit the remaining 70 standard LF directions across six Vlasov,
six Maxwell, six GR Maxwell, five Euler and six MHD files. Keep the
two directions of the 2D Euler wave-propagation file separate. Do
not modify the scalar report. Reuse the exact same pinned bytes and
native adapter and the independent physical flux models. Keep a
separate report for every axis.

- Check public state and parameter predicates before credit. Require
  finite, physically admissible inputs. Use equal states, legal rest
  states, dyadic asymmetric jumps, reversals, sign changes, and seeded
  test pairs. Test all fields. Do not use vacuum gas states.
- Preserve separate checks of public physical flux, fluctuation sum,
  the split conditional on the returned speeds, and the returned speed
  bound. Derive signed speed references independently. For nonlinear
  systems compare against the maximum endpoint characteristic magnitude,
  not an asserted bound on all intermediate states. Report equality,
  overestimate, underestimate and unresolved conventions separately.
- Use exact fraction inputs and references for polynomial fluxes.
  Use high precision for the acoustic and magnetosonic square roots.
  Require exact zero fluctuations on identical states with equal
  coefficients. Use the scaled limits below. Distinguish clipping errors from conservative overestimates.
- Include exact or high precision independent conservative flux tests
  of one fully discrete first-order periodic line step with unit cell
  width, fixed small Courant scale and nonconstant states. Preserve
  every raw failure. Verify signed speeds, positivity on gas fixtures
  and periodic conservation. Make no claim on the full PDE solution.
- Keep the electric field prescribed for Vlasov comparisons. Only
  change the normal coordinate across an interface. Select a zero
  streaming velocity and a zero acceleration as separate cases. Only
  allow a separately labeled zero-speed adapter when all physical
  flux jumps vanish and the entire reference fluctuation is zero.
- Use uniform coefficients on each Maxwell line. For GR Maxwell do
  not adopt an unresolved published convention as ground truth.
  Check the local flux matrix and longitudinal witness separately.
  Include divergence cleaning where applicable. Treat the MHD cleaning
  speed and the known public magnetosonic discrepancies explicitly.
- Require negative controls for a wrong flux component, split swap,
  speed sign reversal, wrong speed magnitude with internally consistent
  split, and omitted wraparound. Keep exact compiler provenance, seeds,
  fixtures, source hashes and all outcomes. No timing claims.

## Acceptance protocol

Freeze the expected speed and split outcomes by direction and family
before calling the adapters. Use 40 pairs per direction. The total is
24 Vlasov + 12 Maxwell + 12 GR Maxwell + 10 Euler + 12 MHD = 70.
List the two Euler wave-propagation directions separately with no credit.
Record direction-level disagreements even if some probes agree.

Reject any nonfinite output before comparison and retain it as data.
Use 10⁻¹² times the sum of absolute evaluated terms as the polynomial
flux error allowance with no absolute floor. For sums and splits use
the same tolerance with the underlying flux and dissipation term scale,
including both source fluxes in the presence of cancellation. Require
zero error for zero scale. For square-root speeds use at least 50
decimal digits and a 10⁻¹³ relative equality band. Require a relative
10⁻⁹ perturbation of a nonzero, well-conditioned output to fail
for every check kind. Exercise physical flux, speed, sum, split,
line step and conservation independently. For a zero-target residual
introduce a perturbation of 10⁻⁹ times a positive comparison scale.
Use the spectral radius of the local pinned flux matrix for GR with
fixed geometry. Verify the longitudinal case with magnitude 1/2 and
report the published discrepancy independently.

Use eight cells. Require max speed times step duration over cell
width ≤ 1/4 using both returned and independent bounds. Compute the
reference conservative step from the returned speeds. Keep any
underestimate as a separate failed speed check. Only credit a gas
positivity pass when there is no speed underestimate. Record actual
minima in all cases. Keep physical speed, sum, split, and line-step
tests independent.

For the step of each cell and component use tolerance 10⁻¹² times
the absolute initial value plus scaled flux term magnitudes, with
10⁻¹² multiplying the entire sum. For a face use half the sum of
the absolute physical flux term magnitudes on both sides plus
half the absolute returned speed times the sum of both absolute
states. Multiply each face scale by Δt/Δx. Sum both incident face
contributions. For conservation use 10⁻¹² times the sum of those cell
scales over the line, including absolute initial values and with
no absolute floor. Use the unrounded initial values in every scale.

## Predictions before running the public functions

Apply each row separately to every listed normal in every dimension
that contains it. For Vlasov take the available spatial normals and
the available velocity normals. For the other families take x in 1D,
x and y in 2D, and x, y and z in 3D. Keep all 40 ordered pairs
distinct within each normal. Use Δt = 1/64 and Δx = 1 on every line.

| Family | Dimensions | Axes | Expected speed classes on each axis | Expected raw sum and split |
|---|---|---:|---|---|
| Vlasov | 1x1v through 3x3v, x count ≤ v count | 24 | equal | fail only at zero speed |
| Maxwell | 1, 2, 3 | 6 | equal | pass |
| Maxwell with cleaning | 1, 2, 3 | 6 | equal, under | pass |
| GR Maxwell | 1, 2, 3 | 6 | equal | pass |
| GR Maxwell with cleaning | 1, 2, 3 | 6 | equal, under | pass |
| Isothermal Euler | 1, 2, 3 | 6 | equal | pass |
| Compressible Euler | 1, 3 | 4 | equal | pass |
| Ideal MHD | 1, 2, 3 | 6 | equal, under, over | pass |
| Ideal MHD with cleaning | 1, 2, 3 | 6 | equal, under, over | pass |
| Compressible Euler | 2 | 2 | excluded | excluded |

Expect all physical fluxes to pass. For flat Maxwell the public
predicates allow c = 2 with a cleaning coefficient of 3/2, giving
speed 3. For GR use c = 1 and shift parallel to the normal. A lapse
of 1/4 and unit cleaning coefficient give speed 1/2 at zero shift.
Keep the published convention unresolved. In MHD test transverse
and parallel fields and a moving unmagnetized gas. Include a case
where the cleaning speed exceeds the fast magnetosonic bound.

The speed check requires a finite symmetric pair (−a, a) with a ≥ 0.
Compare a to the independent maximum using the stated relative band.
Classify a conservative excess separately. Use half the sum of both
flux scales and a times both state magnitudes for each split, and
twice that scale for their sum. At zero Vlasov speed report a separate
adapter only if both exact physical fluxes agree, both native fluxes
match exactly, and the signed speeds are both zero. Never replace the
raw records. Preserve unexpected results and flag prediction mismatches.
