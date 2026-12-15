# Audit the two Lax–Friedrichs fluctuations separately

Classify every pinned file by declared state interface. Count standard
LF routines separately from scalar functions with a DG-specific name.
For the latter, first check that they have the same state layout,
wave formula and speed convention. Exclude all modal updates. Identify missing APIs by variant,
give the reason for exclusion, and keep Euler wave propagation and all
modal operations separate. Preserve every raw component failure.

Run Burgers first. Reproduce the known nonfinite return for admissible
zero states on both sides of the interface before accepting the harness.
Use exact dyadic states, equal positive and negative states, mixed signs,
one zero, reversed pairs, nonzero flux differences and seeded inputs.
Use a compiled adapter with no repairs, plus a separately labeled guard.
For each normal direction keep independent results for

- the sum of the two fluctuations against the audited physical flux jump
- the individual splits with the actual signed speeds returned by the pin
- the returned speed magnitude and signs against an independent bound

For Burgers the speed is max(|L|,|R|) and the flux is u²/2. Require exact
zero on admissible equal states. Record a nonfinite value as a failure
even if the theoretical formula has a removable singularity. Check
nonzero results against an exact rational reference using the limit
1e−12 + 1e−12 times the absolute reference for each component. Require
exchanged splits, an incorrect
speed sign, replacement of max(|L|, |R|) by min(|L|, |R|)
on a pair with unequal magnitudes, and a changed flux term to fail the relevant
checks. Include
an independent speed test that rejects the wrong magnitude even
when the sum and conditional split agree. Include a rational first-order periodic one-step
flux balance on a nonconstant
small line. Keep standalone directional probes separate from a full PDE
solve. Bind all evidence to sources, flags, parameters and seeds.

Continue with advection, Vlasov, Maxwell, Euler, MHD and GR Maxwell.
Use physically admissible rest states and correct family parameters.
Require nonzero pressure and density in compressible gas and MHD tests.
Check every required parameter predicate. Record unresolved speed
conventions as unresolved. No performance ranking follows from an
interface probe. Add reports to the coverage index without counting
a probe as a new complete numerical solve.

## First implementation

Check the convective part of each Burgers and advection file, including
files that also contain diffusion terms. Exclude diffusion and viscosity
from the one-step calculation. Use |a| as the independent speed for
constant advection with signed normal velocity a. Test a = 0 with
unequal states when the public parameter check accepts it. A separate
guard returns two zeros when the physical speed and flux difference
are both zero. It must preserve the original failure in the raw record.
Keep subsequent vector-system studies distinct from this release.
