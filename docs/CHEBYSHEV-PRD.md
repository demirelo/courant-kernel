# Variable flow with a truncated Chebyshev recurrence

Use the same nonnegative binary64 rows A as the repeated AD2 solver.
Test an opt-in method for arbitrary tracers. Use the unscaled three-term
basis v0 = input minus its compensated mean, v1 = A v0 and
v(j+1) = 2 A vj − v(j−1). A nonsymmetric A can amplify this recurrence.
Do not assume a real spectrum or a unit bound on the basis.

Start c(0) at e0. To multiply by x send all mass at 0 to 1, and half of
each positive index to each neighbor. Discard every transition above m.
Compute the c(K) coefficients and escape weights in O(Km) during setup.
Accumulate the weighted sum of v0 through vm, then restore the mean.
Use m = 56 for the 146-step experiment. Compute v(m+1) too.
This needs no inner products after centering. Use at most six extra
fields per tracer processed serially. Cap m at 64. For short horizons
K ≤ m+1, select repetition directly.

In exact arithmetic the defect at step k of the truncated trajectory
is c(k,m) v(m+1) / 2. Bound its effect by summing the corresponding
norms times rho^(K−1−k), rho an upper bound on the stored row sums.
Charge mean subtraction, constant drift, recurrence rounding, coefficient
and accumulation error and the repeated reference allowance. Treat this
as a native estimate. Reject nonfinite values and fall back on excessive
estimate, tested with a small degree or tight tolerance. Run independent
integer replay on exported rows and outputs. Lean should establish the
one-step boundary defect and the existing trajectory theorem propagates
such defects. Exclude compiler, estimator and continuum guarantees.

Use the KRYLOV-PRD design with chebyshev replacing krylov. For each flow
separately run all 24 arm orders in each condition by repeating its 12
tracers twice. Use both providers, one binary, matched cache conditioning
and a distinct warm tracer. Include setup and disposal for fresh timings.
Time all checks and fallbacks. Require zero fallbacks, gap no larger than
estimate ≤ .001, mass drift ≤ 1e−10 and continuum error ≤ .0099.
Require all eight paired median repetition/chebyshev ratios above 1 to
claim a local speed gain. Report raw cases, fallback counts and losses.
No hosted Lanyon speed claim.

## Revision 2. Measured basis and validation rules

Use the actual stored vectors vj. For j ≥ 1 define rj = v(j+1) − 2 A vj
+ v(j−1), and r0 = v1 − A v0. For m ≥ 1, subtract the next truncated
combination from A applied to the current combination. The result is

    c(k,m) v(m+1)/2 − c(k,0) r0 − Σ_{j=1..m} c(k,j) rj/2.

Use this identity in Lean. Restoring mean b adds b(A1−1) every step.
Use absolute max norms throughout. The following estimates are diagnostics.
Let R=max(1,rho), delta=max absolute row-sum defect with 16 eps R padding,
eps=DBL_EPSILON, z=DBL_TRUE_MIN. Set R using the max stored nonnegative
row sum plus 16 eps times max(1,sum), rounded up. Define
g(n,x)=n (eps x + z). Use measured Nj=norm(vj), Q=norm(input).
For the setup coefficient walk, use double additions and exact halvings.
For 1≤m≤64 and K≤512 even the smallest positive coefficient is normal.
The total L1 error in c(k) is estimated by g(4K,1) since the exact
transition is substochastic. Let E be the accumulated discarded weight
plus g(8K,1), and let M=max Nj through m+1. Use the following charges.

* Initial subtraction B = g(4,Q+|b|).
* Local residual L = max of g(32,R N0) for j=0 and
  g(32,2 R Nj + N(j−1)) for 1≤j≤m. The coefficients sum to at most one.
* End reconstruction F = g(4K,M) + g(4m+12,|b|+2M).
* Repeated rounding P = g(32K,R^K Q).
* Total = R^K (B + K (|b| delta + L) + E N(m+1) + P) + F.
  Require gap ≤ estimate ≤ .001 with no added slack. Report E and
  remaining boundary budget divided by R^K E. At R=1 before charges,
  exact escape is 3.5409335e−6 and the boundary ceiling is about 282.4.

Use explicit degree 1..64, default 56. Repeat directly at K>512 or K≤m+1.
Reject invalid rows in the shared builder. Abort a tracer to repetition
on any nonfinite intermediate, a basis norm above 1e10 times max(Q,1)
or an excessive estimate. Check finite values in the timed implementation.
No smoothness detector. Include a synthetic cyclic shift and a period-four
input, m=56, K=146, as a growth and fallback test of the core algorithm.

Export a separate untimed diagnostic run with every basis vector, b, rows,
input, K, m, and output. Use exact dyadic integers for each rj and
an exact integer walk with denominator 2^k. Check the local allowances
and final combination, bound the initial and constant defects, propagate
the weighted defects using rational arithmetic, and independently verify
the output with tools/verify_krylov.py. Test changed basis, output and
negative rows. No claim that records establish source provenance.

For each process in benchmarks/synthesis/design.py (seed 412657), run
its four orders on BOTH flows, alternating the starting flow by process.
Let i=4 × VELOCITIES.index(velocity)+phase in that schedule, t=i mod 12.
Use (1,0) for t<6 else (2,1), phase index t mod 6, repetition i div 12.
Thus six serial processes each execute eight cases. Keep the same warmup
and 512 MiB fresh sweep as before. Keep all timings and accepted accuracy
on fallback, suppress speed claims whenever a gate fails.

Both reviews accepted revision 2 for experimental use. Restrict each row
to five taps. Require bitwise equality of exported and measured outputs
for the replayed cases. The cyclic shift input repeats [1,0,−1,0] and
must trip the growth limit and return the repeated result. Also require
a separate nonfinite fallback. The schedule phase selects an order ID.
The tracer phase index t mod 6 selects a multiple of π/6.
