# Certify the analytic viscous Burgers reference

Use the same unit periodic line and [test field](VISCOUS-LINE-PRD.md#numerical-tests).
Let ν > 0, t ≥ 0, b real, A = exp(−4π²νt)/2, θ = 2π(x−bt)
and φ = 1 + A cos θ. Set u = b − 2ν φₓ/φ.

In Lean prove φ ≥ 1/2, |φₓ| ≤ π, unit spatial periodicity of φ and u,
and uₜ + u uₓ = ν uₓₓ using actual derivatives. Cover t = 0.
For any cell [l,r] with l < r, use the fundamental theorem of calculus
to identify its average as b − 2ν(log φ(r) − log φ(l))/(r−l).
At ν = 1/64, prove |u−b| ≤ π/16 < 1/4 and the corresponding
bound on cell averages. Deduce the speed bound M = |b| + 1/4
for the initial cell averages used by the stability proof.

These statements concern real arithmetic. Keep the measured sources,
schedules, and thresholds unchanged. Exclude any inference of numerical
convergence from the continuous solution identities alone.
