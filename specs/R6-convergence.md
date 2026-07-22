# R6 signed-upwind convergence specification

**Bundle:** the exact R6 v1 declaration bundle is
[`R6-STATEMENTS-v1.txt`](R6-STATEMENTS-v1.txt), SHA-256
`0b3fd87dc3e4dac9fac47b9caae869efb571ac9573dcd14a173aaf3727591fd7`. Its four definitions and
nine theorem targets are implemented locally in `CourantKernel/Convergence.lean`
(namespace `CourantKernel.Upwind1DConvergence`).
**Source boundary:** this rung reuses the already-frozen R2 stability contract
`SignedUpwind.update_supNormNonexpansive` for its stability half; the consistency and
error-accumulation halves are project-original and cite no external solver.

This is a Lax-equivalence result in miniature: stability (from R2) plus a second-order local
truncation bound (from Taylor's theorem) yields a first-order global error bound and a
`Δx → 0` corollary, all over exact reals.

## Definitions

Over a periodic grid \(G\) with \(N>0\) cells, cell width \(dx\), and the R2 signed-upwind
forward-Euler step `update a dt dx`:

- `samplePoint dx j` is the grid node \(x_j = j\,dx\), with \(j\) read through its canonical
  `ZMod N` representative.
- `exactState u₀ a dt dx n` samples the exact advection solution \(u_0(x_j - a\,n\,dt)\) at
  time level \(n\).
- `numericalState u₀ a dt dx n` applies \(n\) upwind steps to the exactly-sampled initial data.
- `truncation u₀ a dt dx n` is the local truncation error: the exact solution's failure to
  satisfy one scheme step.

## Statement identities

- **SQ-R6-01 `sample_shift`.** For \(u_0\) periodic with period \(N\,dx\), shifting the cell
  index by one (with wraparound) equals a \(dx\) shift of the continuous argument.
- **SQ-R6-02 `update_exactState_apply`.** One upwind step on the sampled exact solution, in
  shifted-sample form: the updated value uses \(u_0\) at the physically shifted point
  \(x_j - dx\).
- **SQ-R6-03 `courant_mul_dx`.** \(\nu\,dx = a\,dt\) in the \(a>0\), \(dx>0\) regime.
- **SQ-R6-04 `truncation_apply`.** The truncation in shifted-difference form at
  \(y = x_j - a\,n\,dt\).
- **SQ-R6-05 `remainder_bound`.** First-order Taylor remainder bound: if \(u_0''\) is bounded
  by \(M\), then \(|u_0(y-s) - u_0(y) + s\,u_0'(y)| \le M\,s^2\). The constant is \(M\), within
  a factor \(2\) of the sharp \(M/2\); the certificate deliberately proves the coarser \(M\).
- **SQ-R6-06 `truncation_supNorm_le`.** Second-order local truncation bound:
  \(\lVert \tau^n \rVert_\infty \le M\,\nu\,(1+\nu)\,dx^2\).
- **SQ-R6-07 `error_supNorm_le`.** The global error accumulates the truncation bound linearly:
  \(\lVert e^n \rVert_\infty \le n\,M\,\nu\,(1+\nu)\,dx^2\), using the R2 nonexpansiveness
  contract for stability.
- **SQ-R6-08 `upwind_global_error_bound`.** First-order global error bound with an explicit
  constant at time \(t_n = n\,dt\):
  \(\lVert e^n \rVert_\infty \le (1+\nu)\,a\,(n\,dt)\,M\,dx\).
- **SQ-R6-09 `upwind_convergence`.** At a fixed final time \(T\) and fixed Courant number
  \(\nu\), the error ceiling \((1+\nu)\,a\,T\,M\,dx \to 0\) as \(dx \to 0^+\).

## Constant boundary

The certified constants carry **no** \(1/2\) factor. The local truncation bound is
\(M\,\nu\,(1+\nu)\,dx^2\) and the global bound is \((1+\nu)\,a\,(n\,dt)\,M\,dx\), exactly as
written in `Convergence.lean` and copied verbatim into `R6-STATEMENTS-v1.txt`. Earlier design
sketches that mention a \(1/2\) factor are superseded: the frozen bundle matches the code, not
the sketch. The Taylor remainder is proved with constant \(M\) (not the sharp \(M/2\)); this is
a deliberate, disclosed coarsening that keeps the constant simple.

## Hypothesis boundary

Every headline theorem assumes:

- \(a > 0\) (strictly positive velocity — the signed-upwind left branch),
- `StepAdmissible dt dx` (\(0 \le dt\), \(0 < dx\)) and the R2 CFL condition
  `CFL a dt dx` (\(\nu \le 1\)),
- \(u_0\) periodic with period \(N\,dx\), and \(C^2\) (`ContDiff ℝ 2`) with a global bound
  \(M\) on \(|u_0''|\).

## Certified claim boundary

The local R6 result certifies exact-real, first-order convergence of the signed-upwind scheme
for strictly positive velocity, with an explicit, fully machine-checked constant, and the
\(dx \to 0^+\) limit at fixed final time. It reuses the R2 stability contract and proves the
consistency and accumulation halves from Taylor's theorem.

These certificates make **no** claim of:

- higher-order accuracy — the bound is first order in \(dx\); no sharper rate or sharp constant
  is asserted (in particular no \(M/2\) local constant, and no super-linear time behavior);
- \(a \le 0\) or \(a = 0\) convergence — only \(a > 0\) is covered here;
- any generated C driver or end-to-end solver equivalence — as with R2, the pinned upstream
  generated-C locations are empty and no exact solver is reconstructed;
- any C or IEEE-754 floating-point interpretation — all reasoning is over exact real arithmetic
  on a finite periodic grid.
