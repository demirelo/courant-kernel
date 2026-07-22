# R7 signed-velocity convergence specification

**Bundle:** the exact R7 v1 declaration bundle is
[`R7-STATEMENTS-v1.txt`](R7-STATEMENTS-v1.txt), SHA-256
`9a7c0667f56bbcbba5cc827512adb4dd6e7a5811d323a256b842be8fadae2b39`. Its nine theorem targets
are implemented locally in `CourantKernel/ConvergenceSigned.lean` (namespace
`CourantKernel.Upwind1DConvergence`).
**Definition boundary:** R7 introduces no new definitions. The four definitions it uses
(`samplePoint`, `exactState`, `numericalState`, `truncation`) are the R6 definitions, frozen
in [`R6-STATEMENTS-v1.txt`](R6-STATEMENTS-v1.txt); the R7 bundle references them and does not
redefine them.
**Source boundary:** this rung reuses the already-frozen R2 stability contract
`SignedUpwind.update_supNormNonexpansive` for its stability half, and the direction-agnostic
Taylor bound `remainder_bound` (frozen in R6) for its consistency half. The `a < 0` sampling,
truncation, and accumulation halves are project-original and cite no external solver.

This is the R6 Lax-equivalence argument extended to the second signed branch: the same
stability-plus-consistency machinery is mirrored on the `a < 0` upwind stencil (right shift),
and both signed branches are then unified into a single `a ≠ 0` first-order global error bound
stated with an explicit `|a|` constant, all over exact reals.

## Definitions

R7 adds none. It operates on the R6 definitions over a periodic grid \(G\) with \(N>0\)
cells, cell width \(dx\), and the R2 signed-upwind forward-Euler step `update a dt dx`:

- `samplePoint dx j` is the grid node \(x_j = j\,dx\), with \(j\) read through its canonical
  `ZMod N` representative.
- `exactState u₀ a dt dx n` samples the exact advection solution \(u_0(x_j - a\,n\,dt)\) at
  time level \(n\).
- `numericalState u₀ a dt dx n` applies \(n\) upwind steps to the exactly-sampled initial data.
- `truncation u₀ a dt dx n` is the local truncation error: the exact solution's failure to
  satisfy one scheme step.

## Statement identities

- **SQ-R7-01 `sample_shift_succ`.** For \(u_0\) periodic with period \(N\,dx\), shifting the
  cell index by one in the `+1` (right-shift) direction equals a \(dx\) shift of the continuous
  argument. Mirror of R6's `sample_shift` for the `a < 0` stencil.
- **SQ-R7-02 `update_exactState_apply_neg`.** For \(a<0\), one upwind step on the sampled exact
  solution in shifted-sample form: the updated value uses \(u_0\) at the physically shifted
  point \(x_j + dx\).
- **SQ-R7-03 `courant_mul_dx_neg`.** \(\nu\,dx = -(a\,dt)\) in the \(a<0\), \(dx>0\) regime.
- **SQ-R7-04 `truncation_apply_neg`.** The \(a<0\) truncation in shifted-difference form at
  \(y = x_j - a\,n\,dt\).
- **SQ-R7-05 `truncation_supNorm_le_neg`.** Second-order local truncation bound for \(a<0\):
  \(\lVert \tau^n \rVert_\infty \le M\,\nu\,(1+\nu)\,dx^2\), reusing the direction-agnostic
  Taylor remainder bound.
- **SQ-R7-06 `error_supNorm_le_neg`.** The \(a<0\) global error accumulates the truncation
  bound linearly: \(\lVert e^n \rVert_\infty \le n\,M\,\nu\,(1+\nu)\,dx^2\), using the R2
  nonexpansiveness contract for stability.
- **SQ-R7-07 `upwind_global_error_bound_neg`.** First-order global error bound for \(a<0\),
  stated with \(|a| = -a\): \(\lVert e^n \rVert_\infty \le (1+\nu)\,|a|\,(n\,dt)\,M\,dx\).
- **SQ-R7-08 `upwind_global_error_bound_general`.** Unified first-order global error bound for
  any nonzero velocity \(a \neq 0\), stated with \(|a|\):
  \(\lVert e^n \rVert_\infty \le (1+\nu)\,|a|\,(n\,dt)\,M\,dx\). Subsumes R6's \(a>0\) result.
- **SQ-R7-09 `upwind_convergence_general`.** At a fixed final time \(T\) and fixed Courant
  number \(\nu\), the unified error ceiling \((1+\nu)\,|a|\,T\,M\,dx \to 0\) as \(dx \to 0^+\).

## Constant boundary

The certified constants carry **no** \(1/2\) factor, exactly as in R6. The local truncation
bound is \(M\,\nu\,(1+\nu)\,dx^2\) and the unified global bound is
\((1+\nu)\,|a|\,(n\,dt)\,M\,dx\), stated with the absolute velocity \(|a|\) so that the single
constant covers both signed branches. These are copied verbatim from `ConvergenceSigned.lean`
into `R7-STATEMENTS-v1.txt`. The Taylor remainder is proved with constant \(M\) (not the sharp
\(M/2\)); this is the same deliberate, disclosed coarsening inherited from R6.

## Hypothesis boundary

Every headline theorem assumes:

- \(a \neq 0\) (nonzero velocity), with the branch lemmas specialized to \(a < 0\); the unified
  bound covers \(a>0\) (via R6) and \(a<0\) together,
- `StepAdmissible dt dx` (\(0 \le dt\), \(0 < dx\)) and the R2 CFL condition
  `CFL a dt dx` (\(\nu \le 1\)),
- \(u_0\) periodic with period \(N\,dx\), and \(C^2\) (`ContDiff ℝ 2`) with a global bound
  \(M\) on \(|u_0''|\).

## Certified claim boundary

The R7 result certifies exact-real, first-order convergence of the signed-upwind scheme for
**any nonzero velocity** \(a \neq 0\), with an explicit, fully machine-checked constant written
in terms of \(|a|\), and the \(dx \to 0^+\) limit at fixed final time. It reuses the R2
stability contract and the R6 Taylor bound, and proves the \(a<0\) sampling, consistency, and
accumulation halves from scratch, then unifies both signed branches.

These certificates make **no** claim of:

- \(a = 0\) convergence — the zero-velocity case is triviality (`update_zeroVelocity` makes the
  scheme the identity and the exact solution stationary) and is deliberately excluded from the
  \(a \neq 0\) headline; no \(a=0\) error bound is asserted;
- higher-order accuracy — the bound is first order in \(dx\); no sharper rate or sharp constant
  is asserted (in particular no \(M/2\) local constant, and no super-linear time behavior);
- any scheme other than the R2 signed upwind — no minmod, advection-diffusion, or other
  stencil is covered by this rung;
- any generated C driver or end-to-end solver equivalence — as with R2/R6, the pinned upstream
  generated-C locations are empty and no exact solver is reconstructed;
- any C or IEEE-754 floating-point interpretation — all reasoning is over exact real arithmetic
  on a finite periodic grid.
