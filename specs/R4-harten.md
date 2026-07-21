# R4 state-dependent Harten TVD certificate specification

**Status:** exact R4 v1 declaration bundle approved and locally proof-complete; semantic and
boundary reviews plus the independent metadata-repair retry are complete, closing all six
controlled statement-review gates. The release-order build and acceptance modules pass; the final
release-only retry approved the exact staged snapshot. The byte-frozen bundle is
[`R4-STATEMENTS-v1.txt`](R4-STATEMENTS-v1.txt), SHA-256
`bf0097afecdb14c31da247b96be155a62621668a98988d5b83de85fd46979b58`. The Operator approved that
digest at `2026-07-21T05:32:04Z`; a fresh GPT-5.6 Sol xhigh adversarial statement audit approved the
same bytes without findings at `2026-07-20T22:21:36Z`.

**Dependencies:** the merged positive finite periodic-grid layer, the merged R2 signed-upwind
update, and the merged R3 signed-upwind-plus-centered-diffusion update.

## Source and claim boundary

R4 formalizes the classical incremental-form sufficient condition associated with Harten's TVD
analysis. The mathematical theorem is not novel. The project contribution at this rung is an
exact-real, machine-checked, generator-facing certificate interface and an instrumented statement
and acceptance process.

The R2 and R3 instantiations certify the explicitly specified reconstructed mathematical updates
already in this repository. R4 makes no claim about a complete upstream simulation driver, C or
IEEE-754 execution, convergence, accuracy order, CFL necessity or sharpness, or the R5 minmod
scheme. In particular, R4 does not certify the limited default scheme until CN-06 supplies its
state-dependent realization and coefficient bounds.

## Periodic difference and total variation

For a positive finite periodic grid, let the interface indexed by cell `j` denote
\(j+\tfrac12\). Define

\[
\Delta_{j+1/2}(u)=u_{j+1}-u_j,
\qquad
TV(u)=\sum_j |\Delta_{j+1/2}(u)|.
\]

The signed interface convention is fixed as follows:

- `j` indexes \(j+\tfrac12\);
- `j - 1` indexes \(j-\tfrac12\);
- every index operation is in the positive `ZMod G.cells` cell type; and
- cyclic shifts are explicit state transformations `u(j + offset)`.

R4 must prove the finite-sum reindexing lemma for any cyclic offset, covariance of the forward
difference under a cyclic shift, and invariance of total variation under a cyclic shift. Constant
states have zero total variation and total variation is nonnegative. Acceptance separately checks
one-cell cyclic collapse and nonconstant two-cell states.

## State-dependent incremental coefficients

For every grid, an incremental coefficient witness contains

\[
C,D : \mathrm{State}(G)\to\mathrm{Cell}(G)\to\mathbb R.
\]

The complete input state is an explicit argument. An index-only interface is not an admissible
replacement, even though the R2 and R3 example witnesses happen to ignore their state argument.

Given a witness `q`, define

\[
I_q(u)_j = u_j
  + C(u,j)\,\Delta_{j+1/2}(u)
  - D(u,j-1)\,\Delta_{j-1/2}(u).
\]

`Realizes U q` means exact pointwise equality between a concrete grid operator `U` and `I_q` for
every state and cell. `Admissible q` packages the three pointwise obligations, for every state and
same interface index,

\[
0\le C(u,j),\qquad 0\le D(u,j),\qquad C(u,j)+D(u,j)\le1.
\]

The sum bound deliberately pairs `C u j` and `D u j` at the same interface. Pairing coefficients
from different interfaces would not be the theorem used in the variation proof.

A `Certificate U` consists of a state-dependent coefficient witness, a realization proof, and an
admissibility proof. `TVD U` means `TV (U u) <= TV u` for every input state.

## Core metatheorem

Applying the forward difference to the incremental update must give the exact cyclic identity

\[
\begin{aligned}
\Delta_{j+1/2}(I_q(u))={}&
C(u,j+1)\,\Delta_{j+3/2}(u)\\
&+\bigl(1-C(u,j)-D(u,j)\bigr)\Delta_{j+1/2}(u)\\
&+D(u,j-1)\,\Delta_{j-1/2}(u).
\end{aligned}
\]

The three admissibility obligations make all three multipliers nonnegative. The pointwise triangle
bound followed by two audited cyclic-sum reindexings proves

\[
TV(I_q(u))\le TV(u).
\]

Transport through the realization equality proves `Certificate.tvd`. Coefficients may depend
arbitrarily on the complete frozen input state; the proof never compares coefficients from two
different input states.

## Required concrete instantiations

Let \(\lambda=|a|dt/dx\) and \(\mu=Ddt/dx^2\), using the already frozen R2/R3 definitions.

For signed upwind:

- if \(a\ge0\), `C = 0` and `D = lambda`;
- if \(a<0\), `C = lambda` and `D = 0`; and
- at \(a=0\), both coefficients are exactly zero.

Under the existing signed-upwind CFL condition, this witness must realize the existing update,
satisfy the coefficient bounds, construct a certificate, and yield the TVD theorem.

For signed upwind plus centered diffusion:

- if \(a\ge0\), `C = mu` and `D = lambda + mu`;
- if \(a<0\), `C = lambda + mu` and `D = mu`; and
- at \(a=0\), both coefficients are exactly `mu`.

Under the existing combined CFL condition, this witness must realize the existing combined update,
satisfy the coefficient bounds, construct a certificate, and yield the TVD theorem. Both concrete
witnesses inhabit the same state-dependent interface used later by nonlinear limited schemes.

## State-dependence and negative controls

The acceptance surface includes a genuinely state-dependent switching witness:

\[
(C,D)(u,j)=
\begin{cases}
(1,0), & 0\le u_j,\\
(0,1), & u_j<0.
\end{cases}
\]

It is admissible at the coefficient endpoint `C + D = 1`, changes value between positive and
negative constant inputs, and therefore demonstrates that the public coefficient interface is not
merely index-dependent. Its own incremental update must receive a certificate and TVD result.

The anti-diffusive control fixes `C = -1` and `D = 0`. It is not admissible. On the already frozen
two-cell unit-spike state its incremental update changes total variation from `2` to `6`. Therefore
that operator cannot possess any Harten certificate, even through a different coefficient witness.
This is a point counterexample to the invalid interface, not a necessity theorem for every failed
coefficient inequality.

## Statement sign-off obligations

Before proof search, the reviewer must confirm:

1. the grid remains nonempty and all shifts and differences are cyclic;
2. `TV` sums `|u(j+1)-u(j)|` exactly once per periodic interface;
3. the incremental update uses `+ C u j` on the right difference and `- D u (j-1)` on the left;
4. the difference identity has coefficients at `j+1`, `j`, and `j-1` with the exact signs shown;
5. the sum bound pairs `C u j + D u j` at the same interface;
6. both coefficient functions depend in type on the complete input state;
7. certificate realization is universal over every state and cell, not a sampled equality;
8. signed-upwind and combined coefficients agree with both velocity branches and the `a=0` case;
9. the switching witness is genuinely state-dependent and exercises `C + D = 1`;
10. the anti-diffusive control fixes the exact two-cell state and both variation values;
11. R4 does not silently claim mass preservation or other R1 fixed-stencil properties from the
    state-dependent coefficient inequalities alone; and
12. no minmod, source-driver, floating-point, convergence, sharpness, necessity, or novelty claim
    exceeds this document.
