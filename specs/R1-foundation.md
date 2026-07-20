# R1 foundation specification: periodic real grids and convex updates

**Status:** CN-02 release candidate complete against the Operator-approved R1 v1 declaration bundle; all six controlled statement-review gates are closed.
**Dependencies:** source and protocol freeze in [`SOURCE-MAP.md`](SOURCE-MAP.md) and [`PRODUCTION-PROTOCOL.md`](PRODUCTION-PROTOCOL.md).

## Signed R1 v1 declaration bundle

The canonical UTF-8 declaration bundle is [`R1-STATEMENTS-v1.txt`](R1-STATEMENTS-v1.txt), with
SHA-256 digest `cf4812367587841bb520a9a1829eaa7bf6c2aa528ed607ab9aa612fb5a08458f`.
The Operator approved these exact bytes at `2026-07-20T10:20:42Z`; fresh GPT-5.6 Sol xhigh
adversarial review returned `APPROVE` with complete coverage of SQ-R1-01 through SQ-R1-04 and the
negative control at `2026-07-20T09:11:30Z`. The implementation may add comments and private proof
helpers, but it may not amend any public declaration in that bundle without a new statement version
and a new sign-off cycle.

The v1 interface deliberately separates four claims:

- state-dependent row-stochastic weights yield only same-state range and positivity results;
- fixed global weights yield order, translation, sup-norm, and periodic-mass contracts;
- monotonicity plus translation equivariance is a sufficient operator contract for sup-norm
  nonexpansiveness; and
- induced column stochasticity is a sufficient conservation contract for a state-dependent stencil.

The signed two-cell switching counterexample is part of the bundle. It prevents the fixed-weight
conclusions from being silently attached to the broader state-dependent interface.

## Fixed domain and notation

The grid has an integer cell count \(N>0\). Cell indices are interpreted modulo \(N\); every reference to \(j-1\), \(j+1\), or a finite cyclic shift uses that convention. A grid state is a real-valued vector of cell averages \(u_j\in\mathbb R\). Mesh width satisfies \(dx>0\), and a forward-Euler time increment satisfies \(dt\ge0\). The mathematics is over \(\mathbb R\); no floating-point or C semantics are part of R1.

The strict positivity requirement is substantive: an empty finite index type is not a periodic grid. Later formalization must carry \(N>0\) explicitly and must not use `ZMod 0` as a grid model.

## Generic convex-update interface

The foundation treats a pointwise update as a finite weighted combination of shifted input values, but it separates consequences of pointwise convexity from operator-level contracts. Let \(I=\mathbb Z/N\mathbb Z\) with \(N>0\), let \(K\) be a finite nonempty index set, and let each \(\sigma_k:I\to I\) be a cyclic shift. For \(u\in\mathbb R^I\), set

\[
U(u)_j=\sum_{k\in K} w_{j,k}(u)\,u_{\sigma_k(j)}.
\]

The coefficients are functions of the input state and satisfy, for every \(u\in\mathbb R^I\) and \(j\in I\),

\[
w_{j,k}(u)\ge0,\qquad \sum_{k\in K}w_{j,k}(u)=1.
\]

The coefficients may depend on the complete input state \(u\). Thus, for each fixed \(u\) and \(j\), they are row-stochastic convex weights, but the weights used for \(u\) need not be the weights used for another state \(v\).

The following are the generic pointwise consequences to sign off:

- \(U(u)_j\) lies in the convex hull of the values \(\{u_{\sigma_k(j)}:k\in K\}\), hence between their minimum and maximum;
- \(U(u)_j\) lies between \(\min_{i\in I}u_i\) and \(\max_{i\in I}u_i\), giving the same-state maximum/minimum or range principle; and
- if the relevant input values are nonnegative (in particular, if \(u_i\ge0\) for every \(i\)), then \(U(u)_j\ge0\).

These are same-state statements: they compare \(U(u)\) only with values of that same \(u\). The row-stochastic conditions do not compare \(U(u)\) with \(U(v)\), control \(\|U(u)-U(v)\|_\infty\), or preserve \(\sum_j u_j\).

## Fixed/global-weight shifted-convex specialization

A separate specialization fixes global weights \(\alpha_k\) and cyclic shifts. Choose
\[
\alpha_k\ge0,\qquad \sum_{k\in K}\alpha_k=1,
\]
with \(\alpha_k\) independent of the state \(u\) and output cell \(j\). Assume each \(\sigma_k:I\to I\) is a cyclic shift, hence a permutation of \(I\), and define
\[
U(u)_j=\sum_{k\in K}\alpha_k\,u_{\sigma_k(j)}.
\]
This is the fixed/global-weight specialization \(w_{j,k}(u)=\alpha_k\), not an automatic consequence for the generic state-dependent interface.

For this specialization, CN-02 proves the following signed Lean results; the listed arguments remain
their informal reasoning obligations:

- **Order preservation:** \(u\le v\) coordinatewise implies \(U(u)\le U(v)\) coordinatewise. The reasoning obligation is termwise comparison \(u_{\sigma_k(j)}\le v_{\sigma_k(j)}\), followed by multiplication by \(\alpha_k\ge0\) and summation.
- **Translation equivariance:** \(U(u+c\mathbf 1)=U(u)+c\mathbf 1\). The reasoning obligation is to distribute the finite sum and use \(\sum_k\alpha_k=1\).
- **Two-state \(L^\infty\) nonexpansiveness:** \(\|U(u)-U(v)\|_\infty\le\|u-v\|_\infty\). The direct reasoning obligation is, for each \(j\), \(\lvert U(u)_j-U(v)_j\rvert\le\sum_k\alpha_k\lvert u_{\sigma_k(j)}-v_{\sigma_k(j)}\rvert\le\|u-v\|_\infty\); alternatively, it may be obtained from the preceding monotonicity and translation targets.
- **Periodic mass conservation:** \(\sum_jU(u)_j=\sum_iu_i\). The reasoning obligation is to exchange finite sums, use that every \(\sigma_k\) is a permutation, and use the same global \(\alpha_k\) in every row.

These derivations rely on fixed, state-independent, cell-independent weights and permutation shifts. Broader state-dependent schemes, including a Harten/minmod realization, need their own operator or coefficient hypotheses and do not inherit this specialization automatically. The generic interface therefore retains its separate direct mass-preservation and column-stochastic/bistochastic contracts.

## Separate operator-level contracts

### Order preservation

Order preservation must be an independent operator-level monotonicity hypothesis. Its contract is that coordinatewise \(u\le v\) implies coordinatewise \(U(u)\le U(v)\) for all states \(u,v\). It is not a consequence of the state-dependent row-stochastic conditions.

### Two-state \(L^\infty\) nonexpansiveness

The norm contract is the two-state bound

\[
\|U(u)-U(v)\|_\infty\le\|u-v\|_\infty
\]

for all states \(u,v\). It may be supported in either of two ways:

- assume order preservation together with translation equivariance, \(U(u+c\mathbf 1)=U(u)+c\mathbf 1\) for every state \(u\) and scalar \(c\); or
- assume the displayed \(L^\infty\) bound directly.

The first route is sufficient for the norm contract, and the second route does not require translation equivariance. State-dependent convex weights alone provide neither route.

### Conservation

Conservation must be an explicit contract. It may be specified directly as mass preservation,

\[
\sum_{j\in I}U(u)_j=\sum_{i\in I}u_i
\]

for every state \(u\). Alternatively, define the induced coefficient matrix for each input state by

\[
A(u)_{j,i}=\sum_{\substack{k\in K\\\sigma_k(j)=i}}w_{j,k}(u),
\qquad
U(u)_j=\sum_{i\in I}A(u)_{j,i}\,u_i.
\]

The pointwise weight conditions make \(A(u)\) row-stochastic. Require in addition that it be column-stochastic for every input state, \(\sum_{j\in I}A(u)_{j,i}=1\) for every \(i\in I\); together with the existing row condition, this is the bistochastic condition and is sufficient for mass preservation.

Even when every \(\sigma_k\) is a permutation, row-stochasticity does not imply column-stochasticity when weights vary by row or state. Therefore no conservation conclusion may be attached to the generic convex-update interface without direct mass preservation or a sufficient column-stochastic/bistochastic hypothesis. No CFL assumption is relevant to this conservation contract.

R1 does not assert that every finite-volume update has this form; each later rung must supply a realization and the side conditions for every contract it claims.

## Sign-off obligations for later formalization

Before proof search, a statement reviewer must check:

1. \(N>0\) is present, \(I\) is finite and nonempty, and all index arithmetic is cyclic.
2. \(K\) is finite and nonempty, each shift is explicit, and the finite sums are genuinely finite.
3. The state space is real-valued, and nonnegativity and unit-sum conditions are explicit for every input state and output cell.
4. Same-state convex-hull, range, maximum/minimum, and positivity conclusions are kept separate from two-state or global operator contracts.
5. For the fixed/global-weight shifted-convex specialization, order preservation may be derived from its explicit nonnegative-weight, unit-sum, and permutation-shift hypotheses and the stated termwise-comparison/summation reasoning obligation, rather than assumed as a separate contract; for the broader state-dependent interface, every order-preservation claim names operator-level monotonicity as a separate hypothesis or later scheme-specific obligation.
6. For the fixed/global-weight shifted-convex specialization, two-state \(L^\infty\) nonexpansiveness may be derived from its explicit nonnegative-weight, unit-sum, and permutation-shift hypotheses and the stated direct-difference/sum (or monotonicity-plus-translation) reasoning obligation, rather than assumed as a separate contract; for the broader state-dependent interface, every \(L^\infty\) claim names either monotonicity plus translation equivariance or direct nonexpansiveness as a separate operator-level contract.
7. For the fixed/global-weight shifted-convex specialization, conservation may be derived from its explicit nonnegative-weight, unit-sum, and permutation-shift hypotheses and the stated finite-sum/permutation reasoning obligation, rather than assumed as a separate contract; for the broader state-dependent interface, every conservation claim names direct mass preservation or the induced column-stochastic/bistochastic condition for every input state.
8. All conclusions quantify over the intended states and cells, and no conclusion silently introduces boundary conditions, CFL conditions, or floating-point claims.

R1 is an interface specification for later certificates. Its statement-sign-off boundary ends after
these data, hypotheses, and separately labeled contracts are fixed. CN-00 froze the informal
obligations; CN-02 owns the separately audited Lean realization and must not widen its real-arithmetic
claim boundary to generated C or IEEE-754 execution.
