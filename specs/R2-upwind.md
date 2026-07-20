# R2 signed-upwind specification

**Status:** CN-03 release candidate. The exact R2 v2 declaration bundle is
[`R2-STATEMENTS-v2.txt`](R2-STATEMENTS-v2.txt), SHA-256
`d89ea98e6ab39cbddfbd59b2f19f1b0b6b7fcb1e6014812f3845c52b5fced606`. Its definitions and
eighteen theorem targets are implemented locally, all six controlled statement-review gates are
complete, and the release-order Lean checks are green; PR CI remains pending.
**Source boundary:** the physical flux and component-level wave/fluctuation evidence are mapped in [`SOURCE-MAP.md`](SOURCE-MAP.md). The interface flux and forward-Euler driver below are project choices reconstructed from those components.

The first generated declaration bundle omitted `Nonempty` from `StencilPoint`, so it could not
instantiate the already-signed R1 `FixedStencil` interface. The adversarial statement audit caught
that interface mismatch before proof search. Version 2 adds only the required derived `Nonempty`
instance and is the Operator-approved statement identity.

## Grid and physical flux

Use a periodic grid with \(N>0\) cells, real cell averages \(u_j\), indices modulo \(N\), \(dx>0\), and \(dt\ge0\). The linear physical flux is \(f(u)=a u\) for real signed velocity \(a\in\mathbb R\). No C or IEEE-754 interpretation is included.

## Signed first-order upwind

For neighboring states at interface \(j+1/2\), the selected numerical flux is

\[
F_{j+1/2}(v)=\begin{cases}a v_j,&a\ge0,\\a v_{j+1},&a<0.\end{cases}
\]

Freeze the signed-upwind spatial operator as the separate object

\[
L_{\mathrm{up}}(u)_j=-\frac{F_{j+1/2}(u)-F_{j-1/2}(u)}{dx}.
\]

Forward Euler is then defined by

\[
u'_j=u_j+dt\,L_{\mathrm{up}}(u)_j.
\]

Equivalently, the fully discrete conservative update is

\[
u'_j=u_j-\frac{dt}{dx}\left(F_{j+1/2}(u)-F_{j-1/2}(u)\right).
\]

Writing \(\nu=|a|dt/dx\), its signed-upwind identity is

\[
u'_j=\begin{cases}(1-\nu)u_j+\nu u_{j-1},&a\ge0,\\(1-\nu)u_j+\nu u_{j+1},&a<0.\end{cases}
\]

At \(a=0\), the interface flux is zero and \(u'_j=u_j\), for every admissible step. At \(dt=0\),
the update is also the identity. Under \(dt\ge0\), \(dx>0\), and \(\nu\le1\), the local Lean
candidate realizes both velocity branches as the signed R1 fixed-stencil contract. The lower bound
\(0\le\nu\) follows from the physical step domain.

## All-\(a\) Rusanov identity

The project records the local Lax--Friedrichs/Rusanov flux for all real \(a\):

\[
F_{\mathrm{Rus}}(v_L,v_R)=\frac12a(v_L+v_R)-\frac12|a|(v_R-v_L).
\]

Splitting on the sign of \(a\) gives

\[
F_{\mathrm{Rus}}(v_L,v_R)=\begin{cases}a v_L,&a\ge0,\\a v_R,&a<0,\end{cases}
\]

including the \(a=0\) case, so it is exactly the selected signed-upwind numerical flux for the linear scalar physical flux.

This all-\(a\) identity is separate from the published wave decomposition. The frozen Lanyon wave family divides by \(|a|\), and its flux-conservation result assumes both wave speeds are nonzero. The source bridge therefore retains \(a\ne0\). The mathematical numerical-flux and stability scheme does not inherit that restriction: \(a=0\) is handled directly as the identity update.

## Certified property boundary

The local R2 candidate proves order preservation, a global range/maximum principle, positivity, and
two-state sup-norm nonexpansiveness under the sufficient CFL condition
\(0\le |a|dt/dx\le1\). It proves periodic mass conservation on the physical step domain alone:
conservation does not require the CFL upper bound. These results are obtained by realizing the
fixed/global-weight R1 interface, not from the broader state-dependent row-stochastic interface.

The two exact counterexamples have deliberately narrow meanings. At \(\nu=2\), a physical
two-cell signed-upwind step breaks the unit range and can create a negative value. At \(\nu=-1\),
an affine coefficient-level extension breaks positivity; this second witness is outside the
physical step domain and is not an executable negative-time-step scheme. Neither theorem claims a
general necessity theorem or a sharp CFL result.

The source repository does not publish the complete simulation driver: the pinned generated C locations say `Insert simulation drivers here` and return. Accordingly this specification freezes a mathematical scheme reconstructed from Lanyon's published components, never Lanyon's exact generated solver or end-to-end equivalence.

All certificates are over exact real arithmetic on a finite periodic grid. They make no C,
IEEE-754, convergence, TVD, or novelty claim.
