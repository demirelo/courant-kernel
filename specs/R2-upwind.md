# R2 signed-upwind specification

**Status:** CN-00 statement-ready specification; no Lean theorem statements or proofs are added by this rung.
**Source boundary:** the physical flux and component-level wave/fluctuation evidence are mapped in [`SOURCE-MAP.md`](SOURCE-MAP.md). The interface flux and forward-Euler driver below are project choices reconstructed from those components.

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

At \(a=0\), the interface flux is zero and \(u'_j=u_j\), for every \(dt\ge0\). At \(dt=0\), the update is also the identity. The first-order convex-coefficient condition to be audited in a later rung is \(0\le\nu\le1\); CN-00 does not claim necessity or sharpness for any later minmod bound.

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

## Planned property boundary

The later R2 rung may use the convex identity above to state monotonicity, a discrete maximum principle, positivity, sup-norm nonexpansiveness, and periodic conservation under a sufficient condition \(0\le|a|dt/dx\le1\). Those are future formalization targets, not CN-00 proof results.

Any counterexamples outside that interval must be exact finite-grid examples and must not be described as a general necessity or sharpness result.

The source repository does not publish the complete simulation driver: the pinned generated C locations say `Insert simulation drivers here` and return. Accordingly this specification freezes a mathematical scheme reconstructed from Lanyon's published components, never Lanyon's exact generated solver or end-to-end equivalence.
