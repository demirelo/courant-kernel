# R5 minmod fully discrete scheme specification

**Status:** exact R5 v1 declaration bundle proved; all six controlled gates and release-order Lean checks complete; fresh release-only retry approved the repaired release candidate.
The byte-frozen bundle is
[`R5-STATEMENTS-v1.txt`](R5-STATEMENTS-v1.txt), SHA-256
`2c28314c172c64cadeec257112245d6ca5c7b213162b1380ff7f7d606d014a45`. A fresh adversarial
statement audit approved those bytes at `2026-07-21T07:43:01Z`, and the Operator approved the same
digest at `2026-07-21T07:47:44Z`.
**Source boundary:** the minmod DSL and left/right reconstruction are reused from the commit-pinned Lanyon components in [`SOURCE-MAP.md`](SOURCE-MAP.md). The interface flux and forward-Euler update are explicit project choices.

## Grid and minmod slope

Use a periodic real grid with \(N>0\) cells, indices modulo \(N\), cell averages \(u_j\in\mathbb R\), \(dx>0\), and \(dt\ge0\). Define

\[
\operatorname{minmod}(p,q)=\begin{cases}\operatorname{sgn}(p)\min(|p|,|q|),&pq>0,\\0,&pq\le0,\end{cases}
\]

where the sign in the first branch is the common sign of \(p\) and \(q\). The cell slope is

\[
s_j=\operatorname{minmod}(u_j-u_{j-1},u_{j+1}-u_j).
\]

The cell-edge reconstructions are

\[
u_j^L=u_j-\frac{s_j}{2},\qquad u_j^R=u_j+\frac{s_j}{2}.
\]

These are the published left/right reconstruction components, transcribed as real arithmetic. No division by a cell difference is used, so zero differences and extrema are part of the domain.

## Interface states, numerical flux, and update

At interface \(j+1/2\), select the left and right states

\[
q^-_{j+1/2}=u_j^R,\qquad q^+_{j+1/2}=u_{j+1}^L.
\]

Apply the same signed-upwind numerical flux selected in R2:

\[
\widehat F_{j+1/2}=\begin{cases}a q^-_{j+1/2},&a\ge0,\\a q^+_{j+1/2},&a<0.\end{cases}
\]

Freeze the minmod spatial operator separately from this numerical flux:

\[
L_{\mathrm{mm}}(u)_j=-\frac{\widehat F_{j+1/2}-\widehat F_{j-1/2}}{dx}.
\]

Define forward Euler from this spatial operator by

\[
u'_j=u_j+dt\,L_{\mathrm{mm}}(u)_j.
\]

Equivalently, the conservative update is

\[
u'_j=u_j-\frac{dt}{dx}\left(\widehat F_{j+1/2}-\widehat F_{j-1/2}\right).
\]

At \(a=0\), both branches give zero interface flux and the update is the identity. This is a project-selected fully discrete scheme assembled from Lanyon's published minmod reconstruction; it is not claimed to be an exact generated Lanyon solver. The frozen source contains no published simulation driver that fixes this combination of reconstruction, interface flux, and time update.

## Sign-off and stability boundary

Later R5 formalization must check, for both velocity signs, constants, linear data, extrema, zero slopes, \(N=1\), and periodic indexing that:

- the slope uses the two stated one-sided differences in the stated order;
- left/right cell reconstructions and interface states are not swapped;
- the \(a=0\) branch is direct and does not inherit the source wave-family precondition;
- the numerical flux and update use the same sign convention as R2; and
- the real-number domain is not silently replaced by floating-point arithmetic.

CN-00 deliberately froze no CFL constant. CN-06 derives the sufficient restriction below from the
state-dependent Harten coefficients; it does not import the old provisional guess
\(\lambda\le1/2\). SSP-RK2 is not part of this specification; it is a later project extension and
is not published by the frozen repository.

## Derived state-dependent certificate

Write

\[
\Delta_j=u_{j+1}-u_j,
\qquad
r_j=\begin{cases}
0,&\Delta_j=0,\\[2mm]
\dfrac{s_{j+1}-s_j}{2\Delta_j},&\Delta_j\ne0.
\end{cases}
\]

The zero branch is part of the definition rather than a side condition. If \(\Delta_j=0\), both
adjacent minmod slopes are exactly zero. For every state, each of \(s_j\) and \(s_{j+1}\) lies
between \(0\) and the shared difference \(\Delta_j\). Consequently,

\[
-\frac12\le r_j\le\frac12,
\qquad
\frac12\le1+r_j\le\frac32,
\qquad
\frac12\le1-r_j\le\frac32.
\]

Let \(\lambda=|a|dt/dx\). The coefficient witness is indexed by the complete frozen input state:

\[
(C_j,D_j)=
\begin{cases}
(0,\lambda(1+r_j)),&a\ge0,\\
(\lambda(1-r_j),0),&a<0.
\end{cases}
\]

At \(a=0\), \(\lambda=0\), so both coefficients are exactly zero. The realization equalities are

\[
\begin{aligned}
a\ge0:\quad
u'_j&=u_j-\lambda(1+r_{j-1})\Delta_{j-1},\\
a<0:\quad
u'_j&=u_j+\lambda(1-r_j)\Delta_j.
\end{aligned}
\]

Thus `C >= 0` and `D >= 0`, while the active coefficient is at most
\(3\lambda/2\). The CN-06 CFL condition is therefore

\[
dt\ge0,\qquad dx>0,\qquad 3\lambda\le2.
\]

Under this condition, the witness realizes the frozen update and is admissible for the R4 Harten
metatheorem, yielding \(TV(u')\le TV(u)\).

## Exact boundary family

The bound is not labeled sharp from coefficient algebra alone. CN-06 freezes a separate exact
four-cell witness. On the periodic state

\[
u=(0,1,0,-1),
\]

with \(a=1\) and \(dx=1\), the initial variation is \(4\). For \(dt\ge1/2\), direct exact-real
evaluation gives

\[
TV(u')=6dt.
\]

Hence the variation remains \(4\) at \(dt=2/3\) and grows strictly for every \(dt>2/3\). Together
with the universal sufficient theorem, this makes the constant \(2/3\) a proved sharp uniform CFL
boundary for this frozen forward-Euler scheme. This is not a necessity theorem for the Harten
coefficient conditions in general and makes no statement about another reconstruction or time
integrator.

## CN-06 statement sign-off obligations

Before proof search, the reviewer must confirm:

1. all indices remain in the positive periodic `ZMod G.cells` type;
2. the slope arguments are exactly \(u_j-u_{j-1}\) and \(u_{j+1}-u_j\), in that order;
3. the cell and interface reconstructions are not swapped;
4. the signed-upwind flux and conservative difference match the R2 sign convention;
5. both velocity branches and the direct \(a=0\) identity are explicit;
6. the safe slope-jump ratio has an actual zero-difference branch and no theorem assumes a cell
   difference is nonzero;
7. the adjacent-slope bounds really use the same shared interface difference;
8. the positive branch activates only `D = lambda * (1 + r)` and the negative branch activates
   only `C = lambda * (1 - r)`;
9. admissibility uses the derived condition `3 * lambda <= 2`, not the provisional `1/2` bound;
10. realization is universal over every state and cell before invoking the R4 certificate;
11. the four-cell family proves both endpoint equality and strict growth above the boundary; and
12. no source-driver, generated-C, IEEE-754, convergence, accuracy-order, SSP-RK2, diffusion,
    novelty, or broader necessity claim is introduced.

## CN-06 implementation status

All thirty-seven theorem targets and the proof-bearing certificate definition elaborate without
placeholders or project-defined axioms. The six frozen R5 acceptance modules retain their approved
hashes and pass, as does the public axiom audit. Fresh semantic and counterexample/boundary audits
approved the exact proof snapshot. A first independent review found no mathematical or Lean defect
and blocked only a README/CI acceptance-module mismatch. The next review passed the full build and
module matrix and blocked only the failed Luna run lacking a designated primary proof-batch owner.
Both metadata repairs are complete, and the fresh independent retry approved all thirty-seven
statements. All six controlled gates are complete. The separate release-order warning-fatal build
completed 8,568 jobs and all thirty acceptance modules passed. The first release-only audit found
only the now-repaired audit-identity heading; the fresh retry approved the exact repaired snapshot
for PR publication with CI required before merge.

The strict configured Builder pair did not complete: Venice GLM 5.2 was unavailable because no
credential was configured, and GPT-5.6 Luna returned an incomplete four-obligation counterexample
tail after its bounded run. The controller fallback completed the unchanged statement bundle. No
Builder substitution, Builder credit, or Best-of-2 credit is claimed.

## Related diffusion choice

Declare \(D:\mathbb R\) with \(D\ge0\), and define

\[
\mu=\frac{D\,dt}{dx^2}.
\]

The project-selected centered second difference is

\[
\delta_{xx}u_j^n=\frac{u_{j+1}^n-2u_j^n+u_{j-1}^n}{dx^2}.
\]

All spatial indices are interpreted modulo \(N\). The diffusion-only forward-Euler update is

\[
u_j^{n+1}=u_j^n+\mu\left(u_{j+1}^n-2u_j^n+u_{j-1}^n\right).
\]

For R3, use first-order signed upwind on the cell averages together with centered diffusion. Define the first-order upwind spatial operator,

\[
L_{\mathrm{up}}^{(1)}(u)_j=\begin{cases}
-\dfrac{a}{dx}(u_j-u_{j-1}),&a\ge0,\\
-\dfrac{a}{dx}(u_{j+1}-u_j),&a<0,
\end{cases}
\]

the centered diffusion operator,

\[
L_{\mathrm{diff}}(u)_j=D\,\frac{u_{j+1}-2u_j+u_{j-1}}{dx^2},
\]

and their sum as the R3 spatial operator,

\[
L_{\mathrm{R3}}(u)_j=L_{\mathrm{up}}^{(1)}(u)_j+L_{\mathrm{diff}}(u)_j.
\]

Forward Euler from this sum is the complete piecewise update

\[
u_j^{n+1}=\begin{cases}
u_j^n-\frac{a\,dt}{dx}\left(u_j^n-u_{j-1}^n\right)+\mu\left(u_{j+1}^n-2u_j^n+u_{j-1}^n\right),&a\ge0,\\
u_j^n-\frac{a\,dt}{dx}\left(u_{j+1}^n-u_j^n\right)+\mu\left(u_{j+1}^n-2u_j^n+u_{j-1}^n\right),&a<0.
\end{cases}
\]

Here \(j-1,j,j+1\) are taken modulo \(N\). The minmod-reconstructed combined formula is not frozen here and is outside the R3 scheme. This R3 combination is a project choice assembled from the published diffusive-flux component; it carries no claim of matching an upstream driver.
