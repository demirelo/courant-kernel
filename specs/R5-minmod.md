# R5 minmod fully discrete scheme specification

**Status:** CN-00 statement-ready specification; no Lean theorem statements or proofs are added by this rung.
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

CN-00 deliberately freezes **no CFL constant** for this minmod scheme and makes **no sharpness claim**. Any later sufficient restriction must be derived and recorded with its hypotheses. SSP-RK2 is not part of this specification; it is a later project extension and is not published by the frozen repository.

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
