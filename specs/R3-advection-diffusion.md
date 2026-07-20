# R3 diffusion and combined advection-diffusion specification

**Status:** CN-04 release candidate. The exact R3 v1 declaration
bundle is [`R3-STATEMENTS-v1.txt`](R3-STATEMENTS-v1.txt), SHA-256
`b1930a6cf03262edd586ac2f60cc8961edd7497dd5d47b568b0ed4333c330d5b`. The Operator approved these
exact bytes, a fresh adversarial statement audit accepted the same digest before proof search, and
all 28 theorem targets are implemented locally without placeholders. Independent proof-review
gates and PR CI still control release.

**Dependencies:** the merged R1 fixed/global-weight stencil interface and the merged R2 signed
upwind update. The physical-flux and diffusive-flux source fragments, together with the absence of
an upstream simulation driver, are frozen in [`SOURCE-MAP.md`](SOURCE-MAP.md).

## Source and claim boundary

The centered second difference and the combined forward-Euler update are reconstructed project
choices. The frozen Lanyon repository publishes advective and diffusive components but no complete
time-stepping driver. CN-04 therefore proves properties of the explicitly specified mathematical
updates below, not equivalence to an upstream generated solver.

All results use exact real arithmetic on a finite periodic grid with a positive cell count. The
artifact makes no C, IEEE-754, TVD, convergence, accuracy-order, CFL-sharpness, or novelty claim.
The classical coefficient calculations are an engineering instantiation of the already-certified
R1 interface.

## Parameters and physical step domain

Let (a,D,dt,dx\in\mathbb R), with the physical step domain

\[
dt\ge 0,\qquad dx>0.
\]

Define the nonnegative signed-advection Courant number and diffusion number by

\[
\lambda=\frac{|a|dt}{dx},\qquad
\mu=\frac{Ddt}{dx^2}.
\]

The signed bundle constrains the actual update coefficient (mu), rather than adding a separate
global hypothesis (D\ge0). When (dt>0) and (dx>0), (mu\ge0) implies (D\ge0); when
(dt=0), every update is the identity regardless of (D). This keeps the identity boundary free
of an irrelevant diffusivity-sign restriction.

## Centered diffusion

The reconstructed diffusion spatial operator and forward-Euler update are

\[
L_D(u)_j=
D\frac{u_{j+1}-2u_j+u_{j-1}}{dx^2},
\qquad
U_D(u)_j=u_j+dt\,L_D(u)_j.
\]

Equivalently,

\[
U_D(u)_j=
\mu u_{j-1}+(1-2\mu)u_j+\mu u_{j+1}.
\]

The sufficient diffusion CFL condition is

\[
\mu\ge0,\qquad 2\mu\le1,
\]

together with the physical step domain. Under it, the three coefficients form a fixed,
state-independent, output-cell-independent convex stencil on the cyclic shifts (-1,0,+1).

## Combined signed upwind and centered diffusion

The project-selected combined spatial operator and forward-Euler update are

\[
L_{a,D}=L_{\mathrm{up}}+L_D,
\qquad
U_{a,D}(u)_j=u_j+dt\,L_{a,D}(u)_j.
\]

For (a\ge0), the exact three-point form is

\[
U_{a,D}(u)_j=
(\lambda+\mu)u_{j-1}
+(1-\lambda-2\mu)u_j
+\mu u_{j+1}.
\]

For (a<0), it is

\[
U_{a,D}(u)_j=
\mu u_{j-1}
+(1-\lambda-2\mu)u_j
+(\lambda+\mu)u_{j+1}.
\]

The sufficient combined CFL condition is

\[
\mu\ge0,\qquad \lambda+2\mu\le1,
\]

together with the physical step domain. The sign split changes only which neighboring shift owns
the upwind contribution. Both branches use the same fixed three-point shift family.

## Certified property boundary

The v1 bundle requires exact realization of the diffusion and both combined branches as R1
`FixedStencil` values. Through that explicit fixed/global-weight specialization it targets:

- order preservation;
- the same-state global range or maximum/minimum principle;
- positivity preservation;
- two-state finite-grid sup-norm nonexpansiveness; and
- periodic mass conservation.

The range and positivity conclusions may be transported through the fixed stencil's conversion to
the broad state-dependent interface. Order, sup-norm, and mass conclusions come only from the
fixed/global-weight contract; they are not attributed to row-stochastic state-dependent weights in
general.

Mass preservation is stated on the physical step domain alone. It has no diffusion or combined CFL
upper bound and no sign restriction on (D), because the cyclic second difference has zero total
mass algebraically. The bundle also freezes the exact degeneracies

\[
U_D\big|_{D=0}=\mathrm{id},\qquad
U_{a,D}\big|_{D=0}=U_{\mathrm{up}},\qquad
U_{a,D}\big|_{a=0}=U_D,
\]

and both zero-time identity cases. The combined CFL reduces exactly to the R2 CFL at (D=0) and
to the diffusion CFL at (a=0).

## Boundary and non-vacuity evidence

Acceptance must exercise diffusion-only steps, both velocity signs, (D=0), (a=0), zero time,
one-cell cyclic collapse, constant states, and the coefficient endpoints
(2\mu=1) and (lambda+2\mu=1). It must separately exercise positivity, range, sup-norm, and mass
contracts.

Two signed two-cell controls deliberately make only point claims:

- at (mu=1), the diffusion update maps a unit-range nonnegative state to (-1); and
- at (lambda+2\mu=3) with (a=D=dt=dx=1), the mixed update maps the same state to (-2).

These witnesses show failure at the named values outside the sufficient interval. They do not prove
necessity or sharpness of the complete CFL boundary.

## Statement sign-off obligations

Before proof search, the reviewer must confirm:

1. all index arithmetic is cyclic on a positive finite grid;
2. the centered second difference has the exact (+1,-2,+1) signs and (dx^2) denominator;
3. the combined update adds diffusion to one signed-upwind step without duplicating the center
   state;
4. the (a\ge0) branch places (lambda+\mu) at (j-1), while the (a<0) branch places it at
   (j+1);
5. every fixed stencil has nonnegative weights summing to one under precisely its stated CFL;
6. (D=0), (a=0), and (dt=0) degeneracies agree with the definitions;
7. conservation carries only the physical step domain, not a CFL upper bound;
8. the two exact counterexamples do not imply general CFL necessity or sharpness; and
9. no source, generated-code, floating-point, TVD, convergence, or novelty claim exceeds this
   document.
