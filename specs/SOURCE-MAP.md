# Source map: frozen components and project choices

**Freeze date:** 2026-07-19
**Frozen upstream:** [`lanyonai/AdvectionDiffusion` commit `3d19be11e101121d8187230977f5a5aeba0daefe`](https://github.com/lanyonai/AdvectionDiffusion/tree/3d19be11e101121d8187230977f5a5aeba0daefe)

This map is the source-conformance boundary for Courant Kernel. Repository evidence is linked to the frozen SHA. A mapped component is a published mathematical component, not evidence of a published end-to-end time-stepping driver. The local project uses real-number mathematics only.

The independent rational/binary64 runner reproduces the mapped project definitions but remains
outside the formal source-conformance claim; see `docs/REAL-VS-FLOAT.md`.

## Status vocabulary

The six controlled gates and their evidence requirements are defined in
[`docs/METHODOLOGY.md`](../docs/METHODOLOGY.md). The status labels below describe provenance;
they do not substitute for statement sign-off, Lean elaboration, axiom audit, numerical
reproduction, or release-hygiene evidence.

- **Reused/transcribed:** the local definition follows a named published component.
- **Reconstructed:** the local scheme combines published components with an explicitly documented project choice that is not supplied as a complete upstream driver.
- **Project extension:** a local choice intentionally beyond the frozen repository.
- **Unavailable:** the public source does not supply the requested artifact; no equivalence claim is made.

## R0 certificate bindings

Both R0 bindings use `proofs/linear_advection_1d.lean` at the frozen commit above and blob
`df748b9f7f19c5e66d8ea5f7371ca00609af2ad5`.
The exact signed declarations are in `specs/R0-STATEMENTS-v2.txt`, SHA-256
`bc6e28c790ae1a3b65eca114b4b0326550c8f0d4bad577fb696fdabbf1b9e523`.

| Statement identity | Local declaration | Exact source ranges | Version | Controlled-gate status |
|---|---|---|---:|---|
| `R0-FLUX-FLUCTUATION` | `CourantKernel.Lanyon.LinearAdvection1D.fluxJump_eq_fluctuationSum` | physical flux 24–30; waves 156–172; speeds 240–250; fluctuations 264–278; flux jump/sum 310–332; `xFluxConservative` 340–364 | 1 | all six gate categories complete; release axiom audit rerun after independent review |
| `R0-MINMOD-LINEARITY` | `CourantKernel.Lanyon.LinearAdvection1D.minmod_reconstruction_linearity` | reconstructions 377–403; linearity theorems 429–458 | 1 | all six gate categories complete; release axiom audit rerun after independent review |

`Tests/R0Signatures.lean` pins the component definition bodies and both signed theorem types.

## R1 certificate bindings

R1 is a project-defined formalization interface for classical finite-grid analysis. It is not
transcribed from a complete Lanyon update and therefore has no upstream source-line correspondence.
The exact public declarations are frozen in `specs/R1-STATEMENTS-v2.txt` at SHA-256
`1f37f996142570ba3559fb67950a4ac2c04de2d630be7798574cd01185685dae`.

| Statement identity | Local declarations | Provenance | Version | Controlled-gate status |
|---|---|---|---:|---|
| `SQ-R1-01` | `StateDependentStencil.update_local_range`, `update_global_range`, `update_nonnegative` | Project-defined realization of the classical same-state convex-combination argument in `specs/R1-foundation.md` | 1 | all six gate categories complete; release-order axiom audit rerun after independent review |
| `SQ-R1-02` | `FixedStencil.update_orderPreserving`, `update_translationEquivariant`, `update_supNormNonexpansive`, `update_massPreserving` | Project-defined fixed/global-weight specialization using cyclic shifts as permutations | 1 | all six gate categories complete; release-order axiom audit rerun after independent review |
| `SQ-R1-03` | `GridOperator.supNormNonexpansive_of_orderPreserving_of_translationEquivariant` and the switching negative control | Classical monotone-plus-translation operator argument with a project-defined two-cell boundary witness | 1 | all six gate categories complete; release-order axiom audit rerun after independent review |
| `SQ-R1-04` | `StateDependentStencil.update_eq_coefficientMatrix`, `coefficientMatrix_rowStochastic`, `update_massPreserving_of_inducedColumnStochastic` and the switching negative control | Project-defined induced-matrix interface for the classical bistochastic conservation argument | 1 | all six gate categories complete; release-order axiom audit rerun after independent review |

`Tests/R1Signatures.lean` pins the public R1 definition bodies and all twelve signed theorem types.

## R2 certificate bindings

R2 combines the frozen linear physical-flux and fluctuation components with an explicitly
project-selected signed-upwind numerical flux and forward-Euler periodic update. The latter are
reconstructed because the frozen generated repository has no complete simulation driver. The exact
declaration bundle is frozen in `specs/R2-STATEMENTS-v3.txt` at SHA-256
`2bb83aa1608831fd244a3a28152dce811bb9c41af1c13ad94282f5c8e09f496e`.

| Statement identity | Local declarations | Provenance | Version | Controlled-gate status |
|---|---|---|---:|---|
| `SQ-R2-01` | signed-upwind flux/spatial/update identities, fixed-stencil realizations, zero-parameter cases, stability and conservation certificates, and two narrow counterexamples in `CourantKernel.SignedUpwind` | Project reconstruction from the frozen linear physical-flux component plus the project-selected interface flux and forward-Euler update | bundle v2; one theorem advanced to statement v2 | proved; v2 adds the required `Nonempty StencilPoint` instance |
| `SQ-R2-02` | the all-velocity Rusanov/signed-upwind identities and the bridge to `CourantKernel.Lanyon.LinearAdvection1D` | Exact algebra for the project flux, with source-conformance to the frozen divided-by-`\|a\|` wave/fluctuation component only on its published `a ≠ 0` domain | bundle v2 | all six controlled gates and release-order checks complete; `a = 0` remains in the direct Rusanov/upwind identity and out of the divided bridge |

`Tests/R2Signatures.lean` pins the signed-upwind definition bodies and all eighteen signed theorem
types, including the zero-velocity and negative-control boundaries.

## R3 certificate bindings

R3 combines the already certified reconstructed signed-upwind operator with a centered diffusion
term sourced from the frozen diffusive-flux component. The complete spatial operator and
forward-Euler update remain explicit project choices because the frozen generated repository has
no simulation driver. The exact public declarations are frozen in `specs/R3-STATEMENTS-v2.txt` at
SHA-256 `e0ed8143d0f416c05d3d9103297f65ddafd105b242fb1b0010c53b944caaa054`.

| Statement identity | Local declarations | Provenance | Version | Controlled-gate status |
|---|---|---|---:|---|
| `SQ-R3-01` | exact diffusion and signed combined affine forms, stencil weights, and three fixed-stencil realization theorems in `CourantKernel.AdvectionDiffusion` | Project reconstruction using the R2 signed-upwind update and the frozen Lanyon diffusive-flux component | 1 | all six controlled gate categories complete; release-order axiom audit rerun after final oracle repair |
| `SQ-R3-02` | five zero-parameter update reductions and two CFL reduction equivalences | Direct exact-real algebra for the project-selected definitions | 1 | all six controlled gate categories complete; release-order axiom audit rerun after final oracle repair |
| `SQ-R3-03` | diffusion and combined order, global range, positivity, sup-norm, and mass certificates | Classical fixed-stencil consequences through the R1 interface; conservation uses cyclic-sum algebra without an upper CFL bound | 1 | all six controlled gate categories complete; release-order axiom audit rerun after final oracle repair |
| `SQ-R3-04` | the two exact high-number controls | Project-defined two-cell witnesses that make no general necessity or sharpness claim | 1 | all six controlled gate categories complete; release-order axiom audit rerun after final oracle repair |

## R4 certificate bindings

R4 is a project-defined exact-real formalization of the classical Harten incremental-form
sufficient TVD argument. It certifies the already reconstructed R2/R3 mathematical operators and
does not add an upstream solver-equivalence claim. The exact public declarations are frozen in
`specs/R4-STATEMENTS-v2.txt` at SHA-256
`dcbb020ca0dda15b7f551b58bff1e675adcbd623c9326e01b131a96bff960483`.

| Statement identity | Local declarations | Provenance | Version | Controlled-gate status |
|---|---|---|---:|---|
| `SQ-R4-01` | periodic forward difference, total variation, and cyclic-shift lemmas in `CourantKernel.PeriodicGrid` | Classical exact-real finite-periodic-grid definitions and cyclic finite-sum algebra | 1 | all six controlled gates and release-order checks complete; fresh release-only retry approved the exact staged snapshot |
| `SQ-R4-02` | state-dependent `Coefficients`, `Realizes`, `Admissible`, `Certificate`, and the four incremental TVD targets in `CourantKernel.Harten` | Project-defined generator-facing interface for the classical Harten sufficient condition | 1 | all six controlled gates and release-order checks complete; fresh release-only retry approved the exact staged snapshot |
| `SQ-R4-03` | signed-upwind and combined coefficient witnesses, realizations, admissibility, certificate identities, and TVD results | Exact-real certification of the existing reconstructed R2/R3 operators; no new upstream binding | 1 | all six controlled gates and release-order checks complete; fresh release-only retry approved the exact staged snapshot |
| `SQ-R4-04` | state-dependent switching witness and the exact anti-diffusive inadmissibility, TV-growth, and no-certificate controls | Project-defined positive and negative controls for interface non-vacuity and claim boundaries | 1 | all six controlled gates and release-order checks complete; fresh release-only retry approved the exact staged snapshot |

## R5 certificate bindings

R5 reuses the frozen Lanyon minmod and left/right reconstruction components and applies them inside
the explicitly project-selected signed-upwind interface composition and forward-Euler update. The
exact public declarations are frozen in `specs/R5-STATEMENTS-v2.txt` at SHA-256
`bdfb10c8774c122c292f451ae21d8b1c13884e6202babaddb938f10cbdde0e55`.

| Statement identity | Local declarations | Provenance | Version | Controlled-gate status |
|---|---|---|---:|---|
| `SQ-R5-01` | reconstruction, interface-state, flux, update-branch, and zero/constant-state theorems in `CourantKernel.Minmod` | Published minmod/reconstruction components embedded in the reconstructed project-selected interface flux and time update | 1 | all six controlled gates and release-order checks complete; fresh release-only retry approved the repaired snapshot |
| `SQ-R5-02` | source-minmod, slope, safe-ratio, and factor theorems | Exact-real limiter algebra for the frozen source definition, including the genuine zero-difference branch | 1 | all six controlled gates and release-order checks complete; fresh release-only retry approved the repaired snapshot |
| `SQ-R5-03` | state-dependent coefficients, realization, admissibility, certificate/TVD results, and four-cell boundary family | Project-defined Harten witness for the reconstructed update; exact four-cell boundary control supports sharpness only for this scheme's uniform CFL constant | 1 | all six controlled gates and release-order checks complete; fresh release-only retry approved the repaired snapshot |
| `R5-MASS-EXTENSION` | `CourantKernel.Minmod.update_massPreserving` | Periodic flux-difference conservation of the reconstructed minmod update | Project extension | all six controlled gates and release-order checks complete; outside the signed R5 bundle; no additional CFL upper bound is used |

## R6 certificate bindings

R6 is a project extension: the continuous exact-real advection problem, its periodic sampling,
the local truncation identity, and the error-accumulation argument are explicit project
constructions with no upstream driver. It reuses the already-certified R2 signed-upwind
stability contract `SignedUpwind.update_supNormNonexpansive` for the stability half of the
Lax-equivalence argument. The exact public declarations are frozen in
`specs/R6-STATEMENTS-v1.txt` at SHA-256
`0b3fd87dc3e4dac9fac47b9caae869efb571ac9573dcd14a173aaf3727591fd7`.

| Statement identity | Local declaration | Provenance | Version | Controlled-gate status |
|---|---|---|---:|---|
| `SQ-R6-01` | `sample_shift` | Project-defined periodic-sampling identity: an index shift equals a `Δx` shift of the continuous argument | 1 | all six controlled gates and release-order checks complete |
| `SQ-R6-02` | `update_exactState_apply` | Project-defined shifted-sample form of one upwind step on sampled exact data | 1 | all six controlled gates and release-order checks complete |
| `SQ-R6-03` | `courant_mul_dx` | Direct exact-real algebra, `ν·Δx = a·Δt` at `a > 0` | 1 | all six controlled gates and release-order checks complete |
| `SQ-R6-04` | `truncation_apply` | Project-defined shifted-difference form of the local truncation error | 1 | all six controlled gates and release-order checks complete |
| `SQ-R6-05` | `remainder_bound` | Classical Taylor-remainder argument, proved with constant `M` (not the sharp `M/2`) | 1 | all six controlled gates and release-order checks complete |
| `SQ-R6-06` | `truncation_supNorm_le` | Project assembly of the Taylor remainder bound into a second-order local truncation ceiling | 1 | all six controlled gates and release-order checks complete |
| `SQ-R6-07` | `error_supNorm_le` | Project error-accumulation induction, reusing the R2 `update_supNormNonexpansive` stability contract | 1 | all six controlled gates and release-order checks complete |
| `SQ-R6-08` | `upwind_global_error_bound` | Direct exact-real algebra rewriting the accumulated bound with an explicit constant | 1 | all six controlled gates and release-order checks complete |
| `SQ-R6-09` | `upwind_convergence` | Classical continuity-of-a-linear-map argument giving the `Δx → 0⁺` corollary at fixed final time | 1 | all six controlled gates and release-order checks complete |

`Tests/R6Signatures.lean` pins the four R6 definition bodies and all nine signed theorem types.

## R7 certificate bindings

R7 is a project extension: it extends R6's `a > 0` convergence argument to `a < 0` by mirroring
the sampling-shift, truncation, and error-accumulation halves on the right-shift upwind stencil,
then unifies both signed branches into a single `a ≠ 0` first-order global error bound. It
introduces no new definitions — it reuses the R6 definitions (`samplePoint`, `exactState`,
`numericalState`, `truncation`) verbatim — and reuses the already-certified R2 stability contract
`SignedUpwind.update_supNormNonexpansive` and the R6 Taylor bound `remainder_bound` (frozen and
direction-agnostic) rather than reproving either. The exact public declarations are frozen in
`specs/R7-STATEMENTS-v1.txt` at SHA-256
`9a7c0667f56bbcbba5cc827512adb4dd6e7a5811d323a256b842be8fadae2b39`.

| Statement identity | Local declaration | Provenance | Version | Controlled-gate status |
|---|---|---|---:|---|
| `SQ-R7-01` | `sample_shift_succ` | Project-defined periodic-sampling identity for the `+1` (right-shift) direction, mirroring R6's `sample_shift` | 1 | all six controlled gates and release-order checks complete |
| `SQ-R7-02` | `update_exactState_apply_neg` | Project-defined shifted-sample form of one upwind step on sampled exact data, `a < 0` | 1 | all six controlled gates and release-order checks complete |
| `SQ-R7-03` | `courant_mul_dx_neg` | Direct exact-real algebra, `ν·Δx = -(a·Δt)` at `a < 0` | 1 | all six controlled gates and release-order checks complete |
| `SQ-R7-04` | `truncation_apply_neg` | Project-defined shifted-difference form of the local truncation error, `a < 0` | 1 | all six controlled gates and release-order checks complete |
| `SQ-R7-05` | `truncation_supNorm_le_neg` | Project assembly reusing the frozen direction-agnostic R6 Taylor remainder bound (`remainder_bound`) for the `a < 0` stencil | 1 | all six controlled gates and release-order checks complete |
| `SQ-R7-06` | `error_supNorm_le_neg` | Project error-accumulation induction for `a < 0`, reusing the R2 `update_supNormNonexpansive` stability contract | 1 | all six controlled gates and release-order checks complete |
| `SQ-R7-07` | `upwind_global_error_bound_neg` | Direct exact-real algebra rewriting the accumulated `a < 0` bound with an explicit `\|a\|` constant | 1 | all six controlled gates and release-order checks complete |
| `SQ-R7-08` | `upwind_global_error_bound_general` | Unifies the `a > 0` (R6) and `a < 0` (R7) branches into a single `a ≠ 0` bound by case split on sign | 1 | all six controlled gates and release-order checks complete |
| `SQ-R7-09` | `upwind_convergence_general` | Classical continuity-of-a-linear-map argument giving the unified `Δx → 0⁺` corollary at fixed final time | 1 | all six controlled gates and release-order checks complete |

`Tests/R7Signatures.lean` pins all nine R7 signed theorem types; R7 introduces no new
definitions to pin. R7 **subsumes** R6-CONVERGENCE's `a > 0` result: the unified
`upwind_global_error_bound_general` covers every nonzero velocity with the same explicit
constant, stated with `|a|`.

## Component matrix

| Component | Commit-pinned evidence | Local mathematical use | Status | Boundary or open issue |
|---|---|---|---|---|
| Linear-advection physical flux | [`proofs/linear_advection_1d.lean`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/proofs/linear_advection_1d.lean), `xFluxExprs`; generated component in [`implementations/linear_advection_1d.c`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/implementations/linear_advection_1d.c) | Physical flux \(f(u)=a u\) | Reused/transcribed | This is a component definition, not a complete solver. |
| Lax--Friedrichs wave family | [`specifications/linear_advection_1d.rkt`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/specifications/linear_advection_1d.rkt); [`proofs/linear_advection_1d.lean`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/proofs/linear_advection_1d.lean), `xWaveFamilyExprs` and `xSpeedFamilyExprs` | Published wave/speed decomposition used for the component-level bridge | Reused/transcribed with precondition | The published family divides by \(\lvert a\rvert\); retain \(a\ne0\) for this decomposition and its flux-conservation result. |
| Left/right fluctuations | [`proofs/linear_advection_1d.lean`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/proofs/linear_advection_1d.lean) | Component-level fluctuation expressions and their algebraic relation to flux jumps | Reused/transcribed | No time update or grid-driver semantics are inferred. |
| Flux-conservative component property | [`proofs/linear_advection_1d.lean`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/proofs/linear_advection_1d.lean), `xFluxConservative` | `CourantKernel.Lanyon.LinearAdvection1D.fluxJump_eq_fluctuationSum` | Reused/transcribed and re-proved in R0 | It retains the published nonzero-speed domain and does not establish conservation of a fully discrete periodic update. |
| Minmod DSL | [`specifications/linear_advection_1d.rkt`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/specifications/linear_advection_1d.rkt) | Published minmod operator and reconstruction intent | Reused/transcribed | The interface flux and time integrator are not fixed by this DSL alone. |
| Minmod left/right reconstructions | [`proofs/linear_advection_1d.lean`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/proofs/linear_advection_1d.lean) | \(u_j^L=u_j-s_j/2\), \(u_j^R=u_j+s_j/2\), with the published minmod slope | Reused/transcribed | The fully discrete interface update below is a project reconstruction. |
| Complete project-selected reconstructed minmod scheme | Published minmod DSL in [`specifications/linear_advection_1d.rkt`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/specifications/linear_advection_1d.rkt); published left/right reconstructions in [`proofs/linear_advection_1d.lean`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/proofs/linear_advection_1d.lean); exact frozen empty-driver evidence is [`implementations/linear_advection_1d.c#L434-L440`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/implementations/linear_advection_1d.c#L434-L440) | With \(s_j=\operatorname{minmod}(u_j-u_{j-1},u_{j+1}-u_j)\), \(u_j^L=u_j-s_j/2\), and \(u_j^R=u_j+s_j/2\), set \(q^-_{j+1/2}=u_j^R\) and \(q^+_{j+1/2}=u_{j+1}^L\); apply signed-upwind numerical flux on those states, \(F^{\mathrm{mm}}_{j+1/2}=a q^-_{j+1/2}\) for \(a\ge0\), otherwise \(a q^+_{j+1/2}\); use the minmod spatial operator \(\mathcal L_j^{\mathrm{mm}}=-(F^{\mathrm{mm}}_{j+1/2}-F^{\mathrm{mm}}_{j-1/2})/dx\); and advance by the forward-Euler conservative update \(u_j^{n+1}=u_j^n+dt\,\mathcal L_j^{\mathrm{mm}}=u_j^n-\frac{dt}{dx}(F^{\mathrm{mm}}_{j+1/2}-F^{\mathrm{mm}}_{j-1/2})\) | Reconstructed | Interface-state composition, numerical flux, time integrator, CFL theorem, and end-to-end driver match are not supplied upstream. |
| Minmod linearity preservation | [`proofs/linear_advection_1d.lean`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/proofs/linear_advection_1d.lean) | `CourantKernel.Lanyon.LinearAdvection1D.minmod_reconstruction_linearity` | Reused/transcribed and re-proved in R0 | Component-level reconstruction identity only; no fully discrete minmod property is inferred. |
| Advection--diffusion physical flux | [`proofs/advection_diffusion_iso_1d.lean`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/proofs/advection_diffusion_iso_1d.lean), `xFluxExprs`; generated component in [`implementations/advection_diffusion_iso_1d.c`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/implementations/advection_diffusion_iso_1d.c) | Linear advective physical flux | Reused/transcribed | The generated component does not supply a published update driver. |
| Diffusive flux | [`proofs/advection_diffusion_iso_1d.lean`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/proofs/advection_diffusion_iso_1d.lean), `xDiffusiveFluxExprs`; generated component in [`implementations/advection_diffusion_iso_1d.c`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/implementations/advection_diffusion_iso_1d.c) | Source for the centered diffusive contribution used by the project choice | Reused/transcribed into a reconstructed update | No upstream end-to-end equivalence is claimed. |
| Generated linear-advection C component | [`implementations/linear_advection_1d.c`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/implementations/linear_advection_1d.c) | Source evidence for generated physical/reconstruction/fluctuation code | Reused only as component evidence | C/IEEE-754 correspondence is unavailable in v1. |
| Generated advection--diffusion C component | [`implementations/advection_diffusion_iso_1d.c`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/implementations/advection_diffusion_iso_1d.c) | Source evidence for generated advective/diffusive code | Reused only as component evidence | C/IEEE-754 correspondence is unavailable in v1. |
| Linear-advection simulation driver | [`implementations/linear_advection_1d.c#L434-L440`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/implementations/linear_advection_1d.c#L434-L440) | None | Unavailable | `main` says `Insert simulation drivers here` and returns. |
| Advection--diffusion simulation driver | [`implementations/advection_diffusion_iso_1d.c#L515-L521`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/implementations/advection_diffusion_iso_1d.c#L515-L521) | None | Unavailable | `main` says `Insert simulation drivers here` and returns. |
| Signed-upwind numerical flux | Published physical-flux source [`proofs/linear_advection_1d.lean`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/proofs/linear_advection_1d.lean), `xFluxExprs`; the frozen linear-advection implementation has an empty simulation driver at [`implementations/linear_advection_1d.c#L434-L440`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/implementations/linear_advection_1d.c#L434-L440) | \(F_{j+1/2}=a u_j\) for \(a\ge0\), otherwise \(a u_{j+1}\) | Reconstructed | Explicit project choice; not “Lanyon's exact generated solver.” |
| All-\(a\) Rusanov identity | Physical-flux source [`proofs/linear_advection_1d.lean`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/proofs/linear_advection_1d.lean), `xFluxExprs`; the frozen linear-advection implementation has an empty simulation driver at [`implementations/linear_advection_1d.c#L434-L440`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/implementations/linear_advection_1d.c#L434-L440) | \(F_R(v_L,v_R)=\tfrac12a(v_L+v_R)-\tfrac12\lvert a\rvert(v_R-v_L)\), equal to signed upwind for every real \(a\) | Reconstructed | The algebraic identity includes \(a=0\); it is distinct from the published wave decomposition. |
| Forward-Euler conservative update | The frozen implementations expose no simulation driver at [`implementations/linear_advection_1d.c#L434-L440`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/implementations/linear_advection_1d.c#L434-L440) and [`implementations/advection_diffusion_iso_1d.c#L515-L521`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/implementations/advection_diffusion_iso_1d.c#L515-L521) | \(u'_j=u_j-(dt/dx)(F_{j+1/2}-F_{j-1/2})\) | Reconstructed | Project-selected time update; no upstream driver match is claimed. |
| Centered diffusion update | Diffusive-flux source [`proofs/advection_diffusion_iso_1d.lean`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/proofs/advection_diffusion_iso_1d.lean), `xDiffusiveFluxExprs`; the frozen advection--diffusion implementation has an empty simulation driver at [`implementations/advection_diffusion_iso_1d.c#L515-L521`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/implementations/advection_diffusion_iso_1d.c#L515-L521) | \(D\,dt/dx^2\,(u_{j+1}-2u_j+u_{j-1})\) in the forward-Euler update | Reconstructed | Project choice for the later R3 rung. |
| Combined advection--diffusion update | Advective source [`proofs/linear_advection_1d.lean`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/proofs/linear_advection_1d.lean), `xFluxExprs`; diffusive source [`proofs/advection_diffusion_iso_1d.lean`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/proofs/advection_diffusion_iso_1d.lean), `xDiffusiveFluxExprs`; the frozen implementations have empty simulation drivers at [`implementations/linear_advection_1d.c#L434-L440`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/implementations/linear_advection_1d.c#L434-L440) and [`implementations/advection_diffusion_iso_1d.c#L515-L521`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/implementations/advection_diffusion_iso_1d.c#L515-L521) | Signed-upwind advection plus centered second-difference diffusion | Reconstructed | Project choice; no upstream-driver equivalence. |
| SSP-RK2 | The frozen implementations have empty simulation drivers at [`implementations/linear_advection_1d.c#L434-L440`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/implementations/linear_advection_1d.c#L434-L440) and [`implementations/advection_diffusion_iso_1d.c#L515-L521`](https://github.com/lanyonai/AdvectionDiffusion/blob/3d19be11e101121d8187230977f5a5aeba0daefe/implementations/advection_diffusion_iso_1d.c#L515-L521) | Later two-stage project extension | Project extension | Not published by the frozen repository and not formalized here. |

The hosted [July 2026 research note](https://lanyon.ai/research/advection-diffusion/) is descriptive context only. Its semantic intent is not treated as a guarantee of source semantics, and hosted `/simulate` behavior is not used as evidence that the public empty drivers implement the local scheme.

## Frozen common conventions

The project uses a periodic grid with \(N>0\) cells, real cell averages \(u_j\), indices modulo \(N\), \(dx>0\), and \(dt\ge0\). All displayed formulas are over the real numbers. The local numerical flux, interface states, spatial operator, and forward-Euler update are separate objects.

For signed upwind, define

\[
F_{j+1/2}(v)=\begin{cases}a v_j,&a\ge0,\\a v_{j+1},&a<0,\end{cases}\qquad v'_j=v_j-\frac{dt}{dx}(F_{j+1/2}-F_{j-1/2}).
\]

At \(a=0\) every numerical flux is zero and the update is the identity.

For the selected minmod reconstruction, let

\[
s_j=\operatorname{minmod}(u_j-u_{j-1},u_{j+1}-u_j),\quad u_j^L=u_j-s_j/2,\quad u_j^R=u_j+s_j/2,
\]
\[
q^-_{j+1/2}=u_j^R,\qquad q^+_{j+1/2}=u_{j+1}^L,
\]

and apply the same signed-upwind numerical flux to \(q^-_{j+1/2},q^+_{j+1/2}\) before the same forward-Euler conservative update. This is a project-selected fully discrete scheme assembled from the published reconstruction.

The centered second difference is

\[
\delta_{xx}u_j=\frac{u_{j+1}-2u_j+u_{j-1}}{dx^2}.
\]

The combined project update adds \(D\,dt\,\delta_{xx}u_j\) to the signed-upwind forward-Euler update. No upstream-driver match is asserted for this choice.

## R8 — floating-point bridge (project extension)

R8 (`CourantKernel/FloatBridge.lean`) is a project extension with **no upstream-driver match**.
It introduces an abstract `RoundingModel` (Higham's `(1+δ)` relative-error model over `ℝ`) and
proves a conditional one-step forward rounding-error bound for the signed-upwind update:
`|flUpdate − SignedUpwind.update| ≤ γ₂(u)·‖v‖∞` (prepared weights) or `γ₃(u)·‖v‖∞` (runtime
`1−ν`). The rounding model is **assumed**, not reconstructed from any published component and not
a theorem about a concrete float type; no correspondence with the frozen Lanyon C components,
IEEE-754, or Lean's native `Float` is asserted. See `docs/REAL-VS-FLOAT.md`.

## R9 — multi-step floating-point bridge (project extension)

R9 (`CourantKernel/FloatBridgeMultiStep.lean`) is a project extension with **no upstream-driver
match**. It builds on R8 + R2: it composes the R8 conditional one-step rounding bound
(`flUpdate_error_le_update`) with the R2 exact-real stability contracts
(`update_supNormNonexpansive`, `update_global_range`) to accumulate the one-step error over `n`
steps, adding no new numerical-analysis mathematics. Under the same assumed binary64 `(1+δ)` model
(`RoundingModel`; the theorem hypothesizes `2u < 1`, as R8's headline already did), for `a > 0` and `ν = courant a dt dx`, the iterated
trajectory satisfies
`‖(flUpdate)^[n] v₀ − (update)^[n] v₀‖∞ ≤ ((1 + γ₂(u))ⁿ − 1)·‖v₀‖∞ ≈ n·γ₂(u)·‖v₀‖∞`. The rounding
model remains **assumed**, not reconstructed from any published component and not a theorem about a
concrete float type; the bound is **conditional** and computed-vs-exact-scheme (not
computed-vs-true-PDE). No correspondence with the frozen Lanyon C components, IEEE-754, or Lean's
native `Float` is asserted. See `docs/REAL-VS-FLOAT.md`.

## R10 · Error propagation and grid refinement

This project extension uses R2 stability, R6/R7 periodic sampling and R9
rounding. It adds no upstream components or driver equivalence claims.
[The specification](R10-refinement.md) describes the proof and its limits.
The SHA-256 digest of [the statement bundle](R10-STATEMENTS-v1.txt) is
`5c60c374b31ba34dd8ef2d389539b6a85cf4103dc6b1bb99c54e4e1ac860026a`.

## R11 · Executable verification framework

This project extension adds rational periodic stencils, unsplit 2D and 3D
transport, frozen convolutional layers and a finite binary64 trace checker.
The reference loop in `tools/trace64.c` belongs to this project. R11 makes
no claim about a Lanyon driver or the correctness of a compiler.
The [guide](../docs/FRAMEWORK.md) describes the supported inputs.
The SHA-256 digest of [the statements](R11-STATEMENTS-v1.txt) is
`a7c257bf0e56b6bd3cede6873583c9a5bc948ccfbfdcf335369c5a27acfcd1d8`.

## R12 · Centered 2D advection and diffusion

CK specifies the shared-face rule and time driver in [the solver guide](../docs/AD2.md).
The [contract](R12-STATEMENTS-v1.txt) pins exact rational theorems.
The external [Lanyon FV file](https://github.com/lanyonai/AdvectionDiffusion/blob/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations/advection_diffusion_iso_2d.c)
supplies face averages, gradients, physical and diffusive fluxes and the
separate limiter example. The [comparison driver](../benchmarks/ad2/adapter.c)
belongs to CK. The Lean theorems make no claim about the external source,
the C compiler or the minmod comparison.

## R13 · Fourier synthesis

The [exact transform](../CourantKernel/Spectral.lean) uses Mathlib's
`AddChar.sum_apply_eq_ite` in `Analysis.Fourier.FiniteAbelian.PontryaginDuality`
and the R12 centered flux identity. The [native transform](../solver/ck_synth.c)
and the [selection rule](../docs/SYNTH-PRD.md) belong to CK.
[The comparison](../benchmarks/synthesis/compare.c) uses the R12 pinned
Lanyon functions through the matched builder. The powered algorithm is
available to both coefficient sources. The proof covers the exact centered
operator and makes no claim about Lanyon software conformance.
The [statement digest](R13-STATEMENTS-v1.txt) is
`037f84bcd02c8b0c3ee91738fb253cec24e67ab01b2ca3a1b2b48af00c26d7be`.
