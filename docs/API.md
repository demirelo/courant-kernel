# API overview

This is a map of Courant Kernel's public Lean surface: what to build on, what each scheme
module exports as its entry point and main theorem, and what is internal proof machinery.
Everything below lives in the `CourantKernel` namespace. Cross-references point into
[`docs/THEOREM-INVENTORY.md`](THEOREM-INVENTORY.md), which is the statement-level source of
truth for hypotheses, signed bundles, and claim boundaries.

## R11 framework entry points

Import `CourantKernel` or the indicated modules. Use the
[framework guide](FRAMEWORK.md) for executable inputs and the
[statement bundle](../specs/R11-STATEMENTS-v1.txt) for all 42 signatures.

| Module | Entry points | Check |
|---|---|---|
| `Stencil` | `step`, `stepVector`, `run`, `rowMajor2D`, `rowMajor3D` | `run_get` connects stored values to iterated steps. `signedUpwindTaps_cast` connects to 1D real transport. |
| `Transport` | `upwind2D`, `upwind3D` | `*_formula` gives flux balance. `*_valid_iff` and `*_physical_valid_iff` state the CFL conditions. |
| `Surrogate` | `Layer`, `predict`, `evaluate` | `evaluate_get`, `predict_stable`, range and mass theorems, `rollout_error` |
| `Binary64` | `units`, `rounds`, `check` | Finite encoding and rounding checks for recorded terms |
| `Binary64Bounds` | `rounds_nearest`, `rounds_local_error` in `Binary64` | Optimality among finite candidates, sign and even ties |
| `Trace` | `check_nearest`, `trace_error_le` in `Binary64` | Operation-by-operation correctness and a bound against the rational stencil |

## Layer diagram

`CourantKernel/Grid.lean` is the spine every other module builds on. The scheme layers sit on
top of it (and, where noted, on top of each other); the audit infrastructure sits over the
whole stack.

```
                     CourantKernel/Grid.lean  (spine)
                     PeriodicGrid, GridOperator, property predicates
                                   |
                     CourantKernel/ConvexUpdate.lean
                     StateDependentStencil, FixedStencil
                                   |
                     CourantKernel/Upwind.lean            <-- CourantKernel/Lanyon/LinearAdvection1D.lean
                     SignedUpwind.update                       (frozen source calibration)
                                   |
                     CourantKernel/AdvectionDiffusion.lean
                     AdvectionDiffusion.diffusionUpdate,
                     AdvectionDiffusion.combinedUpdate
                                   |
                     CourantKernel/Harten.lean              <-- CourantKernel/Lanyon/LinearAdvection1D.lean
                     Harten.Certificate, Harten.TVD              (minmod slope, used by Minmod below)
                                   |
                     CourantKernel/Minmod.lean
                     Minmod.update
                                   |
                     CourantKernel/Convergence.lean         <-- CourantKernel/Upwind.lean
                     Upwind1DConvergence.upwind_global_error_bound   (reuses R2 stability contract)
                                   |
                     CourantKernel/ConvergenceSigned.lean    <-- CourantKernel/Convergence.lean
                     Upwind1DConvergence.upwind_global_error_bound_general   (reuses R6 + R2)
                                   |
                     CourantKernel/FloatBridge.lean          <-- CourantKernel/Upwind.lean
                     FloatBridge.flUpdate_error_le_update   (conditional one-step rounding bound)
                                   |
                     CourantKernel/FloatBridgeMultiStep.lean  <-- CourantKernel/FloatBridge.lean
                     FloatBridge.flUpdate_iterate_error_le  (conditional n-step rounding bound)
                                   |
                     CourantKernel/AxiomAudit.lean  (audit infrastructure — spans every module above)
```

`CourantKernel/Lanyon/LinearAdvection1D.lean` supplies frozen, source-calibrated components
(physical flux, waves, fluctuations, minmod, reconstructions) that `Upwind.lean` and
`Minmod.lean` build their schemes from; it is not itself a scheme layer.
`CourantKernel/AxiomAudit.lean` imports every module above and checks the axiom footprint of
their signed public theorems — it is audit infrastructure, not a scheme.

## Stable public surface

### `Grid.lean` — the spine

| Declaration | Role |
|---|---|
| `PeriodicGrid` | Finite periodic grid (`cells : ℕ`, `positive : 0 < cells`) |
| `PeriodicGrid.Cell` | Cell index type (`ZMod G.cells`) |
| `PeriodicGrid.State` | Real-valued cell averages (`Cell G → ℝ`) |
| `GridOperator` | A one-step operator on grid states |
| `GridOperator.OrderPreserving` | Coordinatewise monotonicity predicate |
| `GridOperator.TranslationEquivariant` | Constant-addition equivariance predicate |
| `GridOperator.SupNormNonexpansive` | Two-state sup-norm nonexpansiveness predicate |
| `GridOperator.MassPreserving` | Periodic discrete mass preservation predicate |
| `GridOperator.supNormNonexpansive_of_orderPreserving_of_translationEquivariant` | **Main theorem**: order-preserving + translation-equivariant ⇒ sup-norm nonexpansive |

Inventory: **R1-FOUNDATION v1**.

### `ConvexUpdate.lean` — row-stochastic shifted stencils

| Declaration | Role |
|---|---|
| `StateDependentStencil.update` | Entry point: apply a state-dependent row-stochastic stencil |
| `FixedStencil.update` | Entry point: apply a fixed-weight row-stochastic stencil |
| `FixedStencil.update_orderPreserving` | Main theorem: order preservation |
| `FixedStencil.update_translationEquivariant` | Main theorem: translation equivariance |
| `FixedStencil.update_supNormNonexpansive` | Main theorem: sup-norm nonexpansiveness (via the `Grid.lean` composition theorem) |
| `FixedStencil.update_massPreserving` | Main theorem: mass preservation |
| `StateDependentStencil.update_massPreserving_of_inducedColumnStochastic` | Main theorem: mass preservation under induced column stochasticity |

Inventory: **R1-FOUNDATION v1** (also includes the state-dependent negative control,
`StateDependentNegativeControl.exists_switchingStencil_with_contract_failures`).

### `Upwind.lean` — signed upwind scheme (`CourantKernel.SignedUpwind`)

| Declaration | Role |
|---|---|
| `SignedUpwind.update` | Entry point: forward-Euler signed-upwind update |
| `SignedUpwind.update_supNormNonexpansive` | Main theorem: stability under `SignedUpwind.CFL` (`\|ν\| ≤ 1`) |
| `SignedUpwind.update_massPreserving` | Main theorem: mass preservation on the physical step domain |

Inventory: **R2-UPWIND v2** (the eighteen public theorems in `CourantKernel.SignedUpwind`).

### `AdvectionDiffusion.lean` — combined advection–diffusion scheme

| Declaration | Role |
|---|---|
| `AdvectionDiffusion.diffusionUpdate` | Entry point: forward-Euler centered-diffusion update |
| `AdvectionDiffusion.combinedUpdate` | Entry point: forward-Euler signed-upwind-plus-diffusion update |
| `AdvectionDiffusion.diffusionUpdate_supNormNonexpansive` | Main theorem: diffusion stability under `DiffusionCFL` (`2μ ≤ 1`) |
| `AdvectionDiffusion.diffusionUpdate_massPreserving` | Main theorem: diffusion mass preservation |
| `AdvectionDiffusion.combinedUpdate_supNormNonexpansive` | Main theorem: combined stability under `CombinedCFL` (`\|ν\| + 2μ ≤ 1`) |
| `AdvectionDiffusion.combinedUpdate_massPreserving` | Main theorem: combined mass preservation |

Inventory: **R3-ADVECTION-DIFFUSION v1** (the twenty-eight public theorems in
`CourantKernel.AdvectionDiffusion`).

### `Harten.lean` — TVD certificate interface

| Declaration | Role |
|---|---|
| `Harten.Coefficients` | State-dependent incremental-coefficient witness |
| `Harten.Admissible` | The three pointwise coefficient inequalities (`C, D ≥ 0`, `C + D ≤ 1`) |
| `Harten.Certificate` | Entry point: witness + realization + admissibility bundle for a `GridOperator` |
| `Harten.TVD` | Total-variation-diminution predicate |
| `Harten.Certificate.tvd` | Main theorem: any `Certificate` implies `TVD` |
| `Harten.upwind_tvd` | Main theorem: the signed-upwind update is TVD under its CFL condition |
| `Harten.combined_tvd` | Main theorem: the combined advection–diffusion update is TVD under its CFL condition |

Inventory: **R4-HARTEN v1** (the thirty-one public theorems in `CourantKernel.PeriodicGrid` and
`CourantKernel.Harten`).

### `Minmod.lean` — frozen conservative minmod scheme

| Declaration | Role |
|---|---|
| `Minmod.update` | Entry point: forward-Euler minmod update |
| `Minmod.update_tvd` | Main theorem: TVD under `Minmod.CFL` (`3\|a\|Δt/Δx ≤ 2`) |
| `Minmod.update_massPreserving` | Main theorem: periodic mass preservation, no CFL upper bound needed |

Inventory: **R5-MINMOD v1** (the thirty-seven signed public theorems in `CourantKernel.Minmod`,
plus the conservation extension `Minmod.update_massPreserving`).

### `Convergence.lean` — first-order convergence of signed upwind (`CourantKernel.Upwind1DConvergence`)

| Declaration | Role |
|---|---|
| `Upwind1DConvergence.samplePoint` | Grid sample point `xⱼ = j·Δx` |
| `Upwind1DConvergence.exactState` | Exact advection solution `u₀(x − a t)` sampled on the grid |
| `Upwind1DConvergence.numericalState` | `n` upwind steps applied to the exactly-sampled initial data |
| `Upwind1DConvergence.truncation` | Local truncation error: the exact solution's failure to satisfy one scheme step |
| `Upwind1DConvergence.upwind_global_error_bound` | **Main theorem**: first-order global error bound with an explicit constant, `‖numerical − exact‖∞ ≤ (1+ν)·a·(n·Δt)·M·Δx` |
| `Upwind1DConvergence.upwind_convergence` | **Main theorem**: the fixed-`ν`, fixed-final-time error ceiling `→ 0` as `Δx → 0⁺` |

This module consumes the R2 stability contract `SignedUpwind.update_supNormNonexpansive`
directly (the stability half of the Lax-equivalence argument) and supplies the consistency and
error-accumulation halves itself, over exact reals with `a > 0` and `C²` periodic initial data.

Inventory: **R6-CONVERGENCE v1** (the nine public theorems in
`CourantKernel.Upwind1DConvergence`).

### `ConvergenceSigned.lean` — unified `a ≠ 0` convergence of signed upwind (`CourantKernel.Upwind1DConvergence`)

| Declaration | Role |
|---|---|
| `Upwind1DConvergence.sample_shift_succ` | The `+1`-direction periodic sampling identity used by the `a < 0` stencil (mirror of R6's `sample_shift`) |
| `Upwind1DConvergence.upwind_global_error_bound_neg` | First-order global error bound for `a < 0`, stated with `\|a\| = -a` |
| `Upwind1DConvergence.upwind_global_error_bound_general` | **Main theorem**: unified first-order global error bound for any nonzero velocity `a ≠ 0`, `‖numerical − exact‖∞ ≤ (1+ν)·\|a\|·(n·Δt)·M·Δx` — subsumes R6's `a > 0` result |
| `Upwind1DConvergence.upwind_convergence_general` | **Main theorem**: the fixed-`ν`, fixed-final-time unified error ceiling `→ 0` as `Δx → 0⁺` |

This module consumes R6's definitions (`samplePoint`, `exactState`, `numericalState`,
`truncation`) and headline theorem (`upwind_global_error_bound`, for the `a > 0` half of the
unified bound) verbatim, plus the R2 stability contract
`SignedUpwind.update_supNormNonexpansive` directly; it supplies the `a < 0` sampling,
consistency, and error-accumulation halves itself, then unifies both signed branches.

Inventory: **R7-CONVERGENCE-SIGNED v1** (the nine public theorems added by
`CourantKernel/ConvergenceSigned.lean`).

### `FloatBridge.lean` — conditional one-step floating-point bound (`CourantKernel.FloatBridge`)

| Declaration | Role |
|---|---|
| `RoundingModel` | The abstract `(1+δ)` rounding oracle (`round_spec` is an ASSUMPTION, not a `Float` theorem) |
| `flUpdate` | Computed one-step update `fl(fl(w₀·vⱼ)+fl(w₁·vⱼ₋₁))`, prepared weights `w₀=1−ν`, `w₁=ν` |
| `flUpdateRoundedW0` | Variant with `1−ν` rounded at runtime |
| `flUpdate_error_le_update` | **Headline**: `|flUpdate − SignedUpwind.update| ≤ γ₂(u)·‖v‖∞` (`a>0`, `ν=courant`) |
| `flUpdateRoundedW0_error_le_update` | Runtime-`1−ν` variant: `≤ γ₃(u)·‖v‖∞` |

Inventory: **R8-FLOAT-BRIDGE v1**. Consumes R2 (`SignedUpwind.update`) only. This is a *conditional*
bound under an assumed rounding model — see `docs/REAL-VS-FLOAT.md`; it is not an IEEE-754,
generated-C, or Lean-`Float` correspondence theorem.

### `FloatBridgeMultiStep.lean` — conditional n-step floating-point bound (`CourantKernel.FloatBridge`)

| Declaration | Role |
|---|---|
| `update_supNorm_le` | One exact-real `update` step does not increase the sup norm: `‖update w‖∞ ≤ ‖w‖∞` under CFL |
| `iteratedUpdate_supNorm_le` | The exact-real trajectory never exceeds the initial sup norm: `‖(update)^[n] v₀‖∞ ≤ ‖v₀‖∞` |
| `flUpdate_iterate_error_le` | **Headline**: `‖(flUpdate)^[n] v₀ − (update)^[n] v₀‖∞ ≤ ((1+γ₂(u))ⁿ − 1)·‖v₀‖∞ ≈ n·γ₂(u)·‖v₀‖∞` (`a>0`, `ν=courant`) |

Inventory: **R9-FP-MULTISTEP v1**. Consumes R8 (`flUpdate_error_le_update`) + R2
(`update_supNormNonexpansive`, `update_global_range`); it composes the R8 one-step bound with R2
stability to accumulate over `n` steps, adding no new numerical-analysis mathematics. Like R8 this
is a *conditional* bound under the assumed `(1+δ)` model (needs `2u<1`) — see
`docs/REAL-VS-FLOAT.md`; it is computed-vs-exact-scheme (not computed-vs-true-PDE) and is not an
IEEE-754, generated-C, or Lean-`Float` correspondence theorem.

### R10 error estimates and grid refinement

Import `CourantKernel.Refinement` for exact-real bounds or
`CourantKernel.TotalError` for all seven declarations. The five upwind results
use the namespace `CourantKernel.Upwind1DConvergence`.

| Declaration | Result |
|---|---|
| `GridOperator.iterate_error_le` | Initial error plus n times the maximum local defect for any nonexpansive map |
| `interpolation_error_le` | Scalar interpolation bound for either sign of the displacement |
| `truncation_interpolation_le` | One-step defect at most (M/2)ν(1−ν)Δx² |
| `upwind_error_le_of_initial` | Global bound for arbitrary initial grid values |
| `upwind_error_le` | Global bound for exact initial samples at any velocity |
| `upwind_refinement` | Sup error tends to zero for bounded elapsed times as Δx tends to zero |
| `FloatBridge.flUpdate_solution_error_le` | Conditional total error against the sampled solution for positive velocity |

See [R10](../specs/R10-refinement.md) for the hypotheses. The rounding estimate
can grow with the number of steps at fixed precision.

### `Examples.lean` — worked downstream-reuse example

| Declaration | Role |
|---|---|
| `Examples.shiftForward` | A downstream-style operator: the periodic forward shift |
| `Examples.shiftForward_orderPreserving` | Hypothesis 1, proved directly |
| `Examples.shiftForward_translationEquivariant` | Hypothesis 2, proved directly |
| `Examples.shiftForward_supNormNonexpansive` | Stability obtained by applying the spine theorem |

Inventory: **EXAMPLES-EXTENSION** (project extension, outside the signed bundles). This module
demonstrates the reuse pattern rather than a difficult stability fact — the shift is a
coordinate permutation, so its nonexpansiveness is also derivable as an isometry.

## Internal / not-a-stable-API

Everything not listed above should be treated as internal proof machinery and may change
without notice, even though it is not marked `private` in every case. This includes, without
limitation:

- Bridge/equality lemmas that relate an `update` to its underlying stencil representation
  (e.g. `SignedUpwind.update_eq_nonnegativeVelocityStencil`,
  `AdvectionDiffusion.diffusionUpdate_eq_stencil`, `Minmod.coefficients_realize`).
- Spatial-operator and numerical-flux helpers
  (`SignedUpwind.spatialOperator`, `SignedUpwind.numericalFlux`,
  `AdvectionDiffusion.diffusionSpatialOperator`, `Minmod.spatialOperator`,
  `Minmod.numericalFlux`).
- Reconstruction and slope helpers (`Minmod.slope`, `Minmod.leftReconstruction`,
  `Minmod.rightReconstruction`, `Minmod.slopeJumpRatio`, `Minmod.positiveFactor`,
  `Minmod.negativeFactor`, and their bound lemmas).
- Stencil bookkeeping (`ShiftFamily`, `StencilPoint` inductive types per module,
  `ConvexUpdate.coefficientMatrix`, `FixedStencil.toStateDependent`).
- Zero-velocity / zero-time / zero-diffusivity identity lemmas
  (`update_zeroVelocity`, `update_zeroTime`, `diffusionUpdate_zeroDiffusivity`, etc.).
- `Counterexample` namespaces in each scheme module — boundary witnesses and negative
  controls, not scheme entry points.
- `CourantKernel/Lanyon/LinearAdvection1D.lean` — frozen source-calibrated components
  (`physicalFlux`, `wave1`, `wave2`, `minmod`, `leftReconstruction`, `rightReconstruction`,
  etc.) consumed by `Upwind.lean` and `Minmod.lean`; downstream users should go through the
  scheme entry points above, not this module directly.
- `CourantKernel/AxiomAudit.lean` — the axiom-manifest audit elaborators
  (`audit_axioms`, `audit_protected_axioms`) and their allowlist; consumed by the `Tests/*AxiomAudit.lean`
  acceptance modules, not a scheme API.

## Property-predicate composition

The library's stability and conservation results are all instances of two composition
patterns, established once in `Grid.lean` and reused by every scheme layer.

**Order-preservation + translation-equivariance ⇒ sup-norm nonexpansiveness.**
`GridOperator.supNormNonexpansive_of_orderPreserving_of_translationEquivariant` proves that
any `GridOperator` which is both `GridOperator.OrderPreserving` and
`GridOperator.TranslationEquivariant` is automatically `GridOperator.SupNormNonexpansive` — a
monotone, constant-shift-commuting update cannot expand the sup-norm distance between two
states. `FixedStencil.update_supNormNonexpansive` applies this directly to any fixed
row-stochastic stencil, and every concrete scheme's stability theorem
(`SignedUpwind.update_supNormNonexpansive`,
`AdvectionDiffusion.diffusionUpdate_supNormNonexpansive`,
`AdvectionDiffusion.combinedUpdate_supNormNonexpansive`) goes through this same route: prove
the update equals a `FixedStencil.update` instance under the relevant CFL condition, then
inherit order preservation, translation equivariance, and sup-norm nonexpansiveness for free.

**Mass-preservation ⇒ conservation.** `GridOperator.MassPreserving` states that periodic
discrete mass (`GridOperator.mass`, the sum of cell values) is unchanged by one application of
the operator — this predicate *is* the library's formal notion of conservation.
`FixedStencil.update_massPreserving` and
`StateDependentStencil.update_massPreserving_of_inducedColumnStochastic` establish it once for
row-stochastic stencils via row/column-stochastic coefficient-matrix arguments, and each scheme
module's conservation theorem (`SignedUpwind.update_massPreserving`,
`AdvectionDiffusion.diffusionUpdate_massPreserving`,
`AdvectionDiffusion.combinedUpdate_massPreserving`, `Minmod.update_massPreserving`) instantiates
or re-derives it directly from the periodic flux-difference form of the update — no CFL upper
bound is required for any of these conservation results, only the physical step domain
(`dt ≥ 0`, `dx > 0`).

## R12 centered finite volumes

Use [the C11 header](../solver/ck_ad2.h) for batched binary64 execution.
Use `CourantKernel.CenteredAD2` for the [exact model](../CourantKernel/CenteredAD2.lean).
The axes are increments in a finite additive commutative group. For a
periodic grid in (x,y) order use `Fin nx × Fin ny`, x = (1,0) and y = (0,1).
The C arrays store y first. The [guide](AD2.md) specifies the mapping and limits.

## R13 uniform centered synthesis

Use [the C11 plan interface](../solver/ck_synth.h) or
[the Python interface](../tools/synthesize.py) for fixed final-time solves.
The Lean namespace is `CourantKernel.Spectral`.
`synthesize_eq` compares the exact complex reconstruction with the cast
of the rational centered update iterated K times. `synthesize_mass` transfers
mass conservation. See [the guide](SYNTHESIS.md) for implementation limits.
