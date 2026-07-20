# Audit record: R2-UPWIND v2

**Informal spec:** `specs/R2-upwind.md`

**Signed statement bundle:** `specs/R2-STATEMENTS-v2.txt`

**SHA-256:** `d89ea98e6ab39cbddfbd59b2f19f1b0b6b7fcb1e6014812f3845c52b5fced606`

**Rejected candidate patch SHA-256:**
`0f1dc93ed48b84e434dc06c8c06e4eec598e3a042b97a55d8d8203eab1e91170`

**Repair candidate patch SHA-256:**
`7ea1168e1aaf531c60ff7c0d654c2efccec9f0d183630994326ab968cad81d3b`

The rejected digest binds the first complete implementation candidate. Its independent Sol review
found no Lean, mathematical, or trust defect, but rejected the evidence layer because seventeen
unchanged statement identities incorrectly started at per-statement version 2 and the audit mapped
two acceptance checks to the wrong test module. Those defects were repaired before release. The
repair digest will bind the corrected implementation, tests, documentation, and pre-review
telemetry immediately before its digest self-record and the append-only post-proof gate rows.

## Amendment history

The v1 declaration bundle omitted a `Nonempty StencilPoint` instance even though both frozen
stencil constructors return the R1 `FixedStencil`, whose shift family requires a finite nonempty
index type. A fresh pre-proof adversarial audit classified this as an interface mismatch. No proof
search ran against v1. Version 2 changes only the `StencilPoint` deriving clause by adding
`Nonempty`; its exact digest was approved by the Operator at `2026-07-20T14:00:01Z`, and a fresh
adversarial audit approved the amended bundle before proof search.

The bundle version and the per-statement telemetry version are deliberately distinct. The v1/v2
change alters only the `StencilPoint` instance needed to make
`nonnegativeVelocityStencil_weight` and its shared interface well formed. That statement identity
owns the single amendment and advances to version 2. The other seventeen theorem propositions are
textually unchanged and therefore retain per-statement version 1 in the primary log; the defect ID
is not duplicated across them.

## Claim groups and public declarations

### SQ-R2-01 — signed update and fixed-stencil realization

| Declaration | Plain-language certificate |
|---|---|
| `SignedUpwind.courant_nonnegative` | The Courant number is nonnegative on the physical step domain. |
| `SignedUpwind.nonnegativeVelocityStencil_weight` | The nonnegative-velocity stencil has exact center/upwind weights `1 - ν` and `ν`. |
| `SignedUpwind.negativeVelocityStencil_weight` | The negative-velocity stencil has the same exact weights with the opposite cyclic shift. |
| `SignedUpwind.update_of_nonnegativeVelocity` | For `a ≥ 0`, the conservative update is the center/left-neighbor affine combination. |
| `SignedUpwind.update_of_negativeVelocity` | For `a < 0`, the conservative update is the center/right-neighbor affine combination. |
| `SignedUpwind.update_zeroVelocity` | Zero velocity is the identity update. |
| `SignedUpwind.update_zeroTime` | Zero time step is the identity update. |
| `SignedUpwind.update_eq_nonnegativeVelocityStencil` | Under CFL, the `a ≥ 0` update realizes the R1 fixed-stencil interface. |
| `SignedUpwind.update_eq_negativeVelocityStencil` | Under CFL, the `a < 0` update realizes the R1 fixed-stencil interface. |
| `SignedUpwind.update_orderPreserving` | The signed update is order preserving under CFL. |
| `SignedUpwind.update_global_range` | Input global bounds remain output global bounds under CFL. |
| `SignedUpwind.update_nonnegative` | A nonnegative state remains nonnegative under CFL. |
| `SignedUpwind.update_supNormNonexpansive` | The update is two-state sup-norm nonexpansive under CFL. |
| `SignedUpwind.update_massPreserving` | The periodic update preserves mass on the physical step domain, without a CFL upper bound. |

### SQ-R2-02 — flux/source bridge and boundary controls

| Declaration | Plain-language certificate |
|---|---|
| `SignedUpwind.rusanovFlux_eq_numericalFlux` | The scalar Rusanov flux equals the selected signed-upwind flux for every real velocity, including zero. |
| `SignedUpwind.rusanovFlux_eq_fluctuationFluxes` | For nonzero velocity, the same flux agrees with both Lanyon fluctuation reconstructions. |
| `SignedUpwind.Counterexample.negativeCourant_breaks_positivity` | The coefficient-level affine extension at `ν = -1` maps a nonnegative two-cell state to `-1`. |
| `SignedUpwind.Counterexample.courantAboveOne_breaks_range_and_positivity` | A physical two-cell step at `ν = 2` exceeds the unit range and can create a negative value. |

## Source and claim boundary

The physical flux and fluctuation functions are local, source-annotated reproductions of the
frozen Lanyon component definitions. The signed interface flux, periodic spatial operator, and
forward-Euler update are project choices reconstructed from those components because the frozen
generated C files contain no simulation driver. The all-velocity Rusanov identity is direct scalar
algebra. The bridge into the published divided-by-`|a|` wave family correctly retains `a ≠ 0`; the
stability and zero-velocity results do not inherit that source-only restriction.

The negative-Courant witness tests an affine coefficient extension only: `ν < 0` cannot arise from
`dt ≥ 0`, `dx > 0`, and `ν = |a|dt/dx`. The `ν = 2` witness is a physical step. Together they show
the stated failures at two exact points, not necessity or sharpness of the complete CFL interval.
The artifact proves exact-real, finite-periodic-grid properties only. It does not claim a complete
Lanyon solver, generated-code equivalence, C or IEEE-754 correctness, TVD, convergence, or novel
numerical analysis.

## Non-vacuity and boundary evidence

- `Tests/R2Upwind.lean` checks the exact public signatures, both velocity signs, zero velocity,
  zero time, CFL endpoints `ν = 0` and `ν = 1`, and exact stencil weights and shifts.
- `Tests/R2Stability.lean` exercises order, global range, positivity, sup-norm, and mass contracts;
  the conservation check uses only `StepAdmissible`, and the module also checks a constant state
  and the one-cell cyclic collapse.
- `Tests/R2FluxBridge.lean` checks the all-`a` Rusanov identity at positive, negative, and zero
  velocity, both fluctuation equalities for both nonzero signs, and the zero-velocity source-domain
  exclusion.
- `Tests/R2Counterexamples.lean` imports both exact two-cell boundary witnesses without widening
  their claims.
- `Tests/R2AxiomAudit.lean` exposes all eighteen signed theorem targets through the machine-failing
  public axiom audit.

## Proof-production record

The de-identified full-bundle strict Builder calls to GPT-5.6 Luna xhigh and GLM 5.2 via Venice
both timed out without an applicable diff. A narrower Luna call produced a compiling core
candidate. Controller review caught that the candidate had placed declarations directly in
`CertifiedNumerics` instead of the signed `CertifiedNumerics.SignedUpwind` namespace. Exact-model
namespace-repair calls did not yield an applicable patch, so the controller restored the signed
namespace and completed the remaining unchanged theorem targets locally. GLM produced no usable
candidate in the recorded calls and is not credited with implementation completion. All retained
proofs elaborate against the unchanged v2 signatures.

The first fresh post-proof Sol review rejected candidate
`0f1dc93ed48b84e434dc06c8c06e4eec598e3a042b97a55d8d8203eab1e91170` on evidence discipline,
not theorem content: the telemetry version chain over-attributed the single `Nonempty` amendment,
and the audit misplaced the constant-state and one-cell tests. The primary log now advances only
the affected statement identity, and the acceptance map names the actual test modules. A distinct
fresh Sol review then approved repaired candidate
`7ea1168e1aaf531c60ff7c0d654c2efccec9f0d183630994326ab968cad81d3b` with no findings. Separate
fresh semantic and counterexample-boundary audits also approved all eighteen immutable targets,
after which the complete release-order Lean and public-axiom checks passed.

## Controlled gates

| Gate | Status | Evidence |
|---|---|---|
| `operator-sign-off` | complete | exact v2 digest approved at `2026-07-20T14:00:01Z` |
| `adversarial-statement-audit` | complete | fresh GPT-5.6 Sol xhigh approved v2 after catching the v1 `Nonempty` defect pre-proof |
| `independent-review` | complete | fresh GPT-5.6 Sol xhigh repair review `019f8043-fb9e-78e1-a2d1-da10133a0fd3` approved all eighteen targets at `2026-07-20T16:16:42Z` |
| `axiom-audit` | complete | release-order `lake build --wfail` and all thirteen fatal-warning acceptance modules, including the public eighteen-target audit, passed at `2026-07-20T16:36:19Z` |
| `semantic-audit` | complete | fresh GPT-5.6 Sol xhigh audit `019f8051-799e-7b80-b91c-26e62f6b60c4` approved the exact bundle, implementation, source boundary, and claim limits at `2026-07-20T16:23:07Z` |
| `counterexample-boundary-audit` | complete | fresh direct GPT-5.6 Sol xhigh audit `019f8059-764a-7f50-9e58-bba4bfdfff6b` approved the boundary and non-vacuity evidence at `2026-07-20T16:32:37Z` |
