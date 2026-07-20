# Audit record: R3-ADVECTION-DIFFUSION v1

**Informal spec:** `specs/R3-advection-diffusion.md`

**Signed statement bundle:** `specs/R3-STATEMENTS-v1.txt`

**SHA-256:** `b1930a6cf03262edd586ac2f60cc8961edd7497dd5d47b568b0ed4333c330d5b`

**Pre-review candidate patch SHA-256:**
`9aa3ce7ebaf7f4cd9c03dd154bc0b53ed38848a1a4751778d9617fccf110013a`

The candidate digest binds the implementation, protected acceptance oracle, documentation, signed
specification, and all pre-review telemetry immediately before this digest self-record and the
append-only proof-checkpoint and post-proof gate rows.

**Post-oracle-repair pre-review patch SHA-256:**
`416abf4f2c74cd141dc8d48316fcf80d8a357807af1c6e8c22e40e4e17e7d937`

This second digest binds the exact-definition oracle repairs and the failed first-review telemetry
immediately before the digest self-record and the restarted protected-oracle review.

The digest binds fourteen definitions and twenty-eight theorem targets for the exact-real,
finite-periodic-grid advection--diffusion certificate. The Operator approved this exact bundle at
`2026-07-20T18:30:33Z`. A fresh pre-proof GPT-5.6 Sol xhigh audit approved every definition and
target without findings before any proof search began.

## Claim groups and public declarations

### SQ-R3-01 — stencil coefficients and update realization

| Declaration | Plain-language certificate |
|---|---|
| `diffusionStencil_weight` | The diffusion stencil has exact weights `μ`, `1 - 2μ`, and `μ`. |
| `nonnegativeVelocityStencil_weight` | The combined nonnegative-velocity stencil has exact weights `ν + μ`, `1 - ν - 2μ`, and `μ`. |
| `negativeVelocityStencil_weight` | The combined negative-velocity stencil has exact weights `μ`, `1 - ν - 2μ`, and `ν + μ`. |
| `diffusionUpdate_eq_affine` | The diffusion update is the exact centered three-point affine formula. |
| `combinedUpdate_of_nonnegativeVelocity` | For `a ≥ 0`, the combined update uses the left-upwind affine formula. |
| `combinedUpdate_of_negativeVelocity` | For `a < 0`, the combined update uses the right-upwind affine formula. |
| `diffusionUpdate_eq_stencil` | Under diffusion CFL, the update realizes the fixed-stencil interface. |
| `combinedUpdate_eq_nonnegativeVelocityStencil` | Under combined CFL and `a ≥ 0`, the update realizes the nonnegative-velocity stencil. |
| `combinedUpdate_eq_negativeVelocityStencil` | Under combined CFL and `a < 0`, the update realizes the negative-velocity stencil. |

### SQ-R3-02 — degeneracies and CFL reductions

| Declaration | Plain-language certificate |
|---|---|
| `diffusionUpdate_zeroDiffusivity` | Zero diffusivity makes the diffusion update the identity. |
| `diffusionUpdate_zeroTime` | Zero time step makes the diffusion update the identity. |
| `combinedUpdate_zeroDiffusivity` | Zero diffusivity reduces the combined update to signed upwind. |
| `combinedUpdate_zeroVelocity` | Zero velocity reduces the combined update to diffusion. |
| `combinedUpdate_zeroTime` | Zero time step makes the combined update the identity. |
| `combinedCFL_zeroDiffusivity_iff` | With zero diffusivity, combined CFL is exactly signed-upwind CFL. |
| `combinedCFL_zeroVelocity_iff` | With zero velocity, combined CFL is exactly diffusion CFL. |

### SQ-R3-03 — stability and conservation

| Declaration | Plain-language certificate |
|---|---|
| `diffusionUpdate_orderPreserving` | The diffusion update is order preserving under diffusion CFL. |
| `diffusionUpdate_global_range` | Diffusion preserves global input bounds under diffusion CFL. |
| `diffusionUpdate_nonnegative` | Diffusion preserves nonnegativity under diffusion CFL. |
| `diffusionUpdate_supNormNonexpansive` | Diffusion is two-state sup-norm nonexpansive under diffusion CFL. |
| `diffusionUpdate_massPreserving` | The periodic diffusion update preserves mass on the physical step domain. |
| `combinedUpdate_orderPreserving` | The combined update is order preserving under combined CFL. |
| `combinedUpdate_global_range` | The combined update preserves global input bounds under combined CFL. |
| `combinedUpdate_nonnegative` | The combined update preserves nonnegativity under combined CFL. |
| `combinedUpdate_supNormNonexpansive` | The combined update is two-state sup-norm nonexpansive under combined CFL. |
| `combinedUpdate_massPreserving` | The periodic combined update preserves mass on the physical step domain. |

### SQ-R3-04 — exact high-number controls

| Declaration | Plain-language certificate |
|---|---|
| `Counterexample.diffusionNumberOne_breaks_range_and_positivity` | At `μ = 1`, an exact two-cell witness leaves the unit range and creates `-1`. |
| `Counterexample.combinedNumberThree_breaks_range_and_positivity` | At combined number `ν + 2μ = 3`, an exact two-cell witness leaves the unit range and creates `-2`. |

## Source and claim boundary

The signed-upwind term is the already certified reconstructed operator. The centered diffusion
term and forward-Euler composition are explicit project definitions, not claims that the frozen
source repository publishes a complete fully discrete solver. The artifact proves exact-real
properties on finite periodic grids. It does not claim generated-C equivalence, floating-point
correctness, TVD, convergence, necessity of either CFL bound, or novelty of the numerical analysis.

Mass preservation requires only the physical step assumptions needed by the definitions; the CFL
upper bounds are deliberately absent from those two theorem hypotheses. The two counterexamples
prove failure only at their stated exact parameter points.

## Non-vacuity and boundary evidence

- `Tests/R3Signatures.lean` freezes the callable core definition types, exact CFL and unrestricted
  update bodies, shift constructors, and all twenty-eight theorem types against weakening,
  strengthening, reordering, or sign drift. Exact counterexample definitions are frozen separately
  in `Tests/R3Counterexamples.lean`; exhaustive matches also constrain the stencil-point cases.
- `Tests/R3Diffusion.lean` checks the exact centered operator, all three cyclic shifts, the endpoint
  `2μ = 1`, a non-unit-`dx` three-cell witness that distinguishes `dx²`, stencil realization, and
  both diffusion identity cases.
- `Tests/R3Combined.lean` checks both signed stencil weights, sign-discriminating three-cell mixed
  updates, both stencil realizations, all zero-parameter reductions, and both CFL reductions.
- `Tests/R3Stability.lean` exercises endpoint order, range, positivity, and two-state sup-norm;
  conservation outside the upper CFL intervals; separate two-cell constant-state preservation for
  diffusion and a negative-velocity combined step; and one-cell cyclic collapse.
- `Tests/R3Counterexamples.lean` imports the two exact high-number controls without widening their
  point claims.
- `Tests/R3AxiomAudit.lean` independently machine-fails on `sorryAx` or any non-allowlisted axiom
  in each of the twenty-eight signed targets.

## Proof-production record

The configured strict external Builder pair did not yield a candidate. GLM 5.2 was unavailable
because no Venice credential was configured; it was not rerouted through OpenRouter or replaced.
The authorized de-identified GPT-5.6 Luna xhigh call ran to its 1,200-second hard boundary and
returned no partial diff. Neither model is credited with implementation completion, and the event
is retained as process telemetry rather than misreported as a Best-of-2 selection.

The controller then implemented the unchanged signed declarations locally. Before that proof pass,
a protected-oracle review blocked the initial tests because their axiom check was name-only and
their numerical cases did not discriminate `dx²` or both upwind directions. The repaired oracle
closed those evidence defects without amending the signed bundle and passed a second read-only
review with 14/14 definitions and 28/28 signatures, behavioral targets, and axiom checks covered.
The complete warning-fatal library build and all nineteen pre-existing and R3 acceptance modules
passed at `2026-07-20T19:23:05Z`.

That pre-proof approval did not end the audit trail. The first post-proof independent and boundary
passes both blocked release: the oracle froze the types but not the exact bodies of `DiffusionCFL`
and `CombinedCFL`; it constrained the two updates only inside `StepAdmissible`; and it checked the
counterexample outputs without freezing the signed two-cell grid and unit-spike state definitions.
The semantic pass found no mathematical mismatch, but receives no controlled-gate credit because
the reviewed acceptance snapshot was superseded. The oracle now adds generic definitional checks
for both CFL predicates and both update bodies, explicit inhabited non-unit-`dx` CFL witnesses for
diffusion and both velocity signs, and exact checks for the two-cell counterexample grid and state.
The initial 14/14 coverage claim is therefore historical reviewer output, not final evidence. A
fresh GPT-5.6 Sol xhigh repair audit approved 14/14 definition commitments, 28/28 theorem types,
28/28 behaviors, and 28/28 protected/public axiom targets at `2026-07-20T19:56:13Z`; six external
expected-failure mutation probes rejected every former escape class. Fresh post-proof reviews are
still required on the repaired snapshot.

The second post-proof round approved the mathematical semantic and claim-boundary lanes, while the
independent lane blocked an invalid `supersedes_event_id` on the distinct oracle-repair process
observation. That field was cleared without changing the bundle, implementation, or oracle; both
observations remain append-only. Because the staged evidence snapshot changed, none of the second-
round passes receives controlled-gate credit and all three lanes restart on the corrected log.

The third round then exposed one remaining acceptance obligation: the specification lists constant
states separately from one-cell cyclic collapse, but the oracle exercised only the latter. The
stability module now proves preservation of an explicit constant state on the two-cell grid for
both the diffusion update and a negative-velocity combined update. The bundle and implementation
remain unchanged; the protected oracle and all three post-proof lanes must restart once more.

A fresh mutation audit confirmed that both constant-state equalities reject a cell-dependent update
mutation and that all six earlier escape-class mutations remain rejected. It nevertheless blocked
the reviewed `b3e313c9efe7e6b5225a8d68372e8aac75c5d6dc34ab46f6133b0b161c932788`
snapshot because the repair, new release-order run, and distributed definition coverage were not
yet recorded. Those evidence defects are now corrected in this audit and the companion process
log. The warning-fatal build and all nineteen acceptance modules passed after the constant-state
repair at `2026-07-20T20:32:57Z`; a fresh oracle audit remains required on the updated evidence.

The first evidence-binding re-audit approved every preceding repair but correctly refused axiom-
gate credit because the machine checks had only a companion build event, not one primary row per
immutable theorem. Twenty-eight `axiom-audit` / `no-defect` rows now bind the unchanged R3 v1
statements to the post-constant-state warning-fatal run. A fresh GPT-5.6 Sol xhigh re-audit approved
the protocol-complete oracle and evidence snapshot at `2026-07-20T20:54:51Z`, including all seven
mutation classes. Post-proof controlled reviews may now restart.

The fourth post-proof round then found that the Luna Builder timeout's 1,200-second interval was
owned both by its primary proof-search checkpoint and by the companion orchestration event. The
primary batch remains the sole duration owner. An append-only same-identity process correction now
leaves the companion duration blank and limits that row to the no-candidate orchestration outcome.
No other duration overlap was found; all snapshot-bound controlled reviews restart once more.

The fifth fresh post-proof round approved the corrected candidate without findings: the independent
review completed at `2026-07-20T21:24:47Z`, the semantic audit at
`2026-07-20T21:21:11Z`, and the counterexample/boundary audit at
`2026-07-20T21:15:50Z`. Each review covers all twenty-eight immutable theorem statements and is
recorded once per target in the primary log. All earlier blocked or snapshot-superseded passes
remain process-only history and receive no controlled-gate credit.

The gate-complete pre-release patch is bound at SHA-256
`c6643ef0071e83f945a752c8499613063f38f95a5441f3113c8d328a0dde00c8`. The final
release-order warning-fatal build completed 8,566 jobs and all nineteen acceptance modules at
`2026-07-20T21:32:44Z` after all six controlled gates closed.

A final read-only release audit approved the exact staged snapshot at
`2026-07-20T21:43:35Z`. It reproduced staged-patch SHA-256
`c507834dafc53ad470bfdda9ee416a1a1d6e8749319252c028cf7314f720dcf5`, confirmed
the signed-bundle digest, all six 28-target gate populations, all twenty-nine uniquely owned
proof-search batches, correction-chain validity, and the same nineteen warning-fatal modules, and
authorized that snapshot for commit, push, and pull-request publication.

## Controlled gates

| Gate | Status | Evidence |
|---|---|---|
| `operator-sign-off` | complete | exact v1 digest approved at `2026-07-20T18:30:33Z` |
| `adversarial-statement-audit` | complete | fresh GPT-5.6 Sol xhigh approved all fourteen definitions and twenty-eight targets at `2026-07-20T17:40:21Z` |
| `independent-review` | complete | fresh GPT-5.6 Sol xhigh approved all twenty-eight targets and complete release telemetry at `2026-07-20T21:24:47Z` |
| `axiom-audit` | complete | protected/public all-28 audits passed at `2026-07-20T20:32:57Z`; final release-order build and all nineteen modules reran green at `2026-07-20T21:32:44Z` |
| `semantic-audit` | complete | fresh GPT-5.6 Sol xhigh approved all twenty-eight exact theorem types, bodies, and semantics at `2026-07-20T21:21:11Z` |
| `counterexample-boundary-audit` | complete | fresh GPT-5.6 Sol xhigh approved all twenty-eight boundaries, seven mutation classes, and claim limits at `2026-07-20T21:15:50Z` |
