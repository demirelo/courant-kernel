# Audit record: R1-FOUNDATION v1

**Informal spec:** `specs/R1-foundation.md`

**Signed statement bundle:** `specs/R1-STATEMENTS-v1.txt`

**SHA-256:** `cf4812367587841bb520a9a1829eaa7bf6c2aa528ed607ab9aa612fb5a08458f`

**Reviewed candidate patch SHA-256:**
`bfcfde89e99554a754c0969d4ae3251a06a2a94298c9f2431ae1faf3fbadf6ff`

The candidate digest binds the complete staged implementation and evidence record presented to the
post-proof reviewers before the append-only post-proof gate rows were added.

## Claim groups and public declarations

### SQ-R1-01 — same-state convex consequences

| Declaration | Plain-language certificate |
|---|---|
| `StateDependentStencil.update_local_range` | A row-stochastic update lies between any common lower and upper bounds on the values sampled at one output cell. |
| `StateDependentStencil.update_global_range` | Bounds valid at every input cell remain valid at every output cell for that same input state. |
| `StateDependentStencil.update_nonnegative` | A nonnegative input state produces nonnegative output values. |

These theorems allow the weights to depend on the complete input state and output cell. They do not
compare updates of two different states and do not claim mass conservation.

### SQ-R1-02 — fixed/global-weight contracts

| Declaration | Plain-language certificate |
|---|---|
| `FixedStencil.update_orderPreserving` | Fixed nonnegative weights preserve coordinatewise order. |
| `FixedStencil.update_translationEquivariant` | Fixed weights summing to one commute with addition of a constant state. |
| `FixedStencil.update_supNormNonexpansive` | The fixed shifted stencil does not increase the two-state finite-function sup norm. |
| `FixedStencil.update_massPreserving` | Fixed global weights and cyclic permutation shifts preserve periodic discrete mass. |

The mass theorem has no CFL hypothesis because none is used. Its assumptions are global fixed
weights and cyclic permutations, not time-step restrictions.

### SQ-R1-03 — explicit two-state operator contract

| Declaration | Plain-language certificate |
|---|---|
| `GridOperator.supNormNonexpansive_of_orderPreserving_of_translationEquivariant` | Any order-preserving operator that commutes with constant translation is sup-norm nonexpansive. |

This implication is an operator theorem. State-dependent row-stochasticity alone supplies neither
hypothesis.

### SQ-R1-04 — explicit state-dependent conservation contract

| Declaration | Plain-language certificate |
|---|---|
| `StateDependentStencil.update_eq_coefficientMatrix` | The shifted update equals multiplication by its induced state-specific coefficient matrix. |
| `StateDependentStencil.coefficientMatrix_rowStochastic` | The base weight assumptions make each induced matrix row sum to one. |
| `StateDependentStencil.update_massPreserving_of_inducedColumnStochastic` | If every induced matrix column also sums to one, the update preserves periodic mass. |

Column stochasticity is an additional hypothesis. It is not inferred from row stochasticity or from
the fact that each individual shift is a permutation.

### Negative control

`StateDependentNegativeControl.exists_switchingStencil_with_contract_failures` constructs one
two-cell state-dependent row-stochastic stencil whose update is not order preserving, not
translation equivariant, not sup-norm nonexpansive, and not mass preserving. This is a formal
boundary witness, not a claim that all state-dependent stencils fail those properties.

## Non-vacuity and boundary evidence

- `Tests/R1Grid.lean` checks one- and two-cell positive grids and both identity and neighbor cyclic
  shifts.
- `Tests/R1Convex.lean` instantiates the broad interface on a one-cell state and exercises local
  range and positivity conclusions.
- `Tests/R1OperatorContracts.lean` instantiates a two-cell averaging stencil, checks both updated
  cells, exercises all four fixed contracts, validates a one-cell induced-column-stochastic
  instance, and imports the complete switching negative control.
- `Tests/R1AxiomAudit.lean` exposes all twelve signed theorem targets through the machine-failing
  public axiom audit.

Boundary weights include the unit weights in the one-cell examples and the switching stencil's zero
and one coefficients. The grid representation requires `cells > 0`, so `ZMod 0` cannot instantiate
`PeriodicGrid`. All shifts are explicit additions in `ZMod G.cells`.

## Proof-production telemetry

Proof production is not classified as an `other-non-review` process event. The four external
Best-of-2 calls are primary `proof-search-checkpoint` reviews with unique batch IDs and one
designated statement owner per task-level batch. The narrow Luna call has the measured 1200-second
runtime; the other external batch runtimes were not measured. The retained deterministic local
proof construction is partitioned into one batch per signed theorem target; its attempt counts,
runtime, and exact runtime model were not measured and remain blank or `unknown` rather than being
invented. The companion Best-of-2 row records candidate-selection orchestration only and duplicates
none of those proof-search intervals.

The intermediate public axiom audit caught a `native_decide` generated axiom in the negative-control
proof. The proof was changed to kernel `decide`; the release-order audit below then passed with the
exact public allowlist. This was a proof-trust-boundary catch, not an intent-to-statement defect.

## Controlled gates

| Gate | Status | Evidence |
|---|---|---|
| `operator-sign-off` | complete | exact v1 digest approved by the Operator at `2026-07-20T10:20:42Z` |
| `adversarial-statement-audit` | complete | fresh GPT-5.6 Sol xhigh returned `APPROVE`, with no findings and full SQ-R1-01–04 coverage, at `2026-07-20T09:11:30Z` |
| `independent-review` | complete | fresh GPT-5.6 Sol xhigh session `019f7f6c-c039-7772-bae2-da761d9191e8` approved the implementation, tests, CI, axiom surface, and records with no findings at `2026-07-20T12:15:19Z` |
| `axiom-audit` | complete | release-order `lake build --wfail` and all eight fatal-warning acceptance modules passed after independent review at `2026-07-20T12:26:30Z` |
| `semantic-audit` | complete | fresh GPT-5.6 Sol xhigh session `019f7f74-9789-7581-93bf-6cb992b59a47` approved all twelve targets, matrix orientation, duplicate-offset handling, hypotheses, and claim boundaries at `2026-07-20T12:20:45Z` |
| `counterexample-boundary-audit` | complete | fresh GPT-5.6 Sol xhigh session `019f7f76-377f-7553-ad16-f32694f35a52` approved all twelve targets, tiny grids, cyclic wraparound, matrix/conservation use, and the four-failure switching witness at `2026-07-20T12:25:07Z` |

## Claim boundary

These are real-number finite-grid interface certificates for project-defined updates. R1 does not
claim a complete Lanyon update, a generated solver, verified C, IEEE-754 correspondence, TVD,
convergence, or a novel numerical-analysis theorem.
