# Audit record: R4-HARTEN v1

**Informal spec:** `specs/R4-harten.md`

**Signed statement bundle:** `specs/R4-STATEMENTS-v1.txt`

**SHA-256:** `bf0097afecdb14c31da247b96be155a62621668a98988d5b83de85fd46979b58`

The digest binds sixteen public definition commitments and thirty-one theorem targets for the
state-dependent Harten TVD certificate interface. The Operator approved these exact bytes at
`2026-07-21T05:32:04Z`. A fresh GPT-5.6 Sol xhigh pre-proof audit (`/root/cn05_statement_audit_draft`)
approved the same bytes without findings at `2026-07-20T22:21:36Z`. No R4 proof search preceded
either gate.

## Claim groups

### SQ-R4-01 — periodic difference and variation

The five targets freeze the periodic forward difference, arbitrary cyclic reindexing, shift
covariance and total-variation invariance, nonnegativity, and zero variation of constants. The grid
type remains strictly positive, so no `ZMod 0` case is admitted.

### SQ-R4-02 — state-dependent incremental metatheorem

The four core targets freeze the exact `j + 1`, `j`, `j - 1` difference identity, its pointwise
absolute-value bound, the cyclic-sum TVD result, and transport through universal realization. Both
coefficient functions have type `State G → Cell G → ℝ`; admissibility pairs `C u j + D u j` at the
same interface.

### SQ-R4-03 — signed-upwind and combined instantiations

Fourteen targets cover the positive and negative velocity branches, the exact zero-velocity
coefficients, universal realization, CFL-derived admissibility, certificate witness identity, and
TVD for both the existing signed-upwind update and the existing signed-upwind-plus-centered-
diffusion update.

### SQ-R4-04 — state-dependence and negative controls

Eight targets cover the genuinely state-dependent switching witness, its endpoint `C + D = 1`, its
certificate and TVD result, and the anti-diffusive witness. The exact two-cell unit spike grows from
total variation `2` to `6`, which rules out every possible `Certificate` for that operator rather
than only the displayed negative coefficient witness.

## Protected-oracle status

`Tests/R4Signatures.lean` freezes the sixteen definition types and bodies, all structure field
contracts, and the exact thirty-one theorem types. `Tests/R4Core.lean`,
`Tests/R4Instantiations.lean`, and `Tests/R4StateDependent.lean` exercise nonconstant and one-cell
grids, cyclic shifts, constants, both velocity signs, `a = 0`, CFL endpoints, state switching,
coefficient endpoint equality, and the exact anti-diffusive control. `Tests/R4AxiomAudit.lean`
machine-rejects `sorryAx` or any non-allowlisted axiom in every signed target.

Before proof production, the four behavioral/signature modules elaborated against the exact
declaration skeleton. The axiom module was a well-formed intentional RED oracle, failing first on
`PeriodicGrid.sum_cyclicShift contains sorryAx`. The first fresh cross-review blocked missing exact
constructor locks for the three approved structures. The repair added `Coefficients.mk`,
`Admissible.mk`, and `Certificate.mk` type checks without changing the bundle or production
definitions. The same reviewer approved the repaired oracle at `2026-07-21T05:40:14Z` with hashes:

- `Tests/R4Signatures.lean`: `8a88f3b3809c207d50bdc9fdcf62a878815fe1d408f80eae1a7814efe29b2501`
- `Tests/R4Core.lean`: `d47c99f8b2891ef8074f31b07e6fdcd81c140bcc0901386f19a30ee795ce511f`
- `Tests/R4Instantiations.lean`: `51f15bf06e733d62b24e15787590eefa3225e08a1acf3e18d4143de0f67ba866`
- `Tests/R4StateDependent.lean`: `1d70ee4ec45d162e398e0f35c3a00a6bf49f7f6f3890500476583f5f243e8871`
- `Tests/R4AxiomAudit.lean`: `1050a40f7d9f309a250b1199edb31d2cf463492ab7c267568278be597d04e757`

Those five paths are immutable Builder grading inputs. No Builder patch touching them is accepted.

## Claim boundary

R4 proves a classical exact-real sufficient TVD condition and two existing reconstructed project
operator instantiations. It does not claim novelty of the numerical analysis, necessity or
sharpness of the coefficient inequalities, conservation from the state-dependent interface,
minmod certification, complete upstream-driver equivalence, generated-C correspondence,
floating-point correctness, convergence, or accuracy order.
