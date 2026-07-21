# Audit record: R5-MINMOD v1

**Informal spec:** `specs/R5-minmod.md`

**Signed statement bundle:** `specs/R5-STATEMENTS-v1.txt`

**SHA-256:** `2c28314c172c64cadeec257112245d6ca5c7b213162b1380ff7f7d606d014a45`

The digest binds seventeen public definition commitments and thirty-seven theorem targets for the
frozen minmod-reconstructed forward-Euler update, its reusable limiter lemmas, its state-dependent
Harten realization, and its exact four-cell CFL boundary family. A fresh GPT-5.6 Sol xhigh
adversarial pre-proof audit (`/root/cn06_statement_audit_draft`) approved the exact bytes without
findings at `2026-07-21T07:43:01Z`. The Operator approved the same digest at
`2026-07-21T07:47:44Z`. No R5 proof search preceded either gate.

## Claim groups

### SQ-R5-01 — published reconstruction and project-selected update

Ten targets connect the pinned Lanyon minmod reconstruction to periodic cell slopes, freeze the
left and right interface states, split the signed-upwind flux and conservative update by velocity
sign, and retain direct zero-velocity, zero-time, and constant-state behavior. Published
reconstruction components remain distinct from the project-selected interface composition, flux,
spatial operator, and forward-Euler time update.

### SQ-R5-02 — reusable limiter and safe-ratio lemmas

Fourteen targets cover minmod interval and sign properties, both neighboring-difference slope
bounds, sign agreement, zero at extrema, the two zero slopes adjacent to a zero interface
difference, the safe normalized slope jump, its exact multiplication identity, and the resulting
factor bounds and realization identities. The ratio definition has an explicit zero branch; no
theorem assumes a cell difference is nonzero.

### SQ-R5-03 — state-dependent Harten realization

Eight targets expose the derived `lambda <= 2/3` consequence, both velocity branches and the exact
zero-velocity coefficient witness, universal realization, admissibility under
`3 * lambda <= 2`, the intended certificate witness, and the final TVD theorem. Positive velocity
activates only `D = lambda * (1 + r)`; negative velocity activates only
`C = lambda * (1 - r)`.

### SQ-R5-03 (continued) — exact uniform-CFL boundary

Five targets freeze the four-cell periodic state `(0, 1, 0, -1)`, its initial variation `4`, the
exact formula `TV(update) = 6 * dt` for `dt >= 1/2` at `a = dx = 1`, equality at `dt = 2/3`, strict
growth above that endpoint, and failure of TVD there. Together with the universal sufficient
theorem, this supports sharpness of the uniform `2/3` constant for this exact reconstructed
forward-Euler scheme only; it is not a necessity theorem for Harten coefficients in general.

## Protected-oracle status

The following files are protected from proof-producing agents after Operator sign-off:

| File | SHA-256 | Pre-proof state |
|---|---|---|
| `Tests/R5Signatures.lean` | `63995e11594e91c81405c75715ed3124bc7dba1a850633b3d879e4211230778b` | green; exact definition and theorem surface |
| `Tests/R5Scheme.lean` | `00d3a1d835cf920c6d2355dffbc4a58e6613b4c262e8ae88311ade3e1908d31f` | green; source composition, signs, constants, and one-cell behavior |
| `Tests/R5Limiter.lean` | `5e1dd1edcc64c0f1a3c00926aa27aaa4472b47b7a8fab941e88d4fbd8c6db610` | green; extrema, zero differences, and limiter bounds |
| `Tests/R5Certificate.lean` | `1401eea184072272328732c55152bd9eb4a3cdacdef52cac1bef9101122afe88` | green; both signs, endpoint admissibility, realization, and TVD surface |
| `Tests/R5Boundary.lean` | `f5374dfcb1eb1cdee600d71c36b9e5e18fa26f320b58e2790ead7bf6e2248fec` | green; factor saturation, endpoint equality, and above-bound growth |
| `Tests/R5AxiomAudit.lean` | `d80fc3ceea820a23ba0a8aafc5cedb90de93db005b1a8fbc3fa165a0aa2c4b18` | expected RED; first target contains `sorryAx` |

The signature oracle contains exact type and body commitments for all seventeen definitions and
exact types for all thirty-seven theorem targets. The protected and public axiom lists contain the
same thirty-seven targets in the same order. The expected pre-proof failure is:

```text
CertifiedNumerics.Minmod.leftReconstruction_eq_slope contains sorryAx
```

Turning that failure green without changing the signed statement bundle or protected oracle is the
proof-stage acceptance condition.

## Adversarial statement audit

The fresh reviewer recomputed the interface algebra independently and confirmed:

1. positive periodic indexing and exact source slope arguments;
2. correct cell and interface reconstruction orientation;
3. correct signed-upwind flux and conservative-update signs for both velocity branches;
4. explicit and valid `a = 0` behavior;
5. a genuine zero-difference branch with both adjacent slopes forced to zero;
6. shared-interface slope bounds giving `-1/2 <= r <= 1/2`;
7. factors in `[1/2, 3/2]` and the derived condition `3 * lambda <= 2`;
8. universal coefficient realization before the R4 certificate is invoked;
9. exact variation `4` initially and `6 * dt` after the four-cell update for `dt >= 1/2`; and
10. claim boundaries excluding generated-driver equivalence, C or floating-point behavior,
    diffusion, SSP-RK2, convergence, accuracy order, broader necessity, and mathematical novelty.

This audit and the exact Operator approval authorize proof search against the immutable bundle and
protected oracle. They grant no proof, Builder, independent-review, or release credit.

## Proof-stage evidence

All thirty-seven theorem targets and the proof-bearing `certificate` definition are proved in the
selected controller fallback. The exact approved bundle and all six protected files retain the
hashes above. A warning-fatal `lake build` completes 8,568 jobs, the six R5 acceptance modules pass,
and both the protected and public thirty-seven-target axiom audits are green. No `sorry`, `admit`,
unsafe declaration, native-computation axiom, or project-defined axiom remains in R5.

The configured Builder pair did not yield a comparable pair. Venice GLM 5.2 failed credential
preflight before repository context left the machine. GPT-5.6 Luna xhigh returned an incomplete
candidate after 2,667 seconds with four counterexample-tail obligations still containing `sorry`;
it was not committed or selected. The controller fallback was selected without model substitution,
Builder credit, or Best-of-2 credit.

Fresh GPT-5.6 Sol xhigh reviews approved the proof semantics at `2026-07-21T08:36:12Z` and the
counterexample/boundary behavior at `2026-07-21T08:39:20Z`. Both independently recovered the
four-cell update

```text
(-3*dt/2, 1-dt/2, 3*dt/2, -1+dt/2)
```

for `a = dx = 1`, its exact variation `6*dt` for `dt >= 1/2`, endpoint equality at `dt = 2/3`,
and strict growth above the endpoint. The first independent implementation review at
`2026-07-21T08:41:57Z` found no mathematical or Lean defect but blocked README/CI acceptance-module
parity. The six missing README entries are repaired; no controlled independent-review credit is
recorded from that pass. The next independent review at `2026-07-21T09:01:55Z` passed the complete
technical and 30-module matrix but found that the failed Luna proof attempt was represented only in
companion telemetry. A designated primary proof-search owner now holds the sole 2,667-second
interval, and a superseding companion correction leaves its duration blank. A fresh independent
retry at `2026-07-21T09:15:48Z` approved the repaired immutable snapshot and supplied no-defect
evidence for all thirty-seven statements. All six controlled gates are complete. The separate
release-order warning-fatal build completed 8,568 jobs and all thirty acceptance modules passed.
The first release-only audit at `2026-07-21T09:36:06Z` found no technical defect but blocked the
now-repaired `SQ-R5-04` heading, which contradicted the authoritative three-identity campaign and
source map. That pass receives no release credit. The fresh release-only retry at
`2026-07-21T09:49:43Z` approved the exact repaired snapshot for PR publication with CI required
before merge; no Builder, Best-of-2, or additional controlled-gate credit is granted.
