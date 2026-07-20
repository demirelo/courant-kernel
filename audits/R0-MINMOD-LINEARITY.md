# Audit record: R0-MINMOD-LINEARITY v1

**Informal spec:** `R0-calibration-v1`

**Local declaration:**
`CertifiedNumerics.Lanyon.LinearAdvection1D.minmod_reconstruction_linearity`

**Signed statement-bundle digest:**
`72c35a216301fdcfe8145e52d352fd3b551976144a17dc8d47baa41eea0a6d7e` (canonical UTF-8
bundle bytes are reproduced in `specs/R0-calibration.md`)

**Post-proof evidence bundle:** `R0-evidence-v2`,
`7f0f9c76a8a8be5adcf95f4310ec7af6efdafc45a2dabcf90aed180d09b00b9d` (canonical encoding and
membership are documented in `docs/R0-EVIDENCE-BUNDLE.md`; the prior v1 digest remains historical
provenance)

## Immutable statement

```lean
theorem minmod_reconstruction_linearity (u d : ℝ) :
    leftReconstruction (u - d) u (u + d) =
        u - ((1 : ℝ) / 2) * d ∧
      rightReconstruction (u - d) u (u + d) =
        u + ((1 : ℝ) / 2) * d
```

## Source and boundary audit

The frozen source is `proofs/linear_advection_1d.lean` at commit
`3d19be11e101121d8187230977f5a5aeba0daefe`, blob
`df748b9f7f19c5e66d8ea5f7371ca00609af2ad5`: reconstructions 377–403 and linearity
theorems 429–458. The local minmod and half-slope reconstructions are exact real-valued
transcriptions. Conjoining the two source equalities preserves both results without changing the
universal real domain.

Required boundary evidence covers positive, negative, and zero `d`, both conjunction projections,
the exact left/right signs, and rejection of any claim about a fully discrete minmod update.

## Controlled gates

| Gate | Status | Evidence |
|---|---|---|
| `operator-sign-off` | complete | exact digest approved by the Operator at `2026-07-19T20:47:01Z` |
| `adversarial-statement-audit` | complete | fresh GPT-5.6 Sol xhigh review returned APPROVE at `2026-07-19T21:49:20Z` |
| `independent-review` | complete | v2-bound fresh GPT-5.6 Sol xhigh review approved at `2026-07-20T02:23:48Z` |
| `axiom-audit` | complete | v2-bound release-order rerun passed at `2026-07-20T02:24:29Z`, after independent review |
| `semantic-audit` | complete | v2-bound fresh GPT-5.6 Sol xhigh source/claim review approved at `2026-07-20T02:33:58Z` |
| `counterexample-boundary-audit` | complete | v2-bound fresh GPT-5.6 Sol xhigh boundary review approved at `2026-07-20T02:31:41Z` |

The append-only primary log records one no-defect review row for each completed gate and is the
authoritative event record. Historical post-proof tips whose exact working-tree snapshots could not
be reconstructed are explicitly corrected to `repository_revision=unknown`; their original bytes
remain present, and the later rows above bind the canonical evidence bundle.

## Claim boundary

This is a real-number reconstruction identity. It is not a fully discrete conservation or TVD
theorem, an exact generated-solver or driver equivalence theorem, C conformance, or IEEE-754
correspondence.
