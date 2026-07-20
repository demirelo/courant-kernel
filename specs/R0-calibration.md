# R0 calibration specification

**Informal specification:** `R0-calibration-v1`

**Statement versions:** `R0-FLUX-FLUCTUATION` v1 and `R0-MINMOD-LINEARITY` v1

**Source freeze:** `lanyonai/AdvectionDiffusion` commit
`3d19be11e101121d8187230977f5a5aeba0daefe`, file
`proofs/linear_advection_1d.lean`, blob
`df748b9f7f19c5e66d8ea5f7371ca00609af2ad5`

## Purpose and claim boundary

R0 calibrates the local notation and production protocol by re-proving two published
component-level identities over the real numbers. It is an engineering and source-conformance
artifact, not new numerical analysis.

R0 does not establish a fully discrete conservation theorem, an exact generated-solver or driver
equivalence theorem, C conformance, or IEEE-754 correspondence. The public repository provides the
component definitions used here but no complete simulation driver. Direct treatment of the
zero-velocity numerical scheme belongs to R2 and is not inferred from the published wave family.

## Source-to-local map

The local module is `CertifiedNumerics/Lanyon/LinearAdvection1D.lean`, in namespace
`CertifiedNumerics.Lanyon.LinearAdvection1D`.

| Component | Frozen source lines | Local declaration | Status |
|---|---:|---|---|
| Physical flux | 24–30 | `physicalFlux` | exact real-valued transcription `a * u` |
| Wave family | 156–172 | `wave1`, `wave2` | exact transcription, including division by `|a|` |
| Speeds | 240–250 | `speed1`, `speed2` | exact transcription `-|a|`, `|a|` |
| Fluctuations | 264–278 | `leftFluctuation`, `rightFluctuation` | exact min/max transcription |
| Flux jump and sum | 310–332 | `fluxJump` and the local sum | exact component transcription |
| Source conservation result | 340–364 | `fluxJump_eq_fluctuationSum` | local proof of the source identity |
| Minmod reconstructions | 377–403 | `minmod`, `leftReconstruction`, `rightReconstruction` | exact real-valued transcription |
| Source linearity results | 429–458 | `minmod_reconstruction_linearity` | local conjunctive restatement and proof |

## Immutable v1 statement bundle

The shared sign-off digest
`72c35a216301fdcfe8145e52d352fd3b551976144a17dc8d47baa41eea0a6d7e` is SHA-256 over the
UTF-8 bytes of the following block exactly as displayed, including its final newline. It binds both
v1 statements as one review bundle; it is not a per-theorem digest.

```lean
namespace CertifiedNumerics.Lanyon.LinearAdvection1D

theorem fluxJump_eq_fluctuationSum (a uL uR : ℝ) (ha : a ≠ 0) :
    fluxJump a uL uR =
      leftFluctuation a uL uR + rightFluctuation a uL uR

theorem minmod_reconstruction_linearity (u d : ℝ) :
    leftReconstruction (u - d) u (u + d) =
        u - ((1 : ℝ) / 2) * d ∧
      rightReconstruction (u - d) u (u + d) =
        u + ((1 : ℝ) / 2) * d

end CertifiedNumerics.Lanyon.LinearAdvection1D
```

The flux theorem keeps `ha : a ≠ 0` because the published wave decomposition divides by `|a|` and
the upstream theorem assumes both wave speeds are nonzero. Lean's totalized division does not widen
the intended source domain. The reconstruction theorem conjoins the two universally quantified
published equalities without changing their domain or conclusions.

## Proof routes

This section is a retrospective implementation record, not part of the signed statement bundle.

- For `fluxJump_eq_fluctuationSum`, the proof uses `ha` to obtain `0 < |a|` via
  `abs_pos.mpr`, unfolds the frozen component definitions, reduces the `min` and `max` branches
  from that positivity, clears the nonzero denominator with `field_simp`, and closes the remaining
  polynomial identity with `ring`.
- For `minmod_reconstruction_linearity`, `constructor <;> simp` unfolds `minmod` and the two
  reconstruction definitions, proves the resulting `minmod d d = d` simplifications, and closes
  both conjuncts by arithmetic normalization.

## Acceptance obligations

- The exact signatures above elaborate unchanged and the implementation contains no `sorry`,
  `admit`, or project-defined axiom.
- Flux acceptance covers positive and negative nonzero speeds and equal left/right states.
- Reconstruction acceptance covers positive, negative, and zero `d`, with both conjuncts used.
- An elaboration-time axiom audit permits only `propext`, `Classical.choice`, and `Quot.sound`, and
  rejects `sorryAx` and any project-defined axiom.
- The inventory, per-statement audits, primary event log, local declarations, and this specification
  agree before R0 is declared complete.

## Release status

Both `R0-FLUX-FLUCTUATION` v1 and `R0-MINMOD-LINEARITY` v1 completed all six
`CN-00-v9` controlled statement-review gates with no defect recorded. For each statement, a
release-order axiom audit was rerun after independent review; earlier preliminary and superseded
provenance remains preserved in the append-only primary log. The per-statement audit records and
`logs/formalization-events.csv` are the authoritative gate evidence.
