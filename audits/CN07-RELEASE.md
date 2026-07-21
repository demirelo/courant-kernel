# CN-07 aggregate release audit

## Ownership boundary

CN-07 aggregates evidence; it does not regenerate, supersede, or take ownership of theorem-level
artifacts from earlier campaign items.

| Campaign item | Owned evidence | Release status |
|---|---|---|
| CN-01 / R0 | `audits/R0-FLUX-FLUCTUATION.md`, `audits/R0-MINMOD-LINEARITY.md` | complete |
| CN-02 / R1 | `audits/R1-FOUNDATION.md` | complete |
| CN-03 / R2 | `audits/R2-UPWIND.md` | complete |
| CN-04 / R3 | `audits/R3-ADVECTION-DIFFUSION.md` | complete |
| CN-05 / R4 | `audits/R4-HARTEN.md` | complete |
| CN-06 / R5 | `audits/R5-MINMOD.md` | complete |

The canonical declaration list and status are in `docs/THEOREM-INVENTORY.md`; component and project
choice provenance are in `specs/SOURCE-MAP.md`; statement-review and process evidence remain in
their two frozen CSV logs.

## CN-07 evidence

- Scope: `specs/CN07-RELEASE-SCOPE-v1.md`
- Reproduction runner and tests: `experiments/`
- Exact committed outputs: `experiments/results/`
- Figures: `experiments/figures/`
- Instrumented case study: `docs/INSTRUMENTED-CASE-STUDY.md`
- Arithmetic/implementation boundary: `docs/REAL-VS-FLOAT.md`

## Gate record

The following fields are finalized only on the exact release snapshot:

- numerical scenario and invariant checks: pending
- telemetry chain/schema/denominator validation: pending
- committed-output byte comparison: pending
- placeholder and repository-hygiene scan: pending
- theorem inventory/source-map cross-check: pending
- public/protected axiom audit: pending
- warning-fatal `lake build`: pending
- all 30 Lean acceptance modules: pending
- fresh independent release review: pending
- PR CI, merge, and post-merge `main` CI: pending

Until those entries are replaced by exact evidence, CN-07 is not release-authorized. A failed review
or build is retained as process evidence and receives no release credit.

## Claim decision

The completed R5 certificate keeps the full D2/D4 path in scope. R6/SSP-RK2 remains explicitly
optional/deferred and is not needed for this release. Public wording is limited to an engineering
artifact with an instrumented production protocol, exact-real certificates for the named
reconstructed schemes, deterministic selected reproductions, and the limitations in
`docs/REAL-VS-FLOAT.md`.
