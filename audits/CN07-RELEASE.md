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

## Builder audit history

- The configured Venice GLM 5.2 lane was unavailable because no credential resolved; no repository
  context reached that provider and no substitution or Best-of-2 credit is claimed.
- GPT-5.6 Luna blocked the first candidate on missing exact 44/21-column schema and categorical
  validation. The repair added exact headers, row-width checks, controlled domains, amendment/version
  closure, and negative mutation tests.
- The next Luna pass found a stale 17-vs-12-digit documentation statement. The documentation-only
  closure at `ffd91869785bdd2b64aa9457be0333515d547353` passed. This is Builder evidence only, not the
  independent release review.

## Independent review history

- The first fresh Sol xhigh release review at `2c657579ceb7a95c2e8a66bc8e44a63330ca566a`
  found that the telemetry analyzer did not yet enforce stable correction tuples, all-row
  validation, amendment ordering/closure, or blank batch rejection; it also found the incomplete
  rung domain and stale CN-06 campaign status. The failed review is retained only as process
  evidence and grants no release credit.
- The repair at `82b071994276fc04795bdca6499b3804e01f1961` validates all rows before selecting active tips, enforces both frozen stable tuples
  with only the verified Git-object canonicalization exception, closes the amendment and batch
  rules, admits exactly `CN-00` and `R0`--`R7`, and adds focused negative tests. Fresh independent
  retry approval remains required.

## Frozen evidence hashes

| Artifact | SHA-256 |
|---|---|
| `specs/CN07-RELEASE-SCOPE-v1.md` | `410f7983d6eff58c2913ab3aaaf7e943ad3ccf6502f5156889cd7af4a62e9b90` |
| `experiments/reproduce.py` | `3880b6c348c0cad81f8f9c86ce4e32500e039b64c86d0f73832d339e4bdea3a9` |
| `experiments/analyze_telemetry.py` | `63438f86ea8e2a96ed325cbe43dfec067396cda0ef006d1c312068139c133125` |
| `experiments/test_reproductions.py` | `fc23b4493e81653fafd1291c008a81408a596640a328c8a8b74d1aae3ffd7342` |
| `experiments/results/summary.csv` | `3a81bd77a5d6f31e0a56b6f3630b7803136677c3f3ba32f48a4a457af83505d5` |
| `experiments/results/summary.json` | `db95aacfbe4df970fb8c31ed26b082bdb8f4f0b1b38ccdf6ada6a8f062580589` |
| `experiments/results/traces.csv` | `2fb3c2ab709192f664d0fa702688e3253e3aca71e677f910b9a00fbc85ea072c` |
| `experiments/results/telemetry-summary.json` | `9702f8af7c3f1aa210e462387f110ef5680a0139aa0ac8f1ba803ee4b8519f4c` |

## Gate record

The following fields are finalized only on the exact release snapshot:

- numerical scenario and invariant checks: pass; 11 scenarios
- telemetry chain/schema/denominator validation: pass after the first independent review repair;
  925 active primary and 79 active process chains
- committed-output byte comparison: pass; eighteen focused tests
- placeholder and repository-hygiene scan: pass; production Lean has no placeholders and the
  protected Lean/test/toolchain tree is unchanged from merged CN-06
- theorem inventory/source-map cross-check: pass after the aggregate check found and repaired the
  missing explicit R2 certificate-binding section; all R0--R5 theorem groups are now represented
- public/protected axiom audit: pass through the ordered R0--R5 acceptance modules
- warning-fatal `lake build`: pass; 8,568 jobs on exact repaired pre-metadata commit
  `91aa67abb476b983e06aae802a3883d71b625490`
- all 30 Lean acceptance modules: pass with warnings fatal on the same exact repaired snapshot
- fresh independent release review: first review blocked and is retained as process evidence; the
  repaired exact snapshot requires a fresh retry
- PR CI, merge, and post-merge `main` CI: pending

Until those entries are replaced by exact evidence, CN-07 is not release-authorized. A failed review
or build is retained as process evidence and receives no release credit.

## Claim decision

The completed R5 certificate keeps the full D2/D4 path in scope. R6/SSP-RK2 remains explicitly
optional/deferred and is not needed for this release. Public wording is limited to an engineering
artifact with an instrumented production protocol, exact-real certificates for the named
reconstructed schemes, deterministic selected reproductions, and the limitations in
`docs/REAL-VS-FLOAT.md`.
