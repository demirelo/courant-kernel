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
  retry approval remained required.
- The next fresh Sol xhigh review at `9e712641366dc74d93351bbdb142af800c66226b`
  found four additional release-contract gaps: parsed rather than byte-exact CSV headers and no
  final-newline check; reuse of the primary closed role enum for the open process-role domain; no
  rejection of an unamended defect followed by a later theorem review; and missing exact references,
  max error, and endpoint range checks for the minmod boundary pair. The failed review grants no
  release credit. All four findings are repaired with focused negative or exact-reference tests;
  another fresh exact-snapshot review remained required.
- The third fresh Sol xhigh review at `2c23ac656990fc661fd259faed2e83a92ae6ae74`
  approved every executable, Lean, telemetry, provenance, and hygiene gate but found that the
  case-study table still reported `n/a` rather than exact zero for the two repaired minmod max
  errors. Both cells now match the authoritative CSV/JSON; the failed review grants no release
  credit, and another fresh exact-snapshot review remains required.
- The fourth fresh Sol xhigh review at `c781ac9e06938f7f75471171fda41558887f0f75`
  approved every numerical, Lean, schema, provenance, freshness, and hygiene check but found that
  eight historical release audits/reviews used `other-non-review` despite the dedicated `release`
  category. The failed review grants no release credit. The append-only repair retains every
  original row, supersedes the eight active tips under `release`/`release-gate`, documents the
  bounded category-correction exception, and adds three regression tests. Another fresh exact-
  snapshot review remains required.
- The fifth fresh Sol xhigh review at exact commit
  `ed3e3d2e31598d446ab300ca7efb847dc842384c` independently reconciled all eight corrections,
  976/99 physical rows, 925/86 active chains, 138 proof-batch owners, 128 theorem/axiom identities,
  30 README/CI modules, nine frozen hashes, all eleven numerical rows, claim boundaries, protected
  tree invariance, secrets, and Git integrity. It returned APPROVE with zero Standards and Spec
  findings and authorized only the successful review row plus derived telemetry/status closure,
  push, PR, merge after green CI, and post-merge `main` verification.

## Frozen evidence hashes

| Artifact | SHA-256 |
|---|---|
| `specs/CN07-RELEASE-SCOPE-v1.md` | `410f7983d6eff58c2913ab3aaaf7e943ad3ccf6502f5156889cd7af4a62e9b90` |
| `specs/PRODUCTION-PROTOCOL.md` | `73c11e87787bef902283177d2e80b02d1da1b085dd86ab0ba16e5f4e008351c8` |
| `experiments/reproduce.py` | `457202135792e1d5161a9061dbedab15de2ae95729d921cb0ffbac8f215825f2` |
| `experiments/analyze_telemetry.py` | `686f2508d62e0ab6d85c2d7aae6cc8978b2d70c202d275d3bd49f2cee546d3f3` |
| `experiments/test_reproductions.py` | `b0965a2413e50b2fadc9d2f7d49f1d4d637b12e11ef3d166204b6b9521ae73e5` |
| `experiments/results/summary.csv` | `24b235081d468f8e4796cf0c336be2e90b13d461acc5942c6fe7a73142ecbc8d` |
| `experiments/results/summary.json` | `18c5f6ce1752b4da1247309ffd28f8b7de97fa53f17f77088710a8eaceb86265` |
| `experiments/results/traces.csv` | `2fb3c2ab709192f664d0fa702688e3253e3aca71e677f910b9a00fbc85ea072c` |
| `experiments/results/telemetry-summary.json` | `86c77e88999b72355e2151d580d2c93a913304bca4dcb69fb2525f2ecdc9cd49` |

## Gate record

The following fields are finalized only on the exact release snapshot:

- numerical scenario and invariant checks: pass; 11 scenarios
- telemetry chain/schema/denominator validation: pass after the first independent review repair;
  925 active primary and 87 active process chains after the authorized successful review row
- committed-output byte comparison: pass; twenty-seven focused tests
- placeholder and repository-hygiene scan: pass; production Lean has no placeholders and the
  protected Lean/test/toolchain tree is unchanged from merged CN-06
- theorem inventory/source-map cross-check: pass after the aggregate check found and repaired the
  missing explicit R2 certificate-binding section; all R0--R5 theorem groups are now represented
- public/protected axiom audit: pass through the ordered R0--R5 acceptance modules
- warning-fatal `lake build`: pass; 8,568 jobs on exact twice-repaired pre-metadata commit
  `a82554704596a5fe4a3ae2d56fe1f8965f107c1e`
- all 30 Lean acceptance modules: pass with warnings fatal on the same exact twice-repaired snapshot
- fresh independent release review: pass on exact repaired commit
  `ed3e3d2e31598d446ab300ca7efb847dc842384c`; four earlier blocks remain as process evidence
- PR CI, merge, and post-merge `main` CI: pending

CN-07 is release-authorized for PR publication. Merge remains conditional on green PR CI, followed
by post-merge `main` CI verification. A failed review or build is retained as process evidence and
receives no release credit.

## Claim decision

The completed R5 certificate keeps the full D2/D4 path in scope. R6/SSP-RK2 remains explicitly
optional/deferred and is not needed for this release. Public wording is limited to an engineering
artifact with an instrumented production protocol, exact-real certificates for the named
reconstructed schemes, deterministic selected reproductions, and the limitations in
`docs/REAL-VS-FLOAT.md`.
