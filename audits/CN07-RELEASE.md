# CN-07 aggregate release audit

> **Post-release naming note (2026-07-21):** the public project was renamed from Certified
> Numerics to Courant Kernel after CN-07 merged. The frozen hashes below bind the pre-rename release
> snapshot merged as `18c27419b2a05401480d4a68bb1288cc24c85a02`; documentation-only naming
> changes do not retroactively alter that reviewed evidence. See `docs/PROJECT-IDENTITY.md`.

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
- PR CI run `29830459676` on `575206ac4b183f9f1b04f54d6ea234c4e9c0a2bf` passed the Lean build
  and all 30 acceptance modules, then failed the byte-exact reproduction gate because macOS and
  Linux `libm` produced different order-`1e-15` binary64 mass residuals. The repair uses the already
  declared `2e-13` tolerance as a textual-zero canonicalization boundary and adds a focused boundary
  test. Merge was held for a fresh review of the repaired exact snapshot.
- The sixth fresh Sol xhigh review approved exact repair commit
  `310c3a99f3aa781d34c398c3943803603ef23c2d` with zero Standards and Spec findings after checking
  Linux/macOS freshness, the tolerance boundary, regression coverage, append-only failed-CI evidence,
  exact hashes, claim boundaries, and the unchanged Lean/test/toolchain/CI tree. It authorizes the
  metadata-only review closure, push, green-CI-gated merge, and post-merge `main` verification.
- PR CI run `29832191784` on `7ea03cd0ef8e049bc4b3f8a9adb3afa69c74a943` passed the repaired
  Linux reproduction check, warning-fatal Lean build, and all 30 acceptance modules. It then exposed
  that the telemetry validator cannot verify one historical abbreviated-to-full Git identity in the
  default depth-one checkout. A controlled shallow clone reproduces the failure and passes after
  `git fetch --unshallow`; CI now requests `fetch-depth: 0`. Both failed runs remain process evidence
  without release credit, and the CI-only change requires fresh exact-snapshot review.
- The seventh fresh Sol xhigh review approved exact CI repair commit
  `8a06f1b83e8cc87bef04193d661226e9954246ac` with zero Standards and Spec findings after reproducing
  the shallow failure/full-history pass and checking workflow syntax, exact counts and hashes,
  append-only failures, and unchanged Lean, reproduction, analyzer/schema/test, and claim surfaces.
  It authorizes only the metadata review closure, push, green-CI-gated merge, and `main` verification.

## Frozen evidence hashes

| Artifact | SHA-256 |
|---|---|
| `specs/CN07-RELEASE-SCOPE-v1.md` | `410f7983d6eff58c2913ab3aaaf7e943ad3ccf6502f5156889cd7af4a62e9b90` |
| `specs/PRODUCTION-PROTOCOL.md` | `73c11e87787bef902283177d2e80b02d1da1b085dd86ab0ba16e5f4e008351c8` |
| `experiments/reproduce.py` | `9bbedc8eb634712a4c981b189b6eaaab29f84bb800fc6d9d111b9d56b1afebf2` |
| `experiments/analyze_telemetry.py` | `686f2508d62e0ab6d85c2d7aae6cc8978b2d70c202d275d3bd49f2cee546d3f3` |
| `experiments/test_reproductions.py` | `29f423eec41ace783e1b70445cec6b9a33efc3432949574297cc778b4bb3033c` |
| `experiments/results/summary.csv` | `432dfd96238ac34bb937228f552fd3af43b3d127051582b8608d680851122af9` |
| `experiments/results/summary.json` | `cbcfd245804ba84b854b2fa21d6fdccabff35c631b6699f1687d5305bdd64d43` |
| `experiments/results/traces.csv` | `2fb3c2ab709192f664d0fa702688e3253e3aca71e677f910b9a00fbc85ea072c` |
| `experiments/results/telemetry-summary.json` | `ea35ad54cd558fcfcafe7c9a39905203d9dda836607cf206c5af360469a217dc` |

## Gate record

The following fields are finalized only on the exact release snapshot:

- numerical scenario and invariant checks: pass; 11 scenarios
- telemetry chain/schema/denominator validation: pass after the first independent review repair;
  925 active primary and 91 active process chains after retaining both PR CI failures and the
  successful sixth and seventh reviews
- committed-output byte comparison: pass on macOS and Linux Python; twenty-eight focused tests
- placeholder and repository-hygiene scan: pass; production Lean has no placeholders and the
  protected Lean/test/toolchain tree is unchanged from merged CN-06
- theorem inventory/source-map cross-check: pass after the aggregate check found and repaired the
  missing explicit R2 certificate-binding section; all R0--R5 theorem groups are now represented
- public/protected axiom audit: pass through the ordered R0--R5 acceptance modules
- warning-fatal `lake build`: pass; 8,568 jobs on exact twice-repaired pre-metadata commit
  `a82554704596a5fe4a3ae2d56fe1f8965f107c1e`
- all 30 Lean acceptance modules: pass with warnings fatal on the same exact twice-repaired snapshot
- fresh independent release review: pass on exact CI repair commit
  `8a06f1b83e8cc87bef04193d661226e9954246ac`; the sixth review approved its executable predecessor,
  while the fifth pre-CI approval and four earlier blocks remain as process evidence
- PR CI: the first run exposed the repaired binary64 serialization; the second proved that repair but
  exposed the shallow-history precondition. The full-history retry and post-merge `main` CI passed;
  CN-07 merged as `18c27419b2a05401480d4a68bb1288cc24c85a02`.

CN-07 is published as PR #10 and release-authorized on the reviewed full-history repair. PR CI,
merge, and post-merge `main` verification are complete. A failed review or build is retained as
process evidence and receives no release credit.

## Claim decision

The completed R5 certificate keeps the full D2/D4 path in scope. R6/SSP-RK2 remains explicitly
optional/deferred and is not needed for this release. Public wording is limited to an engineering
artifact with an instrumented production protocol, exact-real certificates for the named
reconstructed schemes, deterministic selected reproductions, and the limitations in
`docs/REAL-VS-FLOAT.md`.
