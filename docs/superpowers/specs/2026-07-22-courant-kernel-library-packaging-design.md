# Design: Package Courant Kernel as a reusable Lean library

Date: 2026-07-22
Status: Approved (scope + frozen-bundle path A)

## Goal

Turn the existing on-`main` proof corpus into a library that a stranger can
**find, depend on, and extend** — without adding any new numerical-analysis
mathematics. This is a distribution and discoverability job, not a proof job.

The single measure of success: a Lean user outside this repository can add
Courant Kernel as a Lake dependency, `import` it, define **their own** grid
operator, discharge the library's property hypotheses, and obtain a stability
theorem (`SupNormNonexpansive`) **for free** from the library's abstract lemma.

## Context

The library already elaborates cleanly under Lean `v4.31.0` + a pinned Mathlib.
Its reusable spine is `CertifiedNumerics/Grid.lean`:

- `PeriodicGrid`, `PeriodicGrid.Cell`, `PeriodicGrid.State`
- `GridOperator` and the property predicates `OrderPreserving`,
  `TranslationEquivariant`, `SupNormNonexpansive`, `MassPreserving`
- the abstract theorem
  `supNormNonexpansive_of_orderPreserving_of_translationEquivariant`

Scheme layers (`ConvexUpdate`, `Upwind`, `AdvectionDiffusion`, `Harten`,
`Minmod`) build on that spine; `Lanyon/` and `AxiomAudit` are provenance/audit
infrastructure. Discipline is enforced by frozen SHA-256 statement bundles
(`specs/R*-STATEMENTS-*.txt`), signature-pinning test modules
(`Tests/R*Signatures.lean`), an axiom-manifest checker, a contract checker, and
a de-identified methodology event log (`docs/methodology-events.jsonl`).

Two decisions are already locked by the user:

1. **Naming** — unify package, root module, and namespace on `CourantKernel`
   (the current split is package/namespace `CertifiedNumerics` vs. README brand
   "Courant Kernel").
2. **Shape** — ship the standalone reusable library now; carve a
   Mathlib-upstreamable slice as a *later* follow-up.

## Non-goals

- No new theorems, no changes to any proof body or statement *mathematics*.
- No Mathlib PR in this pass (deferred follow-up).
- No automated Reservoir *submission* (leave the package submission-ready; the
  final registry click is a manual user step).
- No floating-point / IEEE-754 work (that is a separate, larger direction).
- Task 3 ("publish the measurement side") stays dropped for now; it is revisited
  at the reassess gate.

## Workstreams

### 1. Identity rename: `CertifiedNumerics` → `CourantKernel`

Scope: 492 occurrences across 59 files. Purely mechanical, and strongly netted
by `lake build --wfail`, the signature modules, the axiom-manifest checker, and
the contract checker — any missed occurrence fails a gate rather than passing
silently.

Concrete moves:

- Rename directory `CertifiedNumerics/` → `CourantKernel/` (via `git mv`).
- Rename root module `CertifiedNumerics.lean` → `CourantKernel.lean`.
- Replace `namespace CertifiedNumerics` / `open CertifiedNumerics` / qualified
  references / `import CertifiedNumerics.*` across all `.lean`, `.py`, `.md`,
  `.toml`, `.json` files.
- `CertifiedNumerics/Prelude.lean`'s `packageName` string → `"CourantKernel"`.
- `AxiomAudit.lean` (137 occurrences of fully-qualified declaration names) and
  the `Tests/R*AxiomAudit.lean` modules update in lockstep.

Retire the "Lake package and Lean namespace remain `CertifiedNumerics` for API
compatibility" note in the README — there are no external dependents yet, so
there is no compatibility to preserve.

### 2. Frozen statement bundles — formal amendment (path A)

The signed `specs/R*-STATEMENTS-*.txt` bundles literally contain
`namespace CertifiedNumerics`, and their SHA-256 digests are pinned in
`tools/check_repo_contracts.py`. Renaming changes those bytes, so each bundle is
amended under the methodology's existing frozen-bundle procedure:

- Bump each bundle to a new version file:
  `R0-STATEMENTS-v1 → v2`, `R1 v1 → v2`, `R2 v2 → v3`, `R3 v1 → v2`,
  `R4 v1 → v2`, `R5 v1 → v2`, using `git mv` to rename the old version file to
  the new one (the pre-rename bytes remain recoverable in git history; the
  checker and all references point only at the new versions — no stale
  `CertifiedNumerics` bundle text is left in the working tree).
- Rewrite `namespace CertifiedNumerics` → `namespace CourantKernel` inside each
  bundle. No other bytes change; the mathematical statements are identical.
- Recompute all six SHA-256 digests and re-pin them in
  `tools/check_repo_contracts.py`.
- Update every reference to the old bundle filenames/versions in
  `docs/THEOREM-INVENTORY.md`, `specs/SOURCE-MAP.md`, the README, and the
  `Tests/R*Signatures.lean` header comments.
- Record the amendment in a human-readable `CHANGELOG.md` (new file): the
  reason (*"namespace rename CertifiedNumerics→CourantKernel; no mathematical
  change"*), the six bundle version bumps, and the old→new SHA-256 digests.

  Note: `tools/check_methodology_events.py` enforces **at most one event per
  gate** (a duplicate gate is a hard error), so the machine event log cannot
  take an appended amendment event without either tripping that check or
  rewriting a passing event. The log stays at its six gate events, which still
  pass on the renamed bundles; the CHANGELOG carries the amendment chain. The
  machine checker is left untouched in this pass.

This keeps the code and the signed statements consistent and produces a genuine,
recorded amendment chain (in the CHANGELOG) useful to a future task 3.

### 3. Packaging for distribution

- Add a top-level `LICENSE` — **Apache-2.0**, matching Mathlib for
  ecosystem/upstream compatibility. Add the standard SPDX / copyright header
  convention note where the project already documents conventions.
- Enrich `lakefile.toml` `[package]` metadata for Reservoir discoverability:
  `description`, `keywords` (e.g. `numerical-analysis`, `finite-volume`,
  `TVD`, `formal-verification`), `homepage`, `license = "Apache-2.0"`,
  `licenseFiles`, `readmeFile`. Keep `version` bumped (e.g. `0.2.0`) to mark the
  packaging release.
- Confirm the build/test gate in the README still runs verbatim after the
  rename (paths in the gate commands are directory-relative and unaffected, but
  the `Tests/**` loop and Python checkers are re-run to prove it).

### 4. Public API surface & reusability

- Add module-level doc-comments (`/-! ... -/`) to each public `CourantKernel/*`
  module stating: what it provides, its stable public surface, and its
  dependencies. `Grid.lean` gets the fullest treatment as the reusable spine.
- Add `docs/API.md`: a layer diagram (spine → scheme layers → audit infra),
  an explicit list of the **stable public surface** vs. internal helpers, and a
  short "how the property predicates compose into stability/conservation"
  narrative.
- Add an `Examples` module (`CourantKernel/Examples.lean`, exported from the
  root) that demonstrates reusability end-to-end: define a fresh, simple grid
  operator *not* already in the library, prove it `OrderPreserving` and
  `TranslationEquivariant`, and obtain `SupNormNonexpansive` by applying
  `supNormNonexpansive_of_orderPreserving_of_translationEquivariant`. This
  module is covered by the same `Tests`/build gate. It is the artifact that
  proves the library is a toolkit, not a sealed proof.
- Add a "Getting started / use as a dependency" section to the README: the
  `require` stanza a downstream `lakefile` needs, the minimal import, and the
  Example walked through in prose.

## Verification / acceptance

The existing gate is the acceptance oracle; the whole pass must leave it green:

```
lake build --wfail
while IFS= read -r -d '' f; do lake env lean -E warning "$f"; done \
  < <(find Tests -type f -name '*.lean' -print0 | sort -z)
python3 tools/check_repo_contracts.py
python3 tools/check_axiom_manifest.py
python3 tools/check_methodology_events.py
python3 experiments/reproduce.py --check
python3 -m unittest -v experiments/test_reproductions.py
```

Additional pass-specific checks:

- `grep -rn "CertifiedNumerics"` over the tracked tree — excluding `.lake/` and
  this design doc under `docs/superpowers/specs/` (which quotes the old name to
  describe the rename) — returns **zero** hits, confirming a complete rename.
- The new `Examples` module builds and is picked up by the `Tests/**` loop
  (or an explicit acceptance module references it).
- `LICENSE` exists and `lakefile.toml` references it.

## Risks & mitigations

- **Missed rename occurrence** → caught by build/signature/manifest/contract
  gates; not a silent-failure risk.
- **Digest re-pin error** → `check_repo_contracts.py` fails closed until the
  pinned digest matches the actual bundle bytes.
- **Axiom manifest count drift** from touching `AxiomAudit.lean` → the manifest
  count guard + source-anchored checker fail closed.
- **README gate commands drift** → re-run the full gate verbatim as the last
  step and paste results.

## Reassess gate

After workstreams 1–4 land green and the user reviews, stop and decide:
(a) the Mathlib-upstreamable slice of `Grid.lean`, and (b) whether task 3
returns, now that the amendment chain exists as real recorded evidence.
