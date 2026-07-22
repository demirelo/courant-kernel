# Courant Kernel Library Packaging Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Turn the on-`main` proof corpus into a findable, dependable, extensible Lean library named `CourantKernel`, with no new mathematics.

**Architecture:** A mechanical namespace/package rename (`CertifiedNumerics` → `CourantKernel`) unified across code, tests, tooling, docs, and the frozen statement bundles; frozen bundles are version-bumped and their SHA-256 digests re-pinned; packaging metadata + LICENSE added for Reservoir; module docs, an API overview, a reusability `Examples` module, and README getting-started added. The existing multi-gate CI is the acceptance oracle throughout.

**Tech Stack:** Lean 4 (`v4.31.0`) + Mathlib (pinned), Lake, Python 3 checker scripts.

## Global Constraints

- Lean toolchain pinned at `v4.31.0`; Mathlib rev pinned in `lake-manifest.json`. Do not run `lake update`.
- No new theorems, no changes to any proof body or to the *mathematical* content of any statement bundle. The only bundle byte change permitted is `namespace CertifiedNumerics` → `namespace CourantKernel`.
- License: **Apache-2.0** (Mathlib-compatible).
- The full gate must be green at the end of every task:
  ```
  lake build --wfail
  while IFS= read -r -d '' f; do lake env lean -E warning "$f"; done < <(find Tests -type f -name '*.lean' -print0 | sort -z)
  python3 tools/check_repo_contracts.py
  python3 tools/check_axiom_manifest.py
  python3 tools/check_methodology_events.py
  python3 experiments/reproduce.py --check
  python3 -m unittest -v experiments/test_reproductions.py
  ```
- Exclude `docs/superpowers/` (this plan + the design doc quote the old name deliberately) and `.lake/` from any repo-wide rename.
- Branch: `packaging/courant-kernel-library` (already created).

---

### Task 1: Packaging metadata + LICENSE (pre-rename, independent)

Adds distribution scaffolding that does not depend on the rename. Leaves the package `name` field as-is (Task 2 renames it).

**Files:**
- Create: `LICENSE`
- Create: `CHANGELOG.md`
- Modify: `lakefile.toml`

**Interfaces:**
- Produces: `LICENSE` at repo root (referenced by `lakefile.toml` `licenseFiles` and, later, README); `CHANGELOG.md` with an "Unreleased" section that Task 2 appends the amendment record to.

- [ ] **Step 1: Add the Apache-2.0 license**

Fetch the canonical Apache-2.0 text and write it to `LICENSE`, with the copyright line:
`Copyright 2026 Courant Kernel contributors`
(Use the standard Apache License 2.0 body verbatim; only the copyright/appendix line is project-specific.)

- [ ] **Step 2: Create CHANGELOG.md skeleton**

```markdown
# Changelog

All notable changes to Courant Kernel are recorded here. The frozen statement
bundles under `specs/` are immutable by SHA-256 digest; any change to their
bytes is recorded below as an amendment with old→new digests.

## [Unreleased]
```

- [ ] **Step 3: Enrich lakefile metadata**

Edit `lakefile.toml`. Keep `name = "CertifiedNumerics"` for now (Task 2 renames). Add to the package table:

```toml
name = "CertifiedNumerics"
version = "0.2.0"
description = "Machine-checked stability, conservation, and TVD certificates for 1D finite-volume schemes over exact reals."
keywords = ["numerical-analysis", "finite-volume", "TVD", "formal-verification", "PDE"]
homepage = "https://github.com/<owner>/courant-kernel"
license = "Apache-2.0"
licenseFiles = ["LICENSE"]
readmeFile = "README.md"
defaultTargets = ["CertifiedNumerics"]
```
Replace `<owner>` with the actual GitHub owner (confirm from `git remote get-url origin`; if no remote, leave a clearly-marked `TODO(owner)` and note it in the handoff).

- [ ] **Step 4: Verify the build still elaborates**

Run: `lake build --wfail`
Expected: PASS (metadata-only change; no code touched).

- [ ] **Step 5: Commit**

```bash
git add LICENSE CHANGELOG.md lakefile.toml
git commit -m "chore: add Apache-2.0 license, changelog, and package metadata"
```

---

### Task 2: Unify identity on CourantKernel + amend frozen bundles

The atomic rename. Must land green in one commit — a half-renamed namespace does not compile.

**Files:**
- Rename: `CertifiedNumerics/` → `CourantKernel/` (directory, `git mv`)
- Rename: `CertifiedNumerics.lean` → `CourantKernel.lean`
- Rename: `specs/R0-STATEMENTS-v1.txt`→`v2`, `R1 v1`→`v2`, `R2 v2`→`v3`, `R3 v1`→`v2`, `R4 v1`→`v2`, `R5 v1`→`v2`
- Modify (textual): every tracked file containing `CertifiedNumerics` except `docs/superpowers/**`
- Modify: `tools/check_repo_contracts.py` (bundle keys + digests)
- Modify: `docs/THEOREM-INVENTORY.md`, `specs/SOURCE-MAP.md`, `README.md`, `Tests/R*Signatures.lean` header comments (bundle version strings)
- Modify: `CHANGELOG.md` (amendment record)

**Interfaces:**
- Produces: root module `CourantKernel.lean`; top-level namespace `CourantKernel`; bundle files at their new version names; re-pinned digests. Later tasks `import CourantKernel` and `open CourantKernel`.

- [ ] **Step 1: git mv directory, root module, and bundle versions**

```bash
git mv CertifiedNumerics.lean CourantKernel.lean
git mv CertifiedNumerics CourantKernel
git mv specs/R0-STATEMENTS-v1.txt specs/R0-STATEMENTS-v2.txt
git mv specs/R1-STATEMENTS-v1.txt specs/R1-STATEMENTS-v2.txt
git mv specs/R2-STATEMENTS-v2.txt specs/R2-STATEMENTS-v3.txt
git mv specs/R3-STATEMENTS-v1.txt specs/R3-STATEMENTS-v2.txt
git mv specs/R4-STATEMENTS-v1.txt specs/R4-STATEMENTS-v2.txt
git mv specs/R5-STATEMENTS-v1.txt specs/R5-STATEMENTS-v2.txt
```

- [ ] **Step 2: Textual namespace rename across all tracked files except the design/plan docs**

```bash
git grep -lI 'CertifiedNumerics' -- ':!docs/superpowers/' | while IFS= read -r f; do
  LC_ALL=C perl -pi -e 's/CertifiedNumerics/CourantKernel/g' "$f"
done
```
This rewrites `namespace`/`open`/qualified names, `import CourantKernel.*`, the `CertifiedNumerics/` path strings in `.md`/`.py`, `lakefile.toml` `name`/`lean_lib`/`defaultTargets`, and the `namespace CourantKernel` line inside each bundle.

- [ ] **Step 3: Update bundle version-string references (not covered by the namespace sed)**

Update the human/tool references to the *old bundle filenames* to point at the new versions:
- `tools/check_repo_contracts.py` `FROZEN_BUNDLES` keys: `R0…v1→v2`, `R1…v1→v2`, `R2…v2→v3`, `R3…v1→v2`, `R4…v1→v2`, `R5…v1→v2`.
- `docs/THEOREM-INVENTORY.md`, `specs/SOURCE-MAP.md`, `README.md`: replace each old bundle filename with its new version.
- `Tests/R0Signatures.lean … R5Signatures.lean` header comments (e.g. "signed R2 v2 bundle" → "signed R2 v3 bundle").

```bash
grep -rn 'STATEMENTS-v' tools/ docs/ specs/ README.md Tests/ | grep -vE 'v2\.txt|v3\.txt' # find stragglers pointing at old versions
```
Expected after edits: no reference to `R0-STATEMENTS-v1`, `R1-STATEMENTS-v1`, `R2-STATEMENTS-v2`, `R3-STATEMENTS-v1`, `R4-STATEMENTS-v1`, `R5-STATEMENTS-v1` remains (outside git history and `docs/superpowers/`).

- [ ] **Step 4: Recompute and re-pin the six bundle digests**

```bash
for f in specs/R0-STATEMENTS-v2.txt specs/R1-STATEMENTS-v2.txt specs/R2-STATEMENTS-v3.txt \
         specs/R3-STATEMENTS-v2.txt specs/R4-STATEMENTS-v2.txt specs/R5-STATEMENTS-v2.txt; do
  printf '%s  ' "$f"; python3 -c "import hashlib,sys;print(hashlib.sha256(open(sys.argv[1],'rb').read()).hexdigest())" "$f"
done
```
Paste each digest into the matching `FROZEN_BUNDLES` entry in `tools/check_repo_contracts.py`.

- [ ] **Step 5: Record the amendment in CHANGELOG.md**

Under `## [Unreleased]`, add:

```markdown
### Changed
- Renamed the Lake package and Lean namespace `CertifiedNumerics` → `CourantKernel`.
  This is a packaging rename with no change to any mathematical statement or proof.

### Frozen-bundle amendment
The six signed statement bundles were re-signed after the namespace rename
(the only byte change is `namespace CertifiedNumerics` → `namespace CourantKernel`):

| Bundle | Old version → new | Old SHA-256 → new SHA-256 |
|---|---|---|
| R0 | v1 → v2 | 72c35a…6d7e → <new> |
| R1 | v1 → v2 | cf4812…458f → <new> |
| R2 | v2 → v3 | d89ea9…d606 → <new> |
| R3 | v1 → v2 | b1930a…30d5b → <new> |
| R4 | v1 → v2 | bf0097…79b58 → <new> |
| R5 | v1 → v2 | 2c2831…014a45 → <new> |
```
Fill `<new>` with the digests from Step 4 (full 64-hex).

- [ ] **Step 6: Confirm the rename is complete**

```bash
git grep -nI 'CertifiedNumerics' -- ':!docs/superpowers/'
```
Expected: no output (zero hits).

- [ ] **Step 7: Run the full gate**

Run every command in Global Constraints. Expected: all PASS. In particular:
- `lake build --wfail` PASS (the rename compiles),
- `python3 tools/check_repo_contracts.py` prints `attestation passed: 6 bundles`,
- `python3 tools/check_axiom_manifest.py` PASS (fully-qualified names in `AxiomAudit.lean` now resolve under `CourantKernel`),
- `python3 tools/check_methodology_events.py` prints `passed: 6 gates`.

- [ ] **Step 8: Commit**

```bash
git add -A
git commit -m "refactor!: rename CertifiedNumerics to CourantKernel and re-sign statement bundles"
```

---

### Task 3: Module-level documentation on public modules

**Files:**
- Modify: `CourantKernel/Grid.lean`, `ConvexUpdate.lean`, `Upwind.lean`, `AdvectionDiffusion.lean`, `Harten.lean`, `Minmod.lean` (add a `/-! -/` header block each)

**Interfaces:**
- Consumes: renamed modules from Task 2.
- Produces: no API change; documentation only.

- [ ] **Step 1: Add a module header to Grid.lean (the reusable spine)**

At the top of `CourantKernel/Grid.lean`, after imports, add:

```lean
/-!
# Periodic-grid operators — the reusable spine

This module is Courant Kernel's public foundation. Downstream users work with
these types and predicates directly.

## Public surface
* `PeriodicGrid`, `PeriodicGrid.Cell`, `PeriodicGrid.State`
* `GridOperator` and the property predicates `GridOperator.OrderPreserving`,
  `TranslationEquivariant`, `SupNormNonexpansive`, `MassPreserving`
* `GridOperator.supNormNonexpansive_of_orderPreserving_of_translationEquivariant`

## How it composes
A concrete one-step scheme is a `GridOperator`. Prove it `OrderPreserving` and
`TranslationEquivariant` and its sup-norm stability follows for free from the
theorem above. Conservation is `MassPreserving`. The scheme modules in this
library are instances of exactly this pattern.
-/
```

- [ ] **Step 2: Add a one-paragraph `/-! -/` header to each scheme module**

For each of `ConvexUpdate.lean`, `Upwind.lean`, `AdvectionDiffusion.lean`, `Harten.lean`, `Minmod.lean`, add a header stating what the module certifies, its CFL/step hypothesis, and that it builds on `Grid.lean`. Keep to 3–6 lines each; use the "What is proved" table in `README.md` as the source of the one-line claims (do not invent new claims).

- [ ] **Step 3: Verify the build (doc comments must elaborate)**

Run: `lake build --wfail`
Expected: PASS.

- [ ] **Step 4: Commit**

```bash
git add CourantKernel/
git commit -m "docs: add module-level documentation to public modules"
```

---

### Task 4: API overview document

**Files:**
- Create: `docs/API.md`
- Modify: `README.md` (add a link to `docs/API.md` in the repository guide)

**Interfaces:**
- Consumes: the public surface documented in Task 3.
- Produces: `docs/API.md`.

- [ ] **Step 1: Write docs/API.md**

Include: (a) a layer diagram — `Grid` (spine) → scheme layers (`ConvexUpdate`, `Upwind`, `AdvectionDiffusion`, `Harten`, `Minmod`) → audit infra (`Lanyon`, `AxiomAudit`); (b) an explicit **Stable public surface** list (the `Grid.lean` types/predicates/theorem, plus each scheme's top-level `update`/`scheme` entry point and its main theorem, cross-referenced to the theorem inventory); (c) an **Internal / not-a-stable-API** note for helper lemmas; (d) the property-predicate composition narrative (order-preservation + translation-equivariance ⇒ nonexpansive; mass-preservation ⇒ conservation). Use only claims already in `docs/THEOREM-INVENTORY.md` and `README.md`.

- [ ] **Step 2: Link it from the README repository guide**

Add to the "Repository guide" list in `README.md`:
`- `docs/API.md` — public API surface and layer map`

- [ ] **Step 3: Verify links resolve**

```bash
grep -q 'docs/API.md' README.md && test -f docs/API.md && echo OK
```
Expected: `OK`.

- [ ] **Step 4: Commit**

```bash
git add docs/API.md README.md
git commit -m "docs: add public API overview and layer map"
```

---

### Task 5: Reusability `Examples` module

The artifact that proves the library is a toolkit: a fresh operator, not already in the library, obtains stability for free.

**Files:**
- Create: `CourantKernel/Examples.lean`
- Modify: `CourantKernel.lean` (import the new module)
- Create: `Tests/ExamplesSignatures.lean` (acceptance pin, so the `Tests/**` loop covers it)

**Interfaces:**
- Consumes: `CourantKernel.Grid` (`GridOperator`, `OrderPreserving`, `TranslationEquivariant`, `SupNormNonexpansive`, `supNormNonexpansive_of_orderPreserving_of_translationEquivariant`).
- Produces: `CourantKernel.Examples.shiftForward`, `CourantKernel.Examples.shiftForward_orderPreserving`, `shiftForward_translationEquivariant`, `shiftForward_supNormNonexpansive`.

- [ ] **Step 1: Write the failing acceptance pin**

Create `Tests/ExamplesSignatures.lean`:

```lean
import CourantKernel.Examples

open CourantKernel

noncomputable section

-- A downstream user defines their own operator and gets stability for free.
example : ∀ {G : PeriodicGrid}, GridOperator G := @Examples.shiftForward
example : ∀ {G : PeriodicGrid},
    GridOperator.OrderPreserving (Examples.shiftForward (G := G)) :=
  @Examples.shiftForward_orderPreserving
example : ∀ {G : PeriodicGrid},
    GridOperator.TranslationEquivariant (Examples.shiftForward (G := G)) :=
  @Examples.shiftForward_translationEquivariant
example : ∀ {G : PeriodicGrid},
    GridOperator.SupNormNonexpansive (Examples.shiftForward (G := G)) :=
  @Examples.shiftForward_supNormNonexpansive

end
```

- [ ] **Step 2: Run it to verify it fails**

Run: `lake env lean -E warning Tests/ExamplesSignatures.lean`
Expected: FAIL — `unknown identifier 'CourantKernel.Examples'` (module not created yet).

- [ ] **Step 3: Write the Examples module**

Create `CourantKernel/Examples.lean`. Define a simple forward-shift operator (`u ↦ u ∘ (·-1)`), prove the two hypotheses, then obtain nonexpansiveness by applying the spine theorem. Adjust the shift/index details to whatever elaborates cleanly against `Grid.lean` and `ZMod`:

```lean
import CourantKernel.Grid

/-!
# Worked example: extending Courant Kernel

A downstream user's operator that is not part of the certified schemes. It shows
the reuse pattern: prove `OrderPreserving` + `TranslationEquivariant`, then get
`SupNormNonexpansive` for free from the spine theorem.
-/

namespace CourantKernel
namespace Examples

noncomputable section

/-- Periodic forward shift by one cell. -/
def shiftForward {G : PeriodicGrid} : GridOperator G := fun u i => u (i - 1)

theorem shiftForward_orderPreserving {G : PeriodicGrid} :
    GridOperator.OrderPreserving (shiftForward (G := G)) := by
  intro u v h i; exact h (i - 1)

theorem shiftForward_translationEquivariant {G : PeriodicGrid} :
    GridOperator.TranslationEquivariant (shiftForward (G := G)) := by
  intro u c; rfl

theorem shiftForward_supNormNonexpansive {G : PeriodicGrid} :
    GridOperator.SupNormNonexpansive (shiftForward (G := G)) :=
  GridOperator.supNormNonexpansive_of_orderPreserving_of_translationEquivariant
    _ shiftForward_orderPreserving shiftForward_translationEquivariant

end

end Examples
end CourantKernel
```
If `translate`/predicate unfolding needs a `simp [GridOperator.translate, shiftForward]` step, add it — the goal is a clean, honest proof, not necessarily these exact tactics.

- [ ] **Step 4: Export from the root module**

Add to `CourantKernel.lean`: `import CourantKernel.Examples`

- [ ] **Step 5: Run the acceptance pin — expect pass**

Run: `lake build --wfail && lake env lean -E warning Tests/ExamplesSignatures.lean`
Expected: PASS.

- [ ] **Step 6: Confirm the axiom audit still passes**

The example must not introduce `sorryAx` or new axioms.
Run: `python3 tools/check_axiom_manifest.py`
Expected: PASS. (If the checker requires new public theorems to be listed in the manifest, add the three `Examples.*` theorems to the manifest per its existing format, then re-run.)

- [ ] **Step 7: Commit**

```bash
git add CourantKernel/Examples.lean CourantKernel.lean Tests/ExamplesSignatures.lean CourantKernel/AxiomAudit.lean docs/ 2>/dev/null; git add -A
git commit -m "feat: add reusability example deriving stability from the spine theorem"
```

---

### Task 6: README getting-started + final full-gate verification

**Files:**
- Modify: `README.md`

**Interfaces:**
- Consumes: everything from Tasks 1–5.

- [ ] **Step 1: Add a "Use as a dependency" section to README**

After the intro, add a section showing the downstream `lakefile.toml` `require` stanza:

```toml
[[require]]
name = "courantKernel"
git = "https://github.com/<owner>/courant-kernel.git"
rev = "v0.2.0"
```
plus the minimal use snippet (`import CourantKernel`, `open CourantKernel`) and a prose walkthrough of the `Examples.shiftForward` derivation. Use the real owner/URL if a remote exists; otherwise mark `<owner>`.

- [ ] **Step 2: Fix the naming note**

Remove/replace the sentence stating the package/namespace "remain `CertifiedNumerics` for API compatibility"; state that the package and namespace are `CourantKernel`.

- [ ] **Step 3: Run the FULL gate verbatim**

Run every command in Global Constraints, in order. Paste the tail of each result. Expected: all PASS.

- [ ] **Step 4: Final rename sweep**

```bash
git grep -nI 'CertifiedNumerics' -- ':!docs/superpowers/'
```
Expected: no output.

- [ ] **Step 5: Commit**

```bash
git add README.md
git commit -m "docs: add getting-started and dependency instructions"
```

---

## Reassess gate

Stop here. Report gate results to the user. Then decide: (a) the Mathlib-upstreamable slice of `Grid.lean`, and (b) whether task 3 (publish the measurement side) returns now that a real amendment record exists in `CHANGELOG.md`.

## Self-review notes

- Spec coverage: WS1→Task 2; WS2→Task 2 (+CHANGELOG in Task 1/2); WS3→Task 1; WS4→Tasks 3–6; reassess gate→carried. All covered.
- The `<owner>` placeholder is intentional and flagged (depends on the actual git remote), not a plan gap.
- Types are consistent: `shiftForward` and its three theorem names are defined in Task 5 and referenced only there.
