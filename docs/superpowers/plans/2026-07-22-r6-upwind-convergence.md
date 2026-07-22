# R6 Upwind Convergence Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.
>
> **Proof-task caveat:** Tasks 1–3 develop novel Lean proofs. The exact *statements* and the Mathlib lemmas to use are pinned below; the *tactic bodies* are developed interactively against the elaborator and are NOT pre-written here. "Done" for a proof task = the pinned statement elaborates with no `sorry` and passes the axiom audit. If a proof cannot be closed, STOP and report BLOCKED with the stuck goal — never `sorry` it or weaken the pinned statement without escalating.

**Goal:** Prove, over exact reals, first-order convergence of signed upwind for 1D linear advection with an explicit error constant, and ship it as a fully-attested R6 rung.

**Architecture:** Lax-equivalence in miniature: reuse R2's proved stability (`SignedUpwind.update_supNormNonexpansive`) as the stability half; add consistency (two `taylor_mean_remainder_bound` applications) + a `ZMod.val` wraparound bridge + an error-accumulation induction. New module `CourantKernel/Convergence.lean`; full frozen-bundle rung discipline.

**Tech Stack:** Lean 4 `v4.31.0`, Mathlib (pinned), Lake, Python 3 checkers.

## Global Constraints

- Lean toolchain `v4.31.0`; Mathlib rev pinned in `lake-manifest.json`. Do NOT run `lake update`.
- No `sorry`/`admit`/`native_decide`/new `axiom` in shipped code; only the allowlisted axioms (`propext`, `Classical.choice`, `Quot.sound`). Every public R6 theorem is added to the `audit_axioms` manifest.
- Scope: `a > 0` only; `ν = a·Δt/Δx`; CFL is the existing `SignedUpwind.CFL a Δt Δx` (`ν ≤ 1`). Fixed-`ν` refinement for the corollary.
- Explicit target bound: `‖numericalⁿ − exactⁿ‖∞ ≤ ½·(1+ν)·a·(n·Δt)·M·Δx`. Fallback only on escalation: the `O(Δx)` form without the explicit constant.
- Namespace: `CourantKernel.Upwind1DConvergence` under `namespace CourantKernel`.
- Full CI-superset gate must be green at the end of every task that touches Lean or checkers:
  ```
  lake build --wfail
  while IFS= read -r -d '' f; do lake env lean -E warning "$f"; done < <(find Tests -type f -name '*.lean' -print0 | sort -z)
  python3 tools/check_repo_contracts.py
  python3 tools/check_axiom_manifest.py
  python3 tools/check_methodology_events.py
  python3 experiments/reproduce.py --check
  python3 -m unittest experiments/test_reproductions.py
  python3 -m unittest tools/test_check_repo_contracts.py tools/test_check_axiom_manifest.py tools/test_methodology_events.py
  ```
- Branch: `feature/r6-upwind-convergence` (already created; the design spec is committed there).

## Reused library surface (verified signatures)

- `CourantKernel.PeriodicGrid`; `PeriodicGrid.Cell G = ZMod G.cells`; `PeriodicGrid.State G = Cell G → ℝ`.
- `CourantKernel.GridOperator.supNorm u = ‖u‖` (Pi sup norm); `GridOperator.SupNormNonexpansive U := ∀ u v, supNorm (U u − U v) ≤ supNorm (u − v)`.
- `CourantKernel.SignedUpwind.courant a dt dx = |a|·dt/dx`; `StepAdmissible dt dx = (0 ≤ dt ∧ 0 < dx)`; `CFL a dt dx = (StepAdmissible dt dx ∧ courant a dt dx ≤ 1)`.
- `CourantKernel.SignedUpwind.update a dt dx : State G → State G`.
- **`CourantKernel.SignedUpwind.update_of_nonnegativeVelocity`**: `0 ≤ a → StepAdmissible dt dx → ∀ u j, update a dt dx u j = (1 − courant a dt dx)·u j + courant a dt dx·u (j−1)`. (Gives lemma 1a directly.)
- **`CourantKernel.SignedUpwind.update_supNormNonexpansive`**: `∀ {G} (a dt dx) (_hCFL : CFL a dt dx), GridOperator.SupNormNonexpansive (update a dt dx)`. (The stability half.)
- Mathlib: `taylor_mean_remainder_bound` (`Mathlib/Analysis/Calculus/Taylor.lean:390`); `Function.Periodic` (`Mathlib/Algebra/Ring/Periodic.lean`); `ZMod.val`.

---

### Task 1: Module scaffold, definitions, and the sampling/shift bridge

**Files:**
- Create: `CourantKernel/Convergence.lean`
- Modify: `CourantKernel.lean` (add `import CourantKernel.Convergence`)

**Interfaces:**
- Produces: `Upwind1DConvergence.samplePoint`, `.exactState`, `.numericalState`, `.truncation`, and lemma `update_exactState_apply`. Consumed by Tasks 2–3.

**Pinned definitions** (exact spelling of `M`/hypotheses may be adjusted to elaborate, but names and meaning are fixed):

```lean
import CourantKernel.Upwind
import Mathlib

namespace CourantKernel
namespace Upwind1DConvergence

noncomputable section

variable {G : PeriodicGrid}

/-- Grid sample point xⱼ = j·Δx (j via its canonical `ZMod` representative). -/
def samplePoint (dx : ℝ) (j : PeriodicGrid.Cell G) : ℝ := (j.val : ℝ) * dx

/-- Exact advection solution u₀(x − a t) sampled on the grid at time level n. -/
def exactState (u₀ : ℝ → ℝ) (a dt dx : ℝ) (n : ℕ) : PeriodicGrid.State G :=
  fun j => u₀ (samplePoint dx j - a * n * dt)

/-- n upwind steps applied to the exactly-sampled initial data. -/
def numericalState (u₀ : ℝ → ℝ) (a dt dx : ℝ) (n : ℕ) : PeriodicGrid.State G :=
  (SignedUpwind.update a dt dx)^[n] (exactState u₀ a dt dx 0)

/-- Local truncation: the exact solution's failure to satisfy one scheme step. -/
def truncation (u₀ : ℝ → ℝ) (a dt dx : ℝ) (n : ℕ) : PeriodicGrid.State G :=
  fun j => exactState u₀ a dt dx (n + 1) j
    - SignedUpwind.update a dt dx (exactState u₀ a dt dx n) j
```

- [ ] **Step 1: Write the scaffold and the bridge lemma statement (RED).**

Add the definitions above, plus the bridge lemma statement with a `sorry` body:

```lean
/-- One upwind step on the sampled exact solution, in shifted-sample form.
    The j-th updated value uses u₀ at the physically-shifted point x_j − Δx. -/
theorem update_exactState_apply
    (u₀ : ℝ → ℝ) (a dt dx : ℝ) (ha : 0 < a) (hstep : SignedUpwind.StepAdmissible dt dx)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (n : ℕ) (j : PeriodicGrid.Cell G) :
    SignedUpwind.update a dt dx (exactState u₀ a dt dx n) j
      = (1 - SignedUpwind.courant a dt dx) * exactState u₀ a dt dx n j
        + SignedUpwind.courant a dt dx * u₀ (samplePoint dx j - dx - a * n * dt) := by
  sorry
```

Run: `lake env lean -E warning CourantKernel/Convergence.lean` → expect elaboration with a `sorry` warning (RED for the proof).

- [ ] **Step 2: Prove the bridge lemma (GREEN).**

Strategy (develop tactics interactively):
1. Rewrite the LHS with `SignedUpwind.update_of_nonnegativeVelocity ha.le hstep`, giving `(1−ν)·exactState n j + ν·exactState n (j−1)`.
2. The only gap is `exactState n (j−1) = u₀ (samplePoint dx j − dx − a·n·dt)`. Unfold `exactState`; the goal becomes `u₀ (samplePoint dx (j−1) − a n dt) = u₀ (samplePoint dx j − dx − a n dt)`.
3. Case split on `j.val = 0`:
   - `j.val ≥ 1`: `(j−1).val = j.val − 1` (via `ZMod.val_sub`-style reasoning / `Nat` arithmetic), so `samplePoint dx (j−1) = samplePoint dx j − dx`; the arguments are equal, close by `rfl`/`ring_nf`.
   - `j.val = 0`: `(j−1).val = G.cells − 1`, so `samplePoint dx (j−1) = (G.cells − 1)·dx = samplePoint dx j − dx + G.cells·dx`. Apply `hper` (`Function.Periodic`) once: `u₀ (t + G.cells·dx) = u₀ t`, closing the goal.

Prove any needed `ZMod.val` facts as local `have`s. Run the same command → expect no `sorry`, no warnings.

- [ ] **Step 3: Wire into the root and build.**

Add `import CourantKernel.Convergence` to `CourantKernel.lean`. Run: `lake build --wfail` → PASS.

- [ ] **Step 4: Commit.**

```bash
git add CourantKernel/Convergence.lean CourantKernel.lean
git commit -m "feat(R6): convergence scaffolding and sampling/shift bridge lemma"
```

---

### Task 2: Truncation identity and its second-order bound

**Files:**
- Modify: `CourantKernel/Convergence.lean`

**Interfaces:**
- Consumes: Task 1 defs + `update_exactState_apply`.
- Produces: `truncation_apply` (identity) and `truncation_supNorm_le` (bound). Consumed by Task 3.

- [ ] **Step 1: Truncation identity (RED → GREEN).**

State and prove:

```lean
/-- The truncation in shifted-difference form at y = x_j − a·n·dt. -/
theorem truncation_apply
    (u₀ : ℝ → ℝ) (a dt dx : ℝ) (ha : 0 < a) (hstep : SignedUpwind.StepAdmissible dt dx)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (n : ℕ) (j : PeriodicGrid.Cell G) :
    truncation u₀ a dt dx n j
      = (u₀ (samplePoint dx j - a * n * dt - SignedUpwind.courant a dt dx * dx)
           - u₀ (samplePoint dx j - a * n * dt))
        - SignedUpwind.courant a dt dx
            * (u₀ (samplePoint dx j - a * n * dt - dx)
               - u₀ (samplePoint dx j - a * n * dt)) := by
  sorry
```

Strategy: unfold `truncation`; rewrite the update term with `update_exactState_apply`; unfold `exactState (n+1)` and `exactState n`; use `a·(n+1)·dt = a·n·dt + a·dt` and `a·dt = courant·dx` (from `courant = |a|dt/dx = a·dt/dx` for `a>0`, and `dx>0` from `hstep`); `ring_nf`/`field_simp`. Set `y := samplePoint dx j − a·n·dt` to keep goals readable.

- [ ] **Step 2: Second-order bound (RED → GREEN).**

State and prove:

```lean
/-- With M bounding |u₀''|, the truncation is O(Δx²). -/
theorem truncation_supNorm_le
    (u₀ : ℝ → ℝ) (a dt dx M : ℝ) (ha : 0 < a) (hstep : SignedUpwind.StepAdmissible dt dx)
    (hCFL : SignedUpwind.CFL a dt dx)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (hsmooth : ContDiff ℝ 2 u₀)
    (hM : ∀ x, |iteratedDeriv 2 u₀ x| ≤ M)
    (n : ℕ) :
    GridOperator.supNorm (truncation u₀ a dt dx n)
      ≤ (1 / 2) * SignedUpwind.courant a dt dx
          * (1 + SignedUpwind.courant a dt dx) * M * dx ^ 2 := by
  sorry
```

Strategy:
1. `supNorm u = ‖u‖` is the Pi sup norm; reduce to a pointwise bound `∀ j, |truncation … j| ≤ RHS` via `pi_norm_le_iff_of_nonneg` (the pattern already used in `Grid.lean`).
2. Rewrite each `j` with `truncation_apply`. The expression is `[u₀(y−νh)−u₀(y)] − ν[u₀(y−h)−u₀(y)]`.
3. For a real `s`, `taylor_mean_remainder_bound` at `n=1` on `Icc (y−|s|) (y+|s|)` (or the relevant `Icc` containing `y` and `y−s`), with `C = M`, gives `|u₀(y−s) − u₀(y) − u₀'(y)·(−s)| ≤ M·s²`. Prove a reusable local `have taylor2 : ∀ (y s : ℝ), |u₀ (y - s) - u₀ y + s * deriv u₀ y| ≤ M * s^2` (constant `½·M·s²` up to the `n! = 1` factor — reconcile the exact constant during proof; `taylor_mean_remainder_bound` yields `M·s²/1!`).
4. Apply `taylor2` at `s = νh` and `s = h`; the `u₀'(y)` linear terms cancel exactly against the `[−u₀(y)] − ν[−u₀(y)]` structure, leaving `|½ terms|` bounded by `½·ν·h²·(ν·M + M) = ½·ν(1+ν)·M·h²`. Use `ν ≥ 0` (from `courant = |a|dt/dx`, `hstep`) and `ν ≤ 1` (from `hCFL`) where needed for sign/`gcongr` steps.

Reconcile the `1/2` factor carefully against whatever constant `taylor_mean_remainder_bound` actually delivers; the pinned RHS is `½·ν(1+ν)·M·dx²`.

- [ ] **Step 3: Build + commit.**

Run `lake build --wfail` → PASS.
```bash
git add CourantKernel/Convergence.lean
git commit -m "feat(R6): truncation identity and second-order truncation bound"
```

---

### Task 3: Error accumulation and the headline theorems

**Files:**
- Modify: `CourantKernel/Convergence.lean`

**Interfaces:**
- Consumes: Task 1–2 results + `SignedUpwind.update_supNormNonexpansive`.
- Produces: `upwind_global_error_bound`, `upwind_convergence`. These + `truncation_supNorm_le` are the R6 signed theorems.

- [ ] **Step 1: Error accumulation lemma (RED → GREEN).**

```lean
/-- Stability + consistency: the global error accumulates the truncation linearly. -/
theorem error_supNorm_le
    (u₀ : ℝ → ℝ) (a dt dx M : ℝ) (ha : 0 < a) (hstep : SignedUpwind.StepAdmissible dt dx)
    (hCFL : SignedUpwind.CFL a dt dx)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (hsmooth : ContDiff ℝ 2 u₀) (hM : ∀ x, |iteratedDeriv 2 u₀ x| ≤ M)
    (n : ℕ) :
    GridOperator.supNorm (numericalState u₀ a dt dx n - exactState u₀ a dt dx n)
      ≤ (n : ℝ) * ((1 / 2) * SignedUpwind.courant a dt dx
            * (1 + SignedUpwind.courant a dt dx) * M * dx ^ 2) := by
  sorry
```

Strategy: induction on `n`.
- Base `n = 0`: `numericalState … 0 = exactState … 0` (unfold `numericalState`, `Function.iterate_zero`); difference is `0`; `supNorm 0 = 0`.
- Step: `numericalState (n+1) = update (numericalState n)` (`Function.iterate_succ'`). Write
  `numericalState (n+1) − exactState (n+1)
     = (update (numericalState n) − update (exactState n)) − truncation … n`.
  Bound `supNorm` by triangle inequality (`supNorm = ‖·‖`, use `norm_sub_le`/`norm_add_le` on the Pi norm), then:
  `supNorm (update (numericalState n) − update (exactState n)) ≤ supNorm (numericalState n − exactState n)` from `update_supNormNonexpansive … (hCFL)` (its two-state form with `u = numericalState n`, `v = exactState n`), and `supNorm (truncation … n) ≤ ½ν(1+ν)M dx²` from `truncation_supNorm_le`. Combine with the IH; `push_cast`/`ring`/`linarith` to reach `(n+1)·(…)`.

- [ ] **Step 2: Global error bound theorem (RED → GREEN).**

```lean
/-- First-order global error bound with explicit constant, at time tₙ = n·dt. -/
theorem upwind_global_error_bound
    (u₀ : ℝ → ℝ) (a dt dx M : ℝ) (ha : 0 < a) (hstep : SignedUpwind.StepAdmissible dt dx)
    (hCFL : SignedUpwind.CFL a dt dx)
    (hper : Function.Periodic u₀ ((G.cells : ℝ) * dx))
    (hsmooth : ContDiff ℝ 2 u₀) (hM : ∀ x, |iteratedDeriv 2 u₀ x| ≤ M)
    (n : ℕ) :
    GridOperator.supNorm (numericalState u₀ a dt dx n - exactState u₀ a dt dx n)
      ≤ (1 / 2) * (1 + SignedUpwind.courant a dt dx) * a * ((n : ℝ) * dt) * M * dx := by
  sorry
```

Strategy: start from `error_supNorm_le`; substitute `courant a dt dx = a·dt/dx` (for `a>0`: `|a| = a`, and `dx>0`), so `n · ½·ν(1+ν)·M·dx² = n · ½·(a dt/dx)(1+ν)·M·dx² = ½·(1+ν)·a·(n·dt)·M·dx`. `field_simp`/`ring` with `dx ≠ 0`; monotonicity to carry the inequality (both sides scaled by the same nonneg factor).

- [ ] **Step 3: Convergence corollary (RED → GREEN).**

State the fixed-`ν` refinement corollary. Pick the spelling that elaborates cleanly; the intended content is: for fixed `ν, a, M, T` and `u₀` as above, as `Δx → 0` (with `dt = ν·dx/a`, `n = ⌊T/dt⌋` or `n·dt = T`), the error `→ 0`. A clean, defensible form:

```lean
/-- Fixed-ν convergence: the error ceiling is a fixed multiple of Δx, hence → 0. -/
theorem upwind_convergence
    (u₀ : ℝ → ℝ) (a M T : ℝ) (ha : 0 < a) (hM : ∀ x, |iteratedDeriv 2 u₀ x| ≤ M)
    (hsmooth : ContDiff ℝ 2 u₀) (ν : ℝ) (hν : 0 ≤ ν ∧ ν ≤ 1) :
    Filter.Tendsto
      (fun dx : ℝ => (1 / 2) * (1 + ν) * a * T * M * dx)
      (nhdsWithin 0 (Set.Ioi 0)) (nhds 0) := by
  sorry
```

Note this corollary is the honest "the ceiling → 0" statement — it rides on `upwind_global_error_bound`, which supplies the substantive per-grid content. If the executor can cleanly thread the discrete refinement (`dt = ν dx/a`, `n dt = T`) through `upwind_global_error_bound` into a statement about the *actual* error tending to 0, prefer that stronger form; otherwise this ceiling form is the accepted deliverable. Do NOT overreach into a false statement.

- [ ] **Step 4: Build + axiom-audit sanity + commit.**

Run `lake build --wfail` → PASS. Confirm no `sorry` remains: `grep -n "sorry\|admit" CourantKernel/Convergence.lean` → empty.
```bash
git add CourantKernel/Convergence.lean
git commit -m "feat(R6): global first-order error bound and convergence corollary"
```

---

### Task 4: Sign the R6 bundle and wire the Lean-side gates

**Files:**
- Create: `specs/R6-STATEMENTS-v1.txt`, `specs/R6-convergence.md`
- Create: `Tests/R6Signatures.lean`, `Tests/R6Convergence.lean`, `Tests/R6AxiomAudit.lean`
- Modify: `tools/check_repo_contracts.py`, `CourantKernel/AxiomAudit.lean`, `tools/test_check_axiom_manifest.py`

**Interfaces:**
- Consumes: the public R6 declarations from Tasks 1–3.
- Produces: a 7th frozen bundle + acceptance/audit coverage.

- [ ] **Step 1: Author the signed statement bundle.**

Create `specs/R6-STATEMENTS-v1.txt` opening with `namespace CourantKernel` (matching the R0–R5 bundle convention), containing the exact definition bodies (`samplePoint`, `exactState`, `numericalState`, `truncation`) and the exact `theorem` *types* of the R6 public surface (`update_exactState_apply`, `truncation_apply`, `truncation_supNorm_le`, `error_supNorm_le`, `upwind_global_error_bound`, `upwind_convergence`). Copy verbatim from the elaborated `Convergence.lean`.

- [ ] **Step 2: Pin the digest.**

```bash
python3 -c "import hashlib;print(hashlib.sha256(open('specs/R6-STATEMENTS-v1.txt','rb').read()).hexdigest())"
```
Add the `"specs/R6-STATEMENTS-v1.txt": "<digest>"` entry to `FROZEN_BUNDLES` in `tools/check_repo_contracts.py`. Run `python3 tools/check_repo_contracts.py` → "7 bundles".

- [ ] **Step 3: Signature-pin module.**

Create `Tests/R6Signatures.lean` mirroring `Tests/R2Signatures.lean`: `import CourantKernel.Convergence`, `open CourantKernel Upwind1DConvergence`, then `example : <type> := <name>` for every R6 definition and theorem, and `example … : <body> := rfl` definition-body pins for the four defs. Header comment references "signed R6 v1 bundle".

- [ ] **Step 4: Acceptance + axiom-audit modules.**

Create `Tests/R6Convergence.lean` (a few concrete `example`s exercising the bound — e.g. instantiate at a small grid/step to confirm the statement is usable) and `Tests/R6AxiomAudit.lean` (mirror `Tests/R2AxiomAudit.lean`: `audit_protected_axioms` over the six R6 theorems).

- [ ] **Step 5: Manifest entries + counts.**

Add the six R6 theorem qualified names (`CourantKernel.Upwind1DConvergence.update_exactState_apply`, `.truncation_apply`, `.truncation_supNorm_le`, `.error_supNorm_le`, `.upwind_global_error_bound`, `.upwind_convergence`) to the `audit_axioms` manifest in `CourantKernel/AxiomAudit.lean`; bump the count literal by 6. Add `import CourantKernel.Convergence` there. Update the hardcoded counts in `tools/test_check_axiom_manifest.py` (`132` → `132 + 6 = 138`, both `discover_public_theorems` and `manifest_declarations` assertions). Run `python3 tools/check_axiom_manifest.py` → "138 theorems"; `python3 -m unittest tools/test_check_axiom_manifest.py` → OK.

- [ ] **Step 6: Gate + commit.**

Run the full CI-superset gate (Global Constraints). All PASS.
```bash
git add specs/R6-STATEMENTS-v1.txt specs/R6-convergence.md Tests/R6Signatures.lean Tests/R6Convergence.lean Tests/R6AxiomAudit.lean tools/check_repo_contracts.py CourantKernel/AxiomAudit.lean tools/test_check_axiom_manifest.py
git commit -m "feat(R6): sign the convergence bundle and wire acceptance + axiom audit"
```

---

### Task 5: Numerical reproduction of the error ceiling

**Files:**
- Modify: `experiments/reproduce.py`, `experiments/test_reproductions.py`
- Modify (regenerated): `experiments/results/summary.csv`, `summary.json`, `traces.csv`

**Interfaces:**
- Consumes: the proven ceiling `½·(1+ν)·a·tₙ·M·Δx`.

- [ ] **Step 1: Add a convergence-witness scenario.**

In `experiments/reproduce.py`, add a binary64 scenario (`upwind-convergence-sine`) that: samples `u₀ = sin` (period `2π`, so grid spacing `dx = 2π/N`, `M = 1` since `|sin''| = |sin| ≤ 1`), builds `exactState 0`, runs `n` upwind steps at a fixed `ν ≤ 1`, computes the measured `max_norm_error` against `exactState n`, and records the **proven ceiling** `0.5*(1+ν)*a*(n*dt)*M*dx` in a new column or the run's reference metadata.

- [ ] **Step 2: Gate the measured error under the ceiling.**

In `validate_runs`, assert `measured_error ≤ ceiling` for this scenario (with a tiny binary64 slack). This makes the experiment a live check that the theorem's constant is not just provable but empirically respected.

- [ ] **Step 3: Regenerate artifacts + test.**

Run `python3 experiments/reproduce.py` (writes artifacts), then `python3 experiments/reproduce.py --check` → exit 0. Add/extend a case in `experiments/test_reproductions.py` asserting the scenario is present and under-ceiling. Run `python3 -m unittest experiments/test_reproductions.py` → OK.

- [ ] **Step 4: Commit.**

```bash
git add experiments/
git commit -m "feat(R6): reproduce the upwind error ceiling on a sampled sine"
```

---

### Task 6: Disclosure docs, claim-boundary update, and final gate

**Files:**
- Modify: `docs/THEOREM-INVENTORY.md`, `docs/API.md`, `specs/SOURCE-MAP.md`, `README.md`, `CHANGELOG.md`

**Interfaces:**
- Consumes: everything from Tasks 1–5.

- [ ] **Step 1: Theorem inventory.**

Add an `R6-CONVERGENCE v1` group (declarations, informal spec `specs/R6-convergence.md`, signed bundle + SHA, provenance = **project extension**, hypothesis boundary `a>0`/CFL/C²-periodic-`u₀`, Lean status, acceptance modules, axiom audit, claim boundary = exact-real first-order convergence with explicit constant; no higher-order accuracy, generated-driver, or C/IEEE-754 claim). Update the header theorem count (`132` → `138`).

- [ ] **Step 2: API + source map.**

`docs/API.md`: add a `Convergence.lean` stable-surface entry (the six theorems + four defs), noting it consumes R2 stability. `specs/SOURCE-MAP.md`: add R6 as a **project extension** — the continuous problem, sampling, and convergence are explicit project constructions with no upstream driver.

- [ ] **Step 3: README claim-boundary update.**

Add the convergence row to the "What is proved" table. In the "Claim boundary" section, replace the blanket "does not claim … a convergence or accuracy-order theorem" with the scoped truth: first-order convergence of signed upwind (`a>0`, C² periodic data) IS now certified with an explicit constant; the project still does not claim accuracy order beyond first order, generated-driver/C/IEEE-754 correspondence, or convergence for other schemes.

- [ ] **Step 4: CHANGELOG.**

Add an R6 entry under a new release section (e.g. `## [0.3.0]`), describing the convergence certificate and the 7th signed bundle.

- [ ] **Step 5: Final full gate + rename/claim sweep + commit.**

Run the full CI-superset gate verbatim (Global Constraints) → all PASS. Confirm no `sorry`/`admit` in `CourantKernel/` and no overclaim (`grep -rn "second-order\|accuracy order\|IEEE" README.md docs/` returns only disclaimers).
```bash
git add docs/ specs/SOURCE-MAP.md README.md CHANGELOG.md
git commit -m "docs(R6): disclose the convergence rung and update the claim boundary"
```

---

## Reassess gate

After R6-v1 lands green and reviewed: decide (a) signed-`a` R6.1, and (b) making the repo public (the user's stated trigger is R6 completion). Then a whole-branch review before merge/tag.

## Self-review notes

- Spec coverage: statement shape → Task 3; consistency → Task 2; stability reuse → Task 3; sampling bridge → Task 1; full rung (bundle/tests/manifest/inventory/API/source-map/README/CHANGELOG/reproduction) → Tasks 4–6. All covered.
- Proof-task honesty: Tasks 1–3 pin statements + strategy + Mathlib lemmas; tactic bodies are interactive by necessity and flagged as such at the top.
- Type consistency: `courant`, `supNorm`, `update`, `update_of_nonnegativeVelocity`, `update_supNormNonexpansive`, `iteratedDeriv 2` names match the verified library/Mathlib surface; the six R6 theorem names are consistent across Tasks 3–6.
- Count arithmetic: manifest 132 → 138 (six R6 theorems); test constants updated in lockstep (Task 4 Step 5).
