# Design: R7 — convergence of upwind for any nonzero velocity

Date: 2026-07-22
Status: Approved (unified `a ≠ 0`, rung name R7, `a=0` excluded)

## Goal

Extend R6's `a > 0` first-order convergence certificate to **any nonzero
velocity** `a ≠ 0`, over exact reals, with a single quotable headline:

> `‖numericalⁿ − exactⁿ‖∞ ≤ (1 + ν)·|a|·(n·Δt)·M·Δx`   (ν = |a|·Δt/Δx)

for the signed-upwind scheme on C² periodic data. R6 proved this for `a > 0`
(stated with `a`, which equals `|a|` there); R7 adds the `a < 0` mirror and the
unified statement that subsumes both.

Success = a new signed R7 bundle, CI-attested like R0–R6, axiom-audited, with a
reproduction scenario for the `a < 0` branch; R6's frozen bundle untouched.

## Mathematical content

For `a < 0`, upwind takes its stencil from the right: `Uⱼⁿ⁺¹ = (1−ν)Uⱼⁿ + ν U_{j+1}ⁿ`
(this is `SignedUpwind.update_of_negativeVelocity`). The exact solution
`v(x,t) = u₀(x − a·t)` is unchanged. At `y = xⱼ − a·tₙ`, with `a·Δt = −ν·Δx`
(since `ν = |a|Δt/Δx = −a·Δt/Δx` for `a < 0`), the truncation mirrors R6:

```
τⱼ = [u₀(y + ν·Δx) − u₀(y)] − ν·[u₀(y + Δx) − u₀(y)]
   = φ⁺(ν·Δx) − ν·φ⁺(Δx),   φ⁺(s) = u₀(y+s) − u₀ y − s·u₀'(y)
```

and `|φ⁺(s)| ≤ M·s²` is **exactly R6's `remainder_bound` applied at `−s`**
(direction-agnostic). So `‖τ‖∞ ≤ M·ν(1+ν)·Δx²` — the same constant. The error
accumulation reuses R2's `update_supNormNonexpansive` (holds for all signs under
CFL) unchanged, giving `‖eⁿ‖∞ ≤ n·M·ν(1+ν)·Δx² = (1+ν)·|a|·(n·Δt)·M·Δx`.

The unified `a ≠ 0` theorem `rcases`-splits on `sign a`: the `a > 0` branch
invokes R6's `upwind_global_error_bound` (rewriting `a = |a|`), the `a < 0`
branch invokes the new mirror.

## Architecture

New module `CourantKernel/ConvergenceSigned.lean`, namespace
`CourantKernel.Upwind1DConvergence` (same namespace; new declarations), importing
`CourantKernel.Convergence`. **R6's `Convergence.lean` and its frozen bundle are
not modified.**

### Reused verbatim from R6 (no new proof)
- `remainder_bound` — the second-order Taylor/Lipschitz bound (direction-agnostic).
- `SignedUpwind.update_supNormNonexpansive` (R2 stability), `courant`, `CFL`,
  `update_of_negativeVelocity`.
- `numericalState`, `exactState`, `truncation`, `samplePoint` (R6 defs; sign-generic).

### New declarations (the `a < 0` mirror + unified head)
- `sample_shift_succ` : `u₀(samplePoint (j+1) − c) = u₀(samplePoint j + Δx − c)`
  — the `+1` wraparound, same `ZMod`/`Function.Periodic.sub_int_mul_eq` argument
  as R6's `sample_shift` (integer offset `+1` instead of `−1`).
- `update_exactState_apply_neg` : for `a < 0`, `StepAdmissible`, periodic `u₀`,
  `update a Δt Δx (exactState … n) j = (1−ν)·exactState … n j + ν·u₀(samplePoint j + Δx − a·n·Δt)`
  via `update_of_negativeVelocity` + `sample_shift_succ`.
- `truncation_apply_neg` : the `+`-shifted truncation identity above.
- `truncation_supNorm_le_neg` : `‖τ‖∞ ≤ M·ν(1+ν)·Δx²` (reuses `remainder_bound`).
- `error_supNorm_le_neg`, `upwind_global_error_bound_neg` : the `a < 0` mirrors of
  R6's accumulation and global bound (bound stated with `|a|`, i.e. `−a`).
- `upwind_global_error_bound_general` (headline) : for `a ≠ 0`,
  `‖numericalⁿ − exactⁿ‖∞ ≤ (1+courant a Δt Δx)·|a|·(n·Δt)·M·Δx`, by sign split.
- `upwind_convergence_general` : the `Δx → 0⁺` corollary for the unified ceiling
  (the existing sign-generic `upwind_convergence` already covers the ceiling
  function; this restates it at `|a|` for the general head, or reuses it directly).

### Proof skeleton
1. `sample_shift_succ` — mirror of R6 lemma 1; `ZMod.val` + periodicity, offset `+1`.
2. `update_exactState_apply_neg` — `rw [update_of_negativeVelocity …]`, then `sample_shift_succ`.
3. `truncation_apply_neg` — algebra from (2) with `a·Δt = −ν·Δx` (`a < 0`).
4. `truncation_supNorm_le_neg` — pointwise, `remainder_bound` at `s = ν·Δx` and `s = Δx` (negative-direction), triangle; identical constant reconciliation to R6.
5. `error_supNorm_le_neg` — induction identical in shape to R6's, `update_supNormNonexpansive` for stability.
6. `upwind_global_error_bound_neg` — substitute `courant = −a·Δt/Δx` (`a<0`), `field_simp`.
7. `upwind_global_error_bound_general` — `rcases lt_trichotomy a 0`; `a<0` → (6); `a>0` → R6's `upwind_global_error_bound` with `a = |a|`; `a=0` excluded by hypothesis `a ≠ 0`.

## Scope

**In:** `a ≠ 0` (both signs); C² periodic `u₀` with `|u₀''| ≤ M`; existing CFL (`ν ≤ 1`).
**Out:** `a = 0` (degenerate identity; bound collapses to 0 — excluded to keep the
claim boundary as "nonzero velocity"). Variable/nonlinear flux, higher order,
sharp constant — as before.

## R7 rung artifacts (full frozen-bundle discipline)

- `specs/R7-STATEMENTS-v1.txt` — 8th signed bundle: the new declaration types
  (defs are R6's, referenced not redefined; bundle carries the new theorem types).
  Opens `namespace CourantKernel`. SHA-256 pinned in `tools/check_repo_contracts.py`
  (bundle count 7 → 8).
- `specs/R7-convergence-signed.md` — informal spec (SQ-R7-…).
- `Tests/R7Signatures.lean` (mirror `Tests/R6Signatures.lean`), `Tests/R7Convergence.lean`
  (acceptance incl. a genuine `M>0` `a<0` sine witness), `Tests/R7AxiomAudit.lean`.
- `CourantKernel/AxiomAudit.lean` — add R7 theorem names to `audit_axioms`, bump the
  count literal; import `CourantKernel.ConvergenceSigned`; update
  `tools/test_check_axiom_manifest.py` hardcoded counts.
- `docs/THEOREM-INVENTORY.md` — new `R7-CONVERGENCE-SIGNED v1` group (notes it
  subsumes R6's `a>0` result); header count bump.
- `docs/API.md` — `ConvergenceSigned.lean` stable-surface entry (headline
  `upwind_global_error_bound_general`), noting it consumes R6 + R2.
- `specs/SOURCE-MAP.md` — R7 as a **project extension**.
- `experiments/reproduce.py` — an `a<0` sine scenario (`upwind-convergence-sine-negative`)
  measured against `(1+ν)·|a|·(n·Δt)·M·Δx`; gated in `validate_runs`.
- `README.md` — "What is proved" convergence row updated to "any nonzero velocity";
  claim boundary notes `a ≠ 0` now covered (still disclaiming `a=0` triviality,
  higher order, sharp constant, other schemes).
- `CHANGELOG.md` — `[0.4.0]` R7 entry.

`docs/methodology-events.jsonl` is one-event-per-gate; not extended (the six gate
categories cover R7). No new gate rows.

## Verification / acceptance

The full CI-superset gate stays green, plus: `check_repo_contracts.py` attests 8
bundles; `check_axiom_manifest.py` reconciles the new count; the `a<0` reproduction
scenario's measured error sits under the `|a|` ceiling; `#print axioms
upwind_global_error_bound_general` shows only propext/Classical.choice/Quot.sound.

## Risks & mitigations

- **`sample_shift_succ` (`+1` wraparound)** — the only fiddly piece; identical
  `ZMod.val` + periodicity pattern as R6's proven `sample_shift`, offset flipped.
- **Constant reconciliation** — same `M·ν(1+ν)·Δx²` as R6; `remainder_bound` reused
  as-is with negative `s`.
- **Sign-split arithmetic** in the general head — `a = |a|` for `a>0`, `|a| = −a`
  for `a<0`; `field_simp`/`abs_of_pos`/`abs_of_neg`.
- **Fallback** — if the unified head proves awkward, ship the `a<0` mirror + a
  `∨`-form combined statement; but the sign split is routine.

## Reassess gate

After R7 lands green and reviewed: release (v0.4.0), then decide item (2) — the
floating-point bridge (small) — as the next, more exploratory direction.
