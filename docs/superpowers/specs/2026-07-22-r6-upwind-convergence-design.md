# Design: R6 — first-order convergence of upwind (exact reals)

Date: 2026-07-22
Status: Approved (statement shape, C² regularity, full R6 rung, `a>0`-first, fixed-ν corollary)

## Goal

Prove, over exact reals, that the signed-upwind scheme converges to the exact
solution of 1D linear advection `uₜ + a uₓ = 0` on a finite periodic grid, with
an **explicit first-order error constant**, and a `Δx→0` limit corollary. This
turns one of the repository's own most prominent disclaimers ("does not claim a
convergence or accuracy-order theorem") into a certificate. To date, no such
theorem is formalized in Lean for a finite-volume scheme.

Success = the signed R6 bundle is CI-attested like R0–R5, the axiom audit covers
its public theorems, and a numerical reproduction measures the actual error
against the proven ceiling.

## Mathematical content

Continuous problem: exact solution `v(x,t) = u₀(x − a·t)` for periodic `u₀`.
Scheme (`a>0`, `ν = a·Δt/Δx`): `Uⱼⁿ⁺¹ = Uⱼⁿ − ν(Uⱼⁿ − Uⱼ₋₁ⁿ)`, which is exactly
`CourantKernel.SignedUpwind.update a Δt Δx` on `PeriodicGrid.State G`.

**Strategy: Lax-equivalence in miniature — stability + consistency ⇒ convergence.**
The stability half is already proved: `SignedUpwind.update_supNormNonexpansive`
(R2), the two-state bound `∀ u v, ‖U u − U v‖∞ ≤ ‖u − v‖∞` under CFL. R6 supplies
consistency and the assembly.

Per-step truncation at `y = xⱼ − a·tₙ` (with `h = Δx`, `aΔt = νh`) collapses to:

```
τⱼ = [u₀(y − νh) − u₀(y)] − ν·[u₀(y − h) − u₀(y)]
   = ½·ν·h²·[ν·u₀''(ξ₁) − u₀''(ξ₂)]        (two 2nd-order Taylor expansions)
```

giving `‖τ‖∞ ≤ ½·ν(1+ν)·M·Δx²`. Error recursion `eⁿ⁺¹ = S·eⁿ − τⁿ`, `e⁰ = 0`
(initial data sampled exactly), telescopes via stability + triangle inequality to
`‖eⁿ‖∞ ≤ n·‖τ‖∞`, and with `n·Δt = tₙ`, `n = tₙ·a/(ν·Δx)`:

```
‖eⁿ‖∞ ≤ ½·(1+ν)·a·tₙ·M·Δx.
```

First order in `Δx`, explicit constant. The `Δx→0` corollary is then immediate
(RHS is linear in `Δx`).

## Verified Mathlib dependencies (pinned v4.31.0)

- `Mathlib/Analysis/Calculus/Taylor.lean:390` `taylor_mean_remainder_bound`: for
  `ContDiffOn ℝ (n+1) f (Icc a b)` and `C` bounding `iteratedDerivWithin (n+1)`,
  `‖f x − taylorWithinEval f n (Icc a b) a x‖ ≤ C·(x−a)^(n+1)/n!`. At `n=1` this is
  exactly `|f x − f a − f'(a)(x−a)| ≤ C·(x−a)²` — the consistency lemma, in
  inequality (not existential) form. Load-bearing dependency; confirmed present.
- `Function.Periodic` (`Mathlib/Algebra/Ring/Periodic.lean`) — for the wraparound.
- `ZMod.val` (`Mathlib/Data/ZMod/Basic.lean`) — for the sampling bridge.

## Architecture

One new module `CourantKernel/Convergence.lean`, namespace
`CourantKernel.Upwind1DConvergence` (a scheme-specific namespace under
`CourantKernel`, matching the existing per-scheme convention).

### New scaffolding (the genuinely new public surface)

A hypothesis bundle carrying the continuous problem and its regularity — as an
explicit set of hypotheses on the theorem statements (not necessarily a single
`structure`, decided at plan time for what elaborates cleanly):

- grid `G : PeriodicGrid`, `Δx > 0`, `Δt`, `a > 0`, `ν = a·Δt/Δx`, with
  `SignedUpwind.CFL a Δt Δx` (`ν ≤ 1`);
- `u₀ : ℝ → ℝ`, `ContDiff ℝ 2 u₀`, `Function.Periodic u₀ (G.cells · Δx)`,
  `∀ x, |iteratedDeriv 2 u₀ x| ≤ M` (equivalently via `deriv (deriv u₀)`; the
  exact spelling is fixed at plan time to match the Taylor lemma's hypotheses).

Definitions:

- `samplePoint : G.Cell → ℝ := fun j => (j.val : ℝ) · Δx`
- `exactState (n : ℕ) : G.State := fun j => u₀ (samplePoint j − a · n · Δt)`
- `numericalState (n : ℕ) : G.State := (SignedUpwind.update a Δt Δx)^[n] (exactState 0)`
- `truncation (n : ℕ) : G.State := exactState (n+1) − SignedUpwind.update a Δt Δx (exactState n)`

### Proof skeleton (four lemmas)

1. **Sampling/shift bridge** (fiddliest): `update (exactState n) j = exactState n j
   − ν·(exactState n j − exactState n (j−1))`, with the `j.val = 0` wraparound
   (`j−1 ↦ N−1`) discharged by `Function.Periodic u₀ (N·Δx)`. `ZMod.val` case split
   on `j.val = 0` vs `≥ 1`.
2. **Truncation identity**: `truncation n j = [u₀(y−νh) − u₀(y)] − ν[u₀(y−h) − u₀(y)]`
   at `y = samplePoint j − a·n·Δt`. Algebra from lemma 1 + the `exactState (n+1)`
   definition (`a·(n+1)·Δt = a·n·Δt + νh`).
3. **Truncation bound**: `‖truncation n‖∞ ≤ ½·ν(1+ν)·M·Δx²`, two applications of
   `taylor_mean_remainder_bound` at `n=1` (expand `u₀(y−νh)` and `u₀(y−h)` about `y`,
   the linear terms cancel against the identity, second-derivative terms bounded by `M`).
4. **Error accumulation**: `‖numericalState n − exactState n‖∞ ≤ n·‖τ‖∞` by induction:
   `eⁿ⁺¹ = update(numericalState n) − exactState(n+1)
        = [update(numericalState n) − update(exactState n)] − truncation n`,
   so `‖eⁿ⁺¹‖ ≤ ‖eⁿ‖ + ‖τ‖` via `update_supNormNonexpansive` (u=numericalState n,
   v=exactState n) + triangle inequality; base `e⁰ = 0`.

### Headline results (signed into R6-STATEMENTS-v1)

- `upwind_truncation_bound` : `‖truncation n‖∞ ≤ ½·ν(1+ν)·M·Δx²`
- `upwind_global_error_bound` : `‖numericalState n − exactState n‖∞ ≤ ½·(1+ν)·a·(n·Δt)·M·Δx`
- `upwind_convergence` : the `Δx→0` corollary under fixed-`ν` refinement
  (`Δx→0`, `ν` held, `Δt = ν·Δx/a`, `n·Δt = T` fixed ⇒ error `→ 0`). Exact spelling
  (a `Filter.Tendsto`, or an ε–N statement, or the bound-driven `→0`) fixed at plan
  time; the quantitative bound is the substantive content and the corollary rides on it.

## Scope

**In (R6-v1):** `a > 0`; the four lemmas; the three headline theorems; the full
rung discipline.

**Out (candidate later extensions — the statement is written so these are additive,
not rewrites):**
- **Signed `a` (R6.1)** — `a < 0` flips the upwind direction and doubles the
  truncation case analysis; strong candidate if breadth is wanted.
- Variable-coefficient or nonlinear flux — out of the exact-real linear framework.
- Higher-order / SSP-RK2 accuracy — separate, larger.

The `a>0`-first and fixed-`ν` calls are deliberate; the design keeps signed-`a`
reachable as an added rung rather than a restatement.

## R6 rung artifacts (full frozen-bundle discipline)

- `specs/R6-convergence.md` — informal spec (statement identities SQ-R6-01…).
- `specs/R6-STATEMENTS-v1.txt` — signed bundle: the scaffolding definitions +
  the three theorem types, `namespace CourantKernel`. SHA-256 pinned in
  `tools/check_repo_contracts.py` `FROZEN_BUNDLES` (bundle count 6 → 7).
- `Tests/R6Signatures.lean` — pin public types + definition bodies (mirrors
  `Tests/R2Signatures.lean`); `Tests/R6Convergence.lean` + `Tests/R6AxiomAudit.lean`
  acceptance modules.
- `CourantKernel/AxiomAudit.lean` — add the R6 public theorems to the `audit_axioms`
  manifest; bump the count literal; keep `check_axiom_manifest.py` at count parity.
- `docs/THEOREM-INVENTORY.md` — new `R6-CONVERGENCE v1` group; update the header count.
- `docs/API.md` — `Convergence.lean` stable-surface entry; note it consumes R2 stability.
- `specs/SOURCE-MAP.md` — R6 as a **project extension** (no upstream driver); the
  continuous problem and sampling are explicit project constructions.
- `experiments/reproduce.py` — a reproduction scenario: sample a concrete C²
  periodic function (`sin`), run `n` upwind steps, and assert the measured sup-norm
  error ≤ the proven ceiling `½(1+ν)·a·tₙ·M·Δx`; ties into the existing
  `periodic-sine-upwind` scenario. Gated in `validate_runs` and byte-checked via
  `reproduce.py --check`.
- `CHANGELOG.md` — R6 entry under a new release section.
- `README.md` — add the convergence row to "What is proved"; the claim-boundary
  section is updated: the convergence disclaimer is replaced by the scoped R6 claim
  (still disclaiming accuracy-order beyond first order, generated-driver, and
  C/IEEE-754 correspondence).

Note: `docs/methodology-events.jsonl` is one-event-per-gate and is NOT extended;
the existing six gate categories cover the R6 material (statement sign-off, source
conformance as a project extension, Lean elaboration, axiom audit, numerical
reproduction, release hygiene). Their `recorded_at` may be refreshed; no new gate rows.

## Verification / acceptance

The existing full CI-superset gate must stay green, plus:
- `lake build --wfail` elaborates `Convergence.lean` and the R6 tests with no
  `sorry`/unexpected axioms (audited).
- `check_repo_contracts.py` attests 7 bundles; `check_axiom_manifest.py` reconciles
  the new count; `tools/test_check_axiom_manifest.py` count updated.
- The new reproduction scenario passes and its measured error sits under the ceiling.

## Risks & mitigations

- **Lemma 1 (ZMod.val wraparound)** — most likely fiddly-slow. Mitigation: prove the
  two `j.val` cases as separate helper lemmas; periodicity handles wraparound.
  Confirmed sound during design.
- **Taylor plumbing (`iteratedDerivWithin`/`taylorWithinEval` on `Icc`)** — some
  friction converting the `Within` forms to the global `ContDiff ℝ 2` hypothesis.
  De-risked: `taylor_mean_remainder_bound` is present and in the right shape.
- **Corollary spelling** — pick the form that elaborates cleanly; the bound carries
  the content, so a heavy `Filter` statement is not required.
- **Fallback if a proof obstacle forces a cut** — retain the `O(Δx)` first-order
  statement without the explicit constant; the constant is a strengthening, not the
  core claim.

## Reassess gate

After R6-v1 lands green: decide (a) signed-`a` R6.1, and (b) whether to make the
repo public (the user's stated trigger is R6 completion).
