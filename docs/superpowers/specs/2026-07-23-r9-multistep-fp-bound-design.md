# Design: R9 — multi-step floating-point error bound (conditional)

Date: 2026-07-23
Status: Proposed (awaiting review)

## Goal

Extend R8's *one-step* conditional rounding bound to an *n-step* bound: under the
same abstract `(1+δ)` binary64 rounding model, the fully-computed trajectory
`(flUpdate)ⁿ v₀` stays within an explicit, closed-form distance of the exact-real
trajectory `(update)ⁿ v₀`. This is the floating-point analogue of the R6/R7
convergence result and the most direct honest narrowing of the exact↔float gap
reachable from what is already on `main`.

> **Headline:** for `a > 0`, CFL, and a `RoundingModel R` with unit roundoff `u`
> (`2u < 1`):
> `‖(flUpdate R ν)ⁿ v₀ − (update a Δt Δx)ⁿ v₀‖∞ ≤ ((1 + γ₂(u))ⁿ − 1)·‖v₀‖∞`,
> where `γ₂(u) = 2u/(1−2u)`. For small `γ₂` this is `≈ n·γ₂·‖v₀‖∞` — roundoff
> accumulates at worst linearly in the step count.

## What this does and does not claim

- **Does:** bound the accumulated rounding error of `n` computed steps against the
  ideal real-arithmetic scheme, *under the assumed rounding model*, with an
  explicit constant.
- **Does not:** discharge the rounding model (still an assumed contract, not a
  theorem about Lean `Float` / IEEE-754); say anything about the exact↔true-PDE
  error (that is R6/R7); cover `a ≤ 0` (matches R8's `a > 0` scope).
- The n-step bound composed with R6/R7 would give computed-vs-*true-solution*,
  but only under the model; R9 deliberately stops at computed-vs-exact-scheme and
  states the composition as a remark, not a signed theorem.

## Verified feasibility (ingredients already on `main`)

- **Local one-step error** — `FloatBridge.flUpdate_error_le_update` (R8):
  `(0 < a) → CFL → ν = courant → 2u < 1 → (∀ i, |v i| ≤ U) →`
  `|flUpdate R ν v j − update a Δt Δx v j| ≤ γ₂(u)·U`. Stated with a *uniform
  pointwise bound* `U`, which is exactly what the induction carries.
- **Contraction** — `Upwind.update_supNormNonexpansive` (R2): two-state
  `‖S u − S w‖∞ ≤ ‖u − w‖∞` under CFL.
- **Range preservation** — `update_global_range` (R2): `update` keeps a state
  inside `[lower, upper]`; with `±‖v₀‖∞` this gives `‖Sⁿ v₀‖∞ ≤ ‖v₀‖∞` (needs the
  one-line helper `update_zero_state : update a Δt Δx 0 = 0`, or is obtained
  directly from the range contract).

## Derivation (to be formalized)

`S := update a Δt Δx`, `T := flUpdate R ν`, `wₙ := Tⁿ v₀`, `eₙ := Tⁿ v₀ − Sⁿ v₀`.

```
e_{n+1} = (T wₙ − S wₙ) + (S wₙ − S (Sⁿ v₀))
‖e_{n+1}‖∞ ≤ γ₂·‖wₙ‖∞        (R8, U = ‖wₙ‖∞)
            + ‖eₙ‖∞            (R2 nonexpansive)
‖wₙ‖∞ ≤ ‖Sⁿ v₀‖∞ + ‖eₙ‖∞ ≤ ‖v₀‖∞ + ‖eₙ‖∞    (range preservation)
⇒ ‖e_{n+1}‖∞ ≤ (1+γ₂)·‖eₙ‖∞ + γ₂·‖v₀‖∞,  e₀ = 0
⇒ ‖eₙ‖∞ ≤ ((1+γ₂)ⁿ − 1)·‖v₀‖∞          (geometric closed form)
```

## Architecture

New module `CourantKernel/FloatBridgeMultiStep.lean`, namespace
`CourantKernel.FloatBridge` (new declarations; R8's `FloatBridge.lean` and its
frozen bundle are **not** modified). Imports `CourantKernel.FloatBridge`.

### New declarations
- `iteratedFlUpdate R ν n := (flUpdate R ν)^[n]` and
  `iteratedUpdate a Δt Δx n := (update a Δt Δx)^[n]` (thin wrappers over
  `Function.iterate`, for statement readability; may inline if cleaner).
- `update_zero_state` : `update a Δt Δx 0 = 0` (helper, if not already derivable).
- `exact_trajectory_supNorm_le` : `‖v₀‖∞ ≤ U → ∀ i, |(update a Δt Δx)^[n] v₀ i| ≤ U`.
- `computed_trajectory_supNorm_le` : `∀ i, |wₙ i| ≤ (1+γ₂)ⁿ·U` (or the
  `‖v₀‖∞ + ‖eₙ‖∞` form actually used in the induction).
- `flUpdate_iterate_error_le` **(headline)** :
  `‖(flUpdate R ν)^[n] v₀ − (update a Δt Δx)^[n] v₀‖∞ ≤ ((1+γ₂(u))ⁿ − 1)·‖v₀‖∞`.
- `flUpdate_iterate_error_le_linear` (corollary) : the friendlier
  `≤ n·(1+γ₂)ⁿ⁻¹·γ₂·‖v₀‖∞` **or** a documented `≈ n·γ₂·‖v₀‖∞` remark — whichever
  form elaborates cleanly; the closed-form geometric bound is the substantive one.

### Proof skeleton
1. `update_zero_state` (or use range contract directly) → single-state
   `‖S w‖∞ ≤ ‖w‖∞`.
2. `exact_trajectory_supNorm_le` — induction on `n`, range preservation.
3. Error recurrence `‖e_{n+1}‖∞ ≤ (1+γ₂)‖eₙ‖∞ + γ₂‖v₀‖∞` — one step, R8 + R2.
4. Solve the recurrence to `((1+γ₂)ⁿ−1)‖v₀‖∞` — induction + `geom_series`/`ring`.

## R9 rung artifacts (full frozen-bundle discipline)

- `specs/R9-STATEMENTS-v1.txt` — 10th signed bundle (the new def + theorem types),
  `namespace CourantKernel`; SHA-256 pinned in `tools/check_repo_contracts.py`
  (bundle count 9 → 10).
- `specs/R9-multistep-fp.md` — informal spec (SQ-R9-…).
- `Tests/R9Signatures.lean` — **type AND `rfl` body pins** for the new defs
  (mirroring the R8 body-pin discipline just added in `bb4faec`);
  `Tests/R9MultiStep.lean` acceptance (incl. a concrete nonzero-`v₀`, `n≥2`,
  identity-oracle witness proving non-vacuity); `Tests/R9AxiomAudit.lean`.
- `CourantKernel/AxiomAudit.lean` — add R9 theorems to `audit_axioms`, bump the
  count literal; import `FloatBridgeMultiStep`; update
  `tools/test_check_axiom_manifest.py` count.
- `docs/THEOREM-INVENTORY.md` — new `R9-FP-MULTISTEP v1` group; header count bump.
- `docs/API.md` — `FloatBridgeMultiStep.lean` entry (consumes R8 + R2).
- `docs/REAL-VS-FLOAT.md` — extend the R8 section: the bridge now covers `n` steps
  under the model; the "model still assumed" and "not IEEE-754/Float" caveats are
  restated, not weakened.
- `specs/SOURCE-MAP.md` — R9 as a **project extension**.
- `experiments/reproduce.py` — an illustrative binary64 check: run `n` real
  binary64 upwind steps, measure the sup-norm deviation from the exact-rational
  trajectory, assert it sits under `((1+γ₂)ⁿ−1)‖v₀‖∞`; gated in `validate_runs`.
- `README.md` — extend the Floating-point row to note the n-step bound; claim
  boundary unchanged in spirit (still conditional, still `a > 0`).
- `CHANGELOG.md` — `[0.6.0]` R9 entry.

`docs/methodology-events.jsonl` is one-event-per-gate; not extended.

## Verification / acceptance

Full CI-superset gate green, plus: `check_repo_contracts.py` attests 10 bundles;
`check_axiom_manifest.py` reconciles the new count; the n-step reproduction sits
under the ceiling; `#print axioms flUpdate_iterate_error_le` shows only
propext/Classical.choice/Quot.sound.

## Risks & mitigations

- **Geometric-sum closed form in Lean** — `(1+γ₂)ⁿ − 1 = γ₂·Σ(1+γ₂)ᵏ`; if the
  clean closed form is fiddly, fall back to the induction-native bound
  `‖eₙ‖∞ ≤ ((1+γ₂)ⁿ − 1)‖v₀‖∞` proved directly by induction (no explicit sum).
- **`‖wₙ‖∞` growth term** — carried as `‖v₀‖∞ + ‖eₙ‖∞`; avoids a separate
  `(1+γ₂)ⁿ` state-norm lemma if that proves awkward.
- **Fallback** — if the tight geometric constant resists, ship the honest linear
  bound `‖eₙ‖∞ ≤ n·(1+γ₂)ⁿ⁻¹·γ₂·‖v₀‖∞`; still an explicit n-step certificate.

## Reassess gate

After R9 lands green and is reviewed: make the repo public (user action), then
write the methods note (convergence + FP bridge + honesty methodology).
