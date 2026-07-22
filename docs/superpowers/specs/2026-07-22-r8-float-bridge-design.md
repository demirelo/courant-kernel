# Design: R8 — floating-point bridge (one-step forward rounding-error bound)

Date: 2026-07-22
Status: Approved (3-flop headline + runtime-`1−ν` γ₃ variant; pure relative model, no underflow)

## Goal

Cross the exact-real ↔ floating-point gap for the first time in this repo: a
machine-checked **forward rounding-error bound for ONE signed-upwind step as
computed in binary64**, under the standard abstract rounding model. One step, no
accumulation. This converts "we proved the ideal-real math" into "we proved that
the single computed step, under the standard (1+δ) model, deviates from the ideal
by an explicit, tiny amount."

Success = a signed R8 bundle, axiom-audited, tying the computed update to the
repo's certified `SignedUpwind.update` via `ν = courant a dt dx`, with the
claim-boundary and `docs/REAL-VS-FLOAT.md` updated to record precisely what does
and does not cross the gap.

## Feasibility (why an abstract model)

Established by inspection: Lean 4's `Float` is opaque/native with no proof API;
this Mathlib has no rounding-error theory (`Mathlib/Data/FP/Basic.lean` is only an
experimental definitional representation — `FloatCfg`/`ValidFinite`/round-to-nearest
— with no `|fl(x∘y) − (x∘y)| ≤ u·|…|` lemmas). Bit-level float reasoning is
therefore intractable here. The honest route is the standard Higham (1+δ) model
stated as a **hypothesis over ℝ**, explicitly NOT a theorem about Lean `Float`,
Mathlib `FP.Float`, the compiler, or hardware.

## The formalization

New module `CourantKernel/FloatBridge.lean`, namespace `CourantKernel.FloatBridge`.

### Rounding model (pure relative; no underflow)

```lean
/-- Higham's standard relative rounding at one exact real argument. -/
def RelativeRoundAt (fl : ℝ → ℝ) (u x : ℝ) : Prop :=
  ∃ δ : ℝ, |δ| ≤ u ∧ fl x = x * (1 + δ)

/-- An abstract binary64 rounding oracle. This is an ASSUMED real-arithmetic
contract, not a theorem about Lean's native `Float`. -/
structure RoundingModel where
  fl : ℝ → ℝ
  unitRoundoff : ℝ
  unitRoundoff_pos : 0 < unitRoundoff
  round_spec : ∀ x : ℝ, RelativeRoundAt fl unitRoundoff x

def gamma (k : ℕ) (u : ℝ) : ℝ := (k : ℝ) * u / (1 - (k : ℝ) * u)

def binary64UnitRoundoff : ℝ := 1 / (2 : ℝ) ^ 53   -- 2⁻⁵³
```

### Computed updates (evaluation order a real code uses)

```lean
variable {G : PeriodicGrid}

/-- Two rounded multiplications then one rounded add. -/
def flCombine (R : RoundingModel) (w0 w1 x y : ℝ) : ℝ :=
  R.fl (R.fl (w0 * x) + R.fl (w1 * y))

/-- Headline: exact prepared weights w₀ = 1−ν, w₁ = ν (3 flops). -/
def flUpdate (R : RoundingModel) (ν : ℝ)
    (v : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) : ℝ :=
  flCombine R (1 - ν) ν (v j) (v (j - 1))

/-- Variant: `1.0 − ν` also rounded at runtime (4 flops on the center path). -/
def flUpdateRoundedW0 (R : RoundingModel) (ν : ℝ)
    (v : PeriodicGrid.State G) (j : PeriodicGrid.Cell G) : ℝ :=
  flCombine R (R.fl (1 - ν)) ν (v j) (v (j - 1))
```

### Theorems

Let `q̂ = flUpdate`, `q = (1−ν)·x + ν·y`, `x = v j`, `y = v (j−1)`, `u = R.unitRoundoff`.
Exact decomposition (verified): `q̂ − q = w₀x[(1+δ₀)(1+δ₂)−1] + w₁y[(1+δ₁)(1+δ₂)−1]`,
each factor `≤ 2u+u² ≤ γ₂` (for `2u<1`), then convexity (`w₀,w₁≥0`, sum 1).

1. `flUpdate_error_weighted` : `|flUpdate R ν v j − ((1−ν)·v j + ν·v(j−1))| ≤ γ₂(u)·((1−ν)|v j| + ν|v(j−1)|)` (needs `0≤ν≤1`, `2u<1`).
2. `flUpdate_error_le` : ... `≤ γ₂(u)·U` given `∀ i, |v i| ≤ U`.
3. **Headline** `flUpdate_error_le_update` : ties to the repo's certified update — for `0<a`, `CFL a dt dx`, `ν = courant a dt dx`, `2u<1`, `∀i,|v i|≤U`:
   `|flUpdate R ν v j − SignedUpwind.update a dt dx v j| ≤ γ₂(u)·U`
   (via `SignedUpwind.update_of_nonnegativeVelocity` + `courant_nonnegative`).
4. `flUpdateRoundedW0_error_le` and `flUpdateRoundedW0_error_le_update` : the runtime-`1−ν`
   variant, center path through 3 roundings ⇒ `γ₃`, neighbor through 2 ⇒ `γ₂`; combined
   `≤ γ₃(u)·U` (needs `3u<1`).
5. `binary64UnitRoundoff_pos`, `binary64_two_mul_lt_one`, `binary64_three_mul_lt_one`
   (concrete `u = 2⁻⁵³` instances so the bound specializes to `U/(2⁵²−1)` and `~3u·U`).

For binary64: `γ₂(2⁻⁵³) = 2⁻⁵²/(1−2⁻⁵²) = 1/(2⁵²−1) ≈ 2.22·10⁻¹⁶`.

### Proof skeleton (3 load-bearing lemmas)

- `two_factor_error_le` : `|δ₁|≤u → |δ₂|≤u → |(1+δ₁)(1+δ₂)−1| ≤ 2u+u²` (`ring` then `abs_add_le`/`abs_mul`).
- `two_factor_bound_le_gamma_two` : `0≤u → 2u<1 → 2u+u² ≤ γ₂ u` (`div` + `nlinarith`).
- `convex_two_abs_le` : `0≤ν → ν≤1 → |x|≤U → |y|≤U → (1−ν)|x|+ν|y| ≤ U`.
- Main: `rcases R.round_spec …` three times for `flUpdate` (four for the γ₃ variant);
  `ring` for the exact decomposition; `abs_add_le`/`abs_mul`/`gcongr`; convexity for the `U` bound.
No `Finset` needed (two-point stencil).

## Scope

**In:** one step; pure relative (1+δ) model; the 3-flop headline (γ₂) AND the
runtime-`1−ν` variant (γ₃); tied to `SignedUpwind.update` for `a>0` via `ν=courant`.
**Out (deliberately, disclosed):** underflow/subnormal & overflow; NaN/Inf; the
coefficient pipeline producing ν (ν is an exact real input); input conversion of
`v`; multi-step accumulation; the flux-form evaluation / FMA / reassociation; and
crucially, any claim that Lean's native `Float` satisfies the model (the (1+δ)
property is an ASSUMPTION). `a<0` variant is a trivial mirror, deferred.

## R8 rung artifacts (full frozen-bundle discipline)

- `specs/R8-STATEMENTS-v1.txt` — 9th signed bundle (the rounding-model structure,
  `flUpdate`/`flUpdateRoundedW0`, and the theorem types), `namespace CourantKernel`.
  SHA-256 pinned in `tools/check_repo_contracts.py` (count 8 → 9).
- `specs/R8-float-bridge.md` — informal spec + the exhaustive assumption list.
- `Tests/R8Signatures.lean` + `Tests/R8FloatBridge.lean` (acceptance, incl. a concrete
  `RoundingModel` witness — e.g. `fl = id`, `u = binary64UnitRoundoff` — showing the
  theorem is inhabited/non-vacuous) + `Tests/R8AxiomAudit.lean`.
- `CourantKernel/AxiomAudit.lean` — add R8 public theorems to `audit_axioms`; bump
  count; `import CourantKernel.FloatBridge`. Update `tools/test_check_axiom_manifest.py`.
- `docs/THEOREM-INVENTORY.md` — new `R8-FLOAT-BRIDGE v1` group; header count bump.
- `docs/API.md` — `FloatBridge.lean` stable-surface entry.
- `docs/REAL-VS-FLOAT.md` — **carefully updated**: R8 is the first result that says
  anything about float execution; record precisely that it is a *conditional* bound
  under an *assumed* model, not IEEE-754/C conformance.
- `specs/SOURCE-MAP.md` — R8 as a project extension.
- `README.md` — "What is proved" gains a "Floating point" row (the conditional
  one-step bound); the "Claim boundary" section updated: the repo still disclaims
  IEEE-754/C correspondence and bit-level `Float` semantics, but now DOES certify a
  conditional forward-error bound under the standard rounding model.
- `experiments/reproduce.py` — an ILLUSTRATIVE binary64 reproduction: compute the
  actual Python-`float` 3-flop update, compare to the exact-rational update, and
  check the measured rounding error ≤ γ₂·U. Framed as evidence the model is realistic,
  NOT as proof (the theorem is about the abstract model).
- `CHANGELOG.md` — `[0.5.0]` R8 entry.

## Verification / acceptance

Full CI-superset gate green, plus: `check_repo_contracts.py` attests 9 bundles;
`check_axiom_manifest.py` reconciles the new count; the illustrative reproduction
passes; `#print axioms` on the R8 theorems shows only propext/Classical.choice/Quot.sound.

## Claim-boundary language (headline)

> Under any real-valued rounding oracle satisfying Higham's relative-error model
> with unit roundoff `2⁻⁵³` (an assumed contract, not a theorem about Lean `Float`),
> the specified 3-flop evaluation of one signed-upwind step differs from the exact
> prepared-weight update at a cell by at most `γ₂·‖v‖∞ = ‖v‖∞/(2⁵²−1)`, given
> `ν ∈ [0,1]` and no overflow/underflow/NaN. This establishes NO bit-level IEEE-754
> correspondence, no generated-code conformance, and no multi-step behavior.

## Risks & mitigations

- **Over-claiming the model as fact** — mitigated by the structure's docstring, the
  spec assumption list, and REAL-VS-FLOAT.md all stating the (1+δ) property is assumed.
- **Non-vacuity** — include a concrete `RoundingModel` witness in the tests so the
  theorem is provably inhabited (e.g. `fl = id`).
- **γ₃ arithmetic (`3u<1`)** — a concrete binary64 lemma discharges it.

## Reassess gate

After R8 lands green and reviewed: release v0.5.0. Natural follow-ups (not now):
the `a<0` mirror, an underflow-η variant, or a coefficient-pipeline error term.
