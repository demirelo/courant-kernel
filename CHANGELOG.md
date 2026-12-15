# Changelog

All notable changes to Courant Kernel are recorded here. The frozen statement
bundles under `specs/` are immutable by SHA-256 digest; any change to their
bytes is recorded below as an amendment with old→new digests.

## [Unreleased]

- Add R13 synthesis for uniform periodic AD2 operators. Six Lean theorems
  establish exact equality with repeated updates. See [the guide](docs/SYNTHESIS.md)
  for the numerical limits and a reproducible comparison.

- Add the R12 centered 2D advection–diffusion solver, 12 exact rational
  theorems and a reproducible Lanyon component comparison. See
  [the solver guide](docs/AD2.md) for the supported domain.

- Add the R11 verification framework with 42 theorems covering executable
  stencils, signed 2D and 3D transport, frozen convolutional layers and
  binary64 trace checking.
- Generate and replay Lean certificates from JSON with `tools/certify.py`.
  See [the framework guide](docs/FRAMEWORK.md) for examples and limits.

- Add seven R10 theorems on error propagation, signed-upwind interpolation,
  convergence under grid refinement and conditional total error.
- Build library and acceptance modules together with `lake build --wfail CourantKernel Tests`.
  CI checks coverage of both source trees. Lake can reuse unchanged modules.
- Replace full Mathlib imports with specific dependencies. Downstream code
  that used unrelated Mathlib declarations may need explicit imports.

## [0.6.0] - 2026-07-23

### Added
- R9 multi-step floating-point bridge (`CourantKernel/FloatBridgeMultiStep.lean`, namespace
  `CourantKernel.FloatBridge`): the first multi-step floating-point result. Three machine-checked
  theorems — `update_supNorm_le` (one exact-real `update` step does not increase the sup norm,
  `‖update w‖∞ ≤ ‖w‖∞`, under CFL), `iteratedUpdate_supNorm_le` (the exact-real trajectory never
  exceeds the initial sup norm, `‖(update)^[n] v₀‖∞ ≤ ‖v₀‖∞`), and the headline
  `flUpdate_iterate_error_le`. Under the same assumed `(1+δ)` binary64 rounding model as R8
  (`RoundingModel`; the headline hypothesizes `2u < 1`, as R8's already did), for `a > 0`, CFL, and `ν = courant a dt dx`, the
  iterated computed trajectory differs from the certified exact-real trajectory by at most
  `((1 + γ₂(u))ⁿ − 1)·‖v₀‖∞ ≈ n·γ₂(u)·‖v₀‖∞`. The proof composes the R8 one-step bound
  (`flUpdate_error_le_update`) with the R2 stability contracts (`update_supNormNonexpansive`,
  `update_global_range`) and adds no new numerical-analysis mathematics. Axiom-clean (`propext`,
  `Classical.choice`, `Quot.sound` only), non-vacuous (identity-oracle witness); the axiom-audit
  manifest count rises `164` → `167` (R9 adds three). This is a
  CONDITIONAL bound — it is computed-vs-exact-scheme (NOT computed-vs-true-PDE; composing with
  R6/R7 would give computed-vs-true-solution, but only under the model, and R9 does not sign
  that), scope `a > 0`, and asserts no IEEE-754/C/`Float` correspondence.
- Tenth signed statement bundle `specs/R9-STATEMENTS-v1.txt`, SHA-256
  `9a68ce9673acc3c39370ea468e452b7c66d398793584ca87f6e9526738e6520d`, with informal spec
  `specs/R9-multistep-fp.md` and acceptance modules `Tests/R9Signatures.lean`,
  `Tests/R9MultiStep.lean`, and `Tests/R9AxiomAudit.lean`.
- Illustrative binary64 reproduction of the n-step rounding bound in `experiments/reproduce.py`.

### Changed
- `docs/THEOREM-INVENTORY.md` count `164` → `167` with a new `R9-FP-MULTISTEP v1` group and the
  header updated from nine to ten signed statement bundles; `docs/API.md` gains a
  `FloatBridgeMultiStep.lean` entry; `specs/SOURCE-MAP.md` records R9 as a project extension.

## [0.5.0] - 2026-07-22

### Added
- R8 floating-point bridge (`CourantKernel/FloatBridge.lean`, namespace `CourantKernel.FloatBridge`):
  the first result touching floating-point execution. Under an abstract `(1+δ)` binary64 rounding
  model (a `RoundingModel` structure whose `round_spec` is an ASSUMPTION, not a theorem about Lean
  `Float`, Mathlib `FP.Float`, generated C, or hardware), one signed-upwind step (`a>0`) computed as
  two rounded multiplications then one rounded addition differs from the certified exact-real
  `SignedUpwind.update` by at most `γ₂(u)·‖v‖∞ = ‖v‖∞/(2⁵²−1)` for `u = 2⁻⁵³`; a variant rounding
  `1−ν` at runtime gives `γ₃(u)·‖v‖∞`. Fourteen machine-checked theorems, axiom-clean, non-vacuous
  (identity-oracle witness). This is a CONDITIONAL, single-step bound — no IEEE-754/C/Float
  correspondence, no multi-step accumulation.
- Ninth signed statement bundle `specs/R8-STATEMENTS-v1.txt` + informal spec `specs/R8-float-bridge.md`
  + acceptance modules `Tests/R8Signatures.lean`, `Tests/R8FloatBridge.lean`, `Tests/R8AxiomAudit.lean`.
- Illustrative binary64 reproduction of the one-step rounding bound in `experiments/reproduce.py`.

### Changed
- `docs/THEOREM-INVENTORY.md` count `150` → `164` with a new `R8-FLOAT-BRIDGE v1` group;
  `docs/API.md` gains a `FloatBridge.lean` entry; `docs/REAL-VS-FLOAT.md` records the conditional
  floating-point boundary R8 crosses; `specs/SOURCE-MAP.md` records R8 as a project extension.
- README claim boundary updated: R8 certifies a conditional one-step rounding bound under an assumed
  model, and the repo continues to disclaim IEEE-754 / generated-C / concrete-`Float` correspondence.

## [0.4.0] - 2026-07-22

### Added
- R7 unified `a ≠ 0` convergence certificate: nine machine-checked theorems in
  `CourantKernel/ConvergenceSigned.lean` (namespace `CourantKernel.Upwind1DConvergence`)
  extending R6's `a > 0` first-order global error bound to `a < 0` by mirroring the
  sampling-shift, truncation, and error-accumulation halves on the right-shift upwind stencil,
  then unifying both signed branches into a single bound for any nonzero velocity:
  `‖numerical − exact‖∞ ≤ (1+ν)·|a|·(n·Δt)·M·Δx`, the same explicit constant as R6 (no `1/2`
  factor), plus the corresponding `Δx → 0⁺` convergence corollary. R7 introduces no new
  definitions — it reuses the R6 definitions verbatim — and reuses the R2 stability contract
  `SignedUpwind.update_supNormNonexpansive` and the direction-agnostic R6 Taylor bound
  `remainder_bound` rather than reproving either. This rung subsumes R6-CONVERGENCE's `a > 0`
  result.
- Eighth signed statement bundle `specs/R7-STATEMENTS-v1.txt`, SHA-256
  `9a7c0667f56bbcbba5cc827512adb4dd6e7a5811d323a256b842be8fadae2b39`, with informal spec
  `specs/R7-convergence-signed.md` and acceptance modules `Tests/R7Signatures.lean`,
  `Tests/R7Convergence.lean`, and `Tests/R7AxiomAudit.lean`.
- Independent binary64 reproduction of the R7 negative-velocity error ceiling in
  `experiments/reproduce.py` (`upwind-convergence-sine-negative`), gated on the proven
  `upwind_global_error_bound_general` bound.

### Changed
- `docs/THEOREM-INVENTORY.md` theorem count `141` → `150` with a new
  `R7-CONVERGENCE-SIGNED v1` group; `docs/API.md` gains a `ConvergenceSigned.lean`
  stable-surface entry; `specs/SOURCE-MAP.md` records R7 as a project extension.
- README "What is proved" convergence row now states convergence for any nonzero velocity
  `a ≠ 0` (bound `(1+ν)|a|(nΔt)MΔx`), and the claim boundary discloses the R7 unification
  while still disclaiming `a = 0`, higher-order accuracy, sharp constants, and other schemes.

### Fixed
- Repo-audit fix wave: the axiom-manifest source checker now discovers `protected` and
  attribute-decorated theorems (and documents the deliberate exclusion of `private` theorems),
  tracks named sections without popping enclosing namespaces, and ignores comment markers
  inside string literals; the methodology-event checker rejects dashless dates; the binary64
  reproduction scenarios now gate on sup-norm distance to their analytic references; the
  checker regression suite's stale theorem count (129) was updated to 132; the three
  `Examples.lean` theorems are disclosed in the theorem inventory and API overview as
  `EXAMPLES-EXTENSION`.

## [0.3.0] - 2026-07-22

### Added
- R6 convergence certificate: nine machine-checked theorems in `CourantKernel/Convergence.lean`
  (namespace `CourantKernel.Upwind1DConvergence`) proving a second-order local truncation bound
  `‖τⁿ‖∞ ≤ M·ν(1+ν)·Δx²` and a first-order global error bound `‖eⁿ‖∞ ≤ (1+ν)·a·(n·Δt)·M·Δx` for
  the signed-upwind scheme at `a > 0` on `C²` periodic initial data, plus a `Δx → 0⁺`
  convergence corollary at fixed final time. Both constants are proved exactly as stated, with
  no `1/2` factor, reusing the already-certified R2 stability contract
  `SignedUpwind.update_supNormNonexpansive` for the stability half.
- Seventh signed statement bundle `specs/R6-STATEMENTS-v1.txt`, SHA-256
  `0b3fd87dc3e4dac9fac47b9caae869efb571ac9573dcd14a173aaf3727591fd7`, with informal spec
  `specs/R6-convergence.md` and acceptance modules `Tests/R6Signatures.lean`,
  `Tests/R6Convergence.lean`, and `Tests/R6AxiomAudit.lean`.
- Independent binary64 reproduction of the R6 error ceiling in `experiments/reproduce.py`
  (`upwind-convergence-sine`), gated on the proven bound.

### Changed
- `docs/THEOREM-INVENTORY.md` theorem count `132` → `141` with a new `R6-CONVERGENCE v1` group;
  `docs/API.md` gains a `Convergence.lean` stable-surface entry; `specs/SOURCE-MAP.md` records R6
  as a project extension.
- README "What is proved" table gains a convergence row, and the claim boundary now discloses
  the certified first-order convergence result instead of the prior blanket disclaimer.

## [0.2.0] - 2026-07-22

### Changed
- Renamed the Lake package and Lean namespace `CertifiedNumerics` → `CourantKernel`.
  This is a packaging rename with no change to any mathematical statement or proof.

### Frozen-bundle amendment
The six signed statement bundles were re-signed after the namespace rename
(the only byte change is `namespace CertifiedNumerics` → `namespace CourantKernel`):

| Bundle | Old version → new | Old SHA-256 → new SHA-256 |
|---|---|---|
| R0 | v1 → v2 | 72c35a216301fdcfe8145e52d352fd3b551976144a17dc8d47baa41eea0a6d7e → bc6e28c790ae1a3b65eca114b4b0326550c8f0d4bad577fb696fdabbf1b9e523 |
| R1 | v1 → v2 | cf4812367587841bb520a9a1829eaa7bf6c2aa528ed607ab9aa612fb5a08458f → 1f37f996142570ba3559fb67950a4ac2c04de2d630be7798574cd01185685dae |
| R2 | v2 → v3 | d89ea98e6ab39cbddfbd59b2f19f1b0b6b7fcb1e6014812f3845c52b5fced606 → 2bb83aa1608831fd244a3a28152dce811bb9c41af1c13ad94282f5c8e09f496e |
| R3 | v1 → v2 | b1930a6cf03262edd586ac2f60cc8961edd7497dd5d47b568b0ed4333c330d5b → e0ed8143d0f416c05d3d9103297f65ddafd105b242fb1b0010c53b944caaa054 |
| R4 | v1 → v2 | bf0097afecdb14c31da247b96be155a62621668a98988d5b83de85fd46979b58 → dcbb020ca0dda15b7f551b58bff1e675adcbd623c9326e01b131a96bff960483 |
| R5 | v1 → v2 | 2c28314c172c64cadeec257112245d6ca5c7b213162b1380ff7f7d606d014a45 → bdfb10c8774c122c292f451ae21d8b1c13884e6202babaddb938f10cbdde0e55 |
