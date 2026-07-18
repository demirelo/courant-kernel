# Certified Numerics implementation campaign

Normalized from `RESEARCH-PLAN-v1.1.md` on 2026-07-18. This file is the PR-sized execution contract
for `/implement`; the research plan remains authoritative on mathematical meaning, claim boundaries,
timeboxes, and descope rules.

## Campaign policy

- Base branch: `main`.
- One item below becomes exactly one PR.
- Core release scope is CN-00 through CN-07. CN-08 is optional before the first release. CN-09 is a
  September stretch item and is not part of the current core campaign.
- No proof-production item starts before 2026-08-01. Through 2026-07-31, work is limited to CN-00
  and at most the non-proof setup portion of CN-01, within the half-day Phase-0 budget.
- Every theorem statement follows the signed-off statement/audit protocol before proof search.
- Every code PR must pass `lake build`, elaborate all Lean acceptance modules, contain no
  `sorry`/`admit`, introduce no project-defined axioms, and pass the public-theorem axiom audit.
- The exact configured Best-of-2 Builders are used without substitution; the configured Reviewer is
  fresh and independent for every initial implementation and code-changing repair.

## Dependency graph

```text
CN-00 source/protocol freeze
  -> CN-01 Lean bootstrap and R0 calibration
      -> CN-02 R1 cyclic grid and convex-update foundation
          -> CN-03 R2 signed upwind
              -> CN-04 R3 advection-diffusion
                  -> CN-05 R4 Harten TVD interface
                      -> CN-06 R5 minmod instantiation
                          -> CN-07 audits, experiments, and release write-up
                          -> CN-08 SSP-RK2 transfer (optional, parallel with CN-07)
          -> CN-09 quantitative convergence (September stretch; also depends on CN-03)
```

## PR items

### CN-00 — Freeze sources, schemes, and production protocol

- Dependencies: none.
- Earliest start: immediately; no Lean proof production.
- Predicted areas: `specs/SOURCE-MAP.md`, `specs/PRIOR-ART.md`,
  `specs/PRODUCTION-PROTOCOL.md`, `specs/R1-foundation.md`, `specs/R2-upwind.md`,
  `specs/R5-minmod.md`, `logs/formalization-events.csv`, `README.md`.
- Tests required: no behavior-test diff; validate document completeness and event-schema shape.
- Acceptance:
  1. The Lanyon upstream commit SHA is frozen and every reused/reconstructed/unavailable component
     has a source-map row.
  2. Signed upwind and the intended fully discrete minmod scheme have explicit reconstruction,
     interface-state, flux, spatial-operator, update, and sign conventions; choices absent upstream
     are labeled project choices.
  3. The prior-art log covers numerical mechanization and AI-assisted formalization and removes any
     unsupported priority language.
  4. The production protocol freezes the observation unit, event fields, defect taxonomy,
     denominators, effort measures, versioning rule, and small-sample limitation before statement
     formalization begins.
  5. The source and terminology claims stay within the boundary in §1 and §3 of the research plan.

### CN-01 — Bootstrap Lean/Mathlib, CI, and R0 calibration

- Dependencies: CN-00.
- Earliest start: setup may occur in July; proof production not before 2026-08-01.
- Predicted areas: `lean-toolchain`, `lakefile.toml` or `lakefile.lean`, `lake-manifest.json`,
  `.github/workflows/ci.yml`, `CertifiedNumerics/Lanyon/*.lean`, `CertifiedNumerics/AxiomAudit.lean`,
  `Tests/R0*.lean`, repository hygiene files.
- Tests required: yes; protected Lean acceptance modules for both calibration results and audit
  failure fixtures where practical.
- Acceptance:
  1. Lean, Mathlib, and the Lanyon source SHA are exact pins; the dependency manifest is committed
     and the local `.lake` closure is hydrated before model spend.
  2. `lake build` is green locally and in CI; all declared acceptance modules elaborate separately.
  3. CI fails on `sorry`/`admit` or a project-defined axiom and runs the public-theorem axiom audit.
  4. Local definitions reproduce the frozen public physical-flux/wave and minmod components with
     source annotations.
  5. The flux-jump/fluctuation identity and minmod linearity-preservation calibration theorems are
     proved with no placeholders and recorded in the theorem inventory and event log.

### CN-02 — R1 nonempty cyclic grids and generic convex updates

- Dependencies: CN-01.
- Earliest start: 2026-08-01.
- Predicted areas: `CertifiedNumerics/Grid.lean`, `CertifiedNumerics/ConvexUpdate.lean`,
  `CertifiedNumerics/AxiomAudit.lean`, `Tests/R1*.lean`, `specs/R1-foundation.md`, inventory/logs.
- Tests required: yes; tiny positive cell counts, shifts/permutations, boundary weights, and
  non-vacuity examples.
- Acceptance:
  1. The grid type carries a strictly positive cell count; no theorem treats `ZMod 0` as a grid.
  2. Finitely supported shifted convex updates prove order preservation, maximum principle,
     positivity, sup-norm nonexpansiveness, and conservation under permutation shifts and unit sum.
  3. Conservation has no irrelevant CFL hypothesis.
  4. Every public theorem has a plain-English restatement, concrete instantiation, audit record,
     inventory entry, and axiom report.

### CN-03 — R2 signed upwind and the Lanyon/Rusanov bridge

- Dependencies: CN-02.
- Earliest start: 2026-08-01.
- Predicted areas: `CertifiedNumerics/Upwind.lean`, `CertifiedNumerics/AxiomAudit.lean`,
  `Tests/R2*.lean`, `specs/R2-upwind.md`, inventory/logs.
- Tests required: yes; both velocity signs, `a = 0`, CFL endpoints, constant/one-cell states, and
  exact small-grid CFL-violation counterexamples.
- Acceptance:
  1. Under `0 <= |a| Δt/Δx <= 1`, the update realizes the R1 convex interface and proves
     monotonicity, maximum principle, positivity, sup-norm stability, and conservation.
  2. The Rusanov flux equals signed upwind for both sign branches and at `a = 0`.
  3. The published wave-decomposition bridge retains its `a != 0` precondition without infecting
     the stability theorem; zero velocity is proved as the identity update.
  4. Exact counterexamples demonstrate failure outside the stated CFL interval without claiming
     more necessity or sharpness than they establish.

### CN-04 — R3 diffusion and combined advection-diffusion

- Dependencies: CN-03.
- Earliest start: 2026-08-01.
- Predicted areas: `CertifiedNumerics/AdvectionDiffusion.lean`,
  `CertifiedNumerics/AxiomAudit.lean`, `Tests/R3*.lean`, `specs/R3-advection-diffusion.md`,
  inventory/logs.
- Tests required: yes; diffusion-only, both advection signs, `D = 0`, `a = 0`, combined CFL
  endpoints, positivity and mass examples.
- Acceptance:
  1. Centered diffusion realizes the convex interface under `μ >= 0` and `2 μ <= 1`.
  2. Signed upwind plus centered diffusion realizes it under `μ >= 0` and `|ν| + 2 μ <= 1`, with
     the velocity-sign split explicit.
  3. Both schemes inherit the R1 order, maximum, positivity, sup-norm, and conservation results.
  4. D1 documentation and the first telemetry snapshot are complete without presenting the
     classical mathematics as novel.

### CN-05 — R4 state-dependent Harten TVD certificate interface

- Dependencies: CN-04.
- Earliest start: 2026-08-12, or earlier only if CN-04 is complete.
- Predicted areas: `CertifiedNumerics/Grid.lean`, `CertifiedNumerics/Harten.lean`,
  `CertifiedNumerics/AxiomAudit.lean`, `Tests/R4*.lean`, `specs/R4-harten.md`, inventory/logs.
- Tests required: yes; nonconstant coefficient witnesses, tiny periodic grids, constant states,
  coefficient endpoints, and a negative-control interface that cannot satisfy the bound.
- Acceptance:
  1. Periodic total variation is defined with audited indexing and finite-sum shift lemmas.
  2. Coefficients depend on the input state and interface; no index-only core interface remains.
  3. A realization equality plus pointwise `C >= 0`, `D >= 0`, and `C + D <= 1` proves
     `TV(update u) <= TV(u)`.
  4. At least the upwind and combined advection-diffusion instantiations exercise the interface
     without redesign, and every interface amendment is logged.

### CN-06 — R5 minmod-limited TVD instantiation

- Dependencies: CN-05.
- Earliest start: after the exact scheme in CN-00 is frozen; target window 2026-08-14 onward.
- Predicted areas: `CertifiedNumerics/Minmod.lean`, `CertifiedNumerics/Harten.lean`,
  `CertifiedNumerics/AxiomAudit.lean`, `Tests/R5*.lean`, `specs/R5-minmod.md`, inventory/logs.
- Tests required: yes; linear data, extrema, zero slopes/differences, both signs of velocity,
  constant states, CFL endpoints, and exact/numerical probes beyond the sufficient bound.
- Acceptance:
  1. Reusable minmod sign, extremum, and slope-bound lemmas avoid unsafe division by a difference.
  2. State-dependent incremental coefficients realize the frozen fully discrete update.
  3. Their nonnegativity and sum bound are proved under a derived sufficient CFL restriction; no
     provisional `1/2` bound or sharpness claim survives without proof.
  4. The Harten metatheorem yields the advertised TVD certificate with no placeholders or
     project-defined axioms.
  5. If the August 25 timebox is exceeded, the PR remains explicitly open/blocked and the release
     follows the research plan's R4-only descope wording.

### CN-07 — Release audits, reproductions, case study, and real-vs-float boundary

- Dependencies: CN-06, or CN-05 under the documented R5 descope.
- Predicted areas: `experiments/`, `docs/INSTRUMENTED-CASE-STUDY.md`, `docs/REAL-VS-FLOAT.md`,
  theorem inventory, source map, event log, figures, `README.md`, release metadata.
- Tests required: yes for experiment invariants and audit scripts; no new theorem behavior unless
  an audit finding demands it.
- Acceptance:
  1. Sine, flat-top, pulse, CFL-violation, diffusion-only, and combined scenarios report TV,
     extrema, mass error, and max-norm error where an exact solution exists.
  2. Every public theorem has semantic, boundary/non-vacuity, source, placeholder, and axiom audit
     evidence consistent with its claim.
  3. The case study reports all reviewed statements, no-defect outcomes, amendments, defect classes,
     before/after-proof catches, effort split, interface changes, instrumentation overhead, and
     limitations with denominators.
  4. The write-up uses “engineering artifact with an instrumented production protocol,” makes no
     unsupported novelty/general-reliability claim, and distinguishes real arithmetic from C/IEEE-754.
  5. D2/D4 are release-ready by the August 31 gate, with any R5 or R6 descope stated plainly.

### CN-08 — R6 SSP-RK2 transfer (optional before release)

- Dependencies: CN-06.
- Predicted areas: `CertifiedNumerics/SSP.lean`, `CertifiedNumerics/AxiomAudit.lean`,
  `Tests/R6*.lean`, `specs/R6-ssp.md`, inventory/logs.
- Tests required: yes; both stages, invariant endpoints, conservation, TVD, and a stage-restriction
  negative control.
- Acceptance:
  1. SSP-RK2 is stated as two forward-Euler evaluations plus a convex combination.
  2. Invariant intervals/positivity, order, conservation, sup norm, and TVD transfer generically.
  3. The unchanged CFL claim explicitly assumes both forward-Euler stages satisfy the same
     restriction.
  4. The item is deferred rather than allowed to threaten the R5/August release gate.

### CN-09 — R7 direct quantitative convergence bound (September stretch)

- Dependencies: CN-03 and the completed core release decision.
- Earliest start: 2026-09-01.
- Predicted areas: `CertifiedNumerics/Convergence.lean`, `CertifiedNumerics/AxiomAudit.lean`,
  `Tests/R7*.lean`, `specs/R7-convergence.md`, inventory/logs.
- Tests required: yes; exact periodic translations, sampling consistency, derivative-bound examples,
  time-horizon endpoints, and mesh-refinement numerics.
- Acceptance:
  1. The exact solution/sampling/grid/time-horizon relations and derivative hypotheses are explicit.
  2. A one-step consistency estimate and R2 nonexpansiveness yield a finite-horizon max-norm bound
     of order `Δx + Δt` with an explicit constant.
  3. No general Lax-equivalence or mesh-limit theorem is claimed unless separately proved.
