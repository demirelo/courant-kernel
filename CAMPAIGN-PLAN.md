# Courant Kernel implementation campaign

## Status and authority

This is an execution-order and PR-queue document. `RESEARCH-PLAN-v1.1.md` remains authoritative
for mathematical meaning, claim boundaries, effort controls, and descope decisions.

CN-00 is complete at `d21917d`; the research-plan alignment is complete at
`73a5ebcec079da376d6acc5d837d52ea32d026c0`. The exact Lean/Mathlib pins, package
bootstrap, committed Lake manifest, hydrated controller dependency closure, source map,
R1/R2/R5 statement-ready specifications, frozen two-log protocol, empty base-generation
logs, and CI are complete and are reused by the campaign. These are engineering
scaffolding, not theorem certificates, and establish none of the planned stability claims.

The Operator has explicitly removed calendar dates as execution gates. Historical CN-00 dates and
commit facts remain provenance only. CN-01 is merged at
`e23ba813f9117be4d7fbb669c29666506b21fd8d`; CN-02 is merged at
`131da0fd8e90841cfea930a57ac3915adfef90fa` with all six R1 statement-review gates closed. CN-03
is merged at `5fc7b972cb049e6bc16ce4c1756ef20f843a770c` with all six R2 controlled gates and release-order
Lean checks complete. CN-04 is merged at `c8d356ba719e2f018082daf4134fd13952f4b671` with all six R3
controlled gates and post-merge CI complete. CN-05 is merged at
`6b762744c809dbf7f8599a3270c98989982a8954` with all six R4 controlled gates, release-order Lean
checks, PR CI, and post-merge CI complete. CN-06 is merged at
`2f73059a17e24e2f35e5c890b1fcb85f86f260bb`. Its approved R5 v1
bundle has thirty-seven theorem targets; every target and the proof-bearing certificate is complete,
the protected/public axiom audits are green, and fresh semantic and boundary audits approved the
unchanged proof snapshot. The first independent review found only a README/CI acceptance-list
parity defect, and the next found only the missing primary owner for the failed Luna proof batch.
Both metadata repairs are complete and the fresh retry approved all thirty-seven statements, closing
all six controlled gates. The release-order build and all thirty acceptance modules pass; the
fresh release-only retry approved the exact repaired snapshot. PR CI and post-merge `main` CI passed.
CN-07 is merged at `18c27419b2a05401480d4a68bb1288cc24c85a02`; its full-history PR retry and
post-merge `main` CI passed. Every later item starts from its dependency and audit conditions.

## Campaign policy

- Base branch: `main`.
- One item below becomes exactly one PR.
- Core release scope is CN-00 through CN-07. CN-08 is optional before the first release. CN-09 is a
  post-core stretch item and is not part of the current core campaign.
- Calendar dates do not gate work. The completed CN-00 bootstrap is reused; statement sign-off,
  dependency order, and controlled audits gate theorem and proof work.
- Every theorem statement follows the signed-off statement/audit protocol before proof search.
- Every code PR must pass `lake build`, elaborate all Lean acceptance modules, contain no
  `sorry`/`admit`, introduce no project-defined axioms, and pass the public-theorem axiom audit.
- The active Best-of-2 Builders are GPT-5.6 Luna xhigh and GLM 5.2, with GLM 5.2 dispatched
  through Venice's private lane. Grok/OpenRouter is excluded by the 2026-07-19 operator
  revision; configured Kimi K3 is inactive at width 2 and cannot substitute for either Builder.
- The strict pair governs candidate comparison and Builder credit. If both configured Builders
  produce no candidate, the controller may complete an Operator-authorized fallback without
  substitution or Best-of-2 credit; every failed dispatch and fallback checkpoint remains logged.
- Every final review uses a fresh GPT-5.6 Sol xhigh pass without substitution, including
  documentation, process, release-only, implementation, and code-changing-repair reviews.
  When a review supplies theorem-statement evidence, it is recorded separately per immutable
  statement under the controlled `independent-review` gate; there is no `final-review` value
  in the CN-00-v9 schema.
- External commitments retain priority, but the previously recorded August planning dates are
  nonbinding historical targets. Dependency readiness and evidence gates control execution.
- Public framing is “an engineering artifact with an instrumented production protocol.” The
  mathematics is classical; the complete updates are reconstructed project schemes assembled
  from published components. The empirical output is a small descriptive instrumented case
  study, not a statistically powered or generally applicable reliability evaluation. No exact
  generated-solver, verified-C, or IEEE-754 correspondence is claimed.

## Dependency graph

```text
CN-00 completed: source/protocol/toolchain/CI freeze
  -> CN-01 R0 calibration and release hygiene
      -> CN-02 R1 cyclic grids and separated convex-update contracts
          -> CN-03 R2 signed upwind
              -> CN-04 R3 advection-diffusion
                  -> CN-05 R4 Harten TVD interface
                      -> CN-06 R5 minmod instantiation
                          -> CN-07 audits, experiments, and release write-up
                          -> CN-08 SSP-RK2 transfer (optional, parallel with CN-07)
              -> CN-09 quantitative convergence (post-core stretch; also requires the
                 completed core-release decision)
```

## Statement-signoff queue

This queue records dependency-ordered intent. Entries that have not reached sign-off contain no
Lean syntax, theorem signature, quantifier-complete proposition, definition, or proof. Proof search
begins only after the applicable statement version is signed off and adversarially audited; no
calendar date substitutes for those gates.

The controlled CN-00-v9 gates used below are `operator-sign-off`,
`adversarial-statement-audit`, `independent-review`, `axiom-audit`, `semantic-audit`, and
`counterexample-boundary-audit`. Source-conformance is required evidence within the
appropriate review record, not a separate `audit_gate`. An implementation-level Sol review
is not automatically a statement-review row: any statement-level evidence is recorded per
immutable statement version under `independent-review`.

| Queue ID | Target rung | Plain-English intent | Authoritative frozen spec section | Dependencies | Required audit gates/evidence | Start condition | Status |
|---|---|---|---|---|---|---|---|
| SQ-R0-01 | R0 | Re-prove the flux-jump/fluctuation identity from local, source-annotated component definitions. | `RESEARCH-PLAN-v1.1.md` §4, R0 item 5; `specs/SOURCE-MAP.md` §Component matrix, “Left/right fluctuations” and “Flux-conservative component property” | Completed CN-00 freeze | All six controlled gates; source-map and source-conformance evidence | Exact v1 statement signed off and adversarially audited | complete; merged in CN-01 |
| SQ-R0-02 | R0 | Re-prove minmod linearity preservation from the local minmod definition. | `RESEARCH-PLAN-v1.1.md` §4, R0 item 5; `specs/SOURCE-MAP.md` §Component matrix, “Minmod DSL” and “Minmod linearity preservation” | Completed CN-00 freeze | All six controlled gates; source-map and source-conformance evidence | Exact v1 statement signed off and adversarially audited | complete; merged in CN-01 |
| SQ-R1-01 | R1 | Establish only the broad state-dependent row-stochastic same-state consequences: pointwise convex hull/range, global range/maximum/minimum, and positivity. | `specs/R1-foundation.md` §Generic convex-update interface and §Sign-off obligations for later formalization | CN-01 complete | All six controlled gates; non-vacuity and state-dependent negative-control evidence | CN-01 complete and exact statement signed off | complete; all six gates closed in CN-02 |
| SQ-R1-02 | R1 | Establish the separate fixed/global-weight cyclic-permutation consequences: order preservation, translation equivariance, two-state sup-norm nonexpansiveness, and periodic mass conservation. | `specs/R1-foundation.md` §Fixed/global-weight shifted-convex specialization and §Sign-off obligations for later formalization | CN-01 complete; SQ-R1-01 domain/shift layer available | All six controlled gates; fixed-weight instantiation, boundary evidence, and confirmation that conservation carries no irrelevant CFL hypothesis | R1 domain/shift layer available and exact statement signed off | complete; all six gates closed in CN-02 |
| SQ-R1-03 | R1 | Specify and validate the broader state-dependent two-state contract: monotonicity plus translation equivariance, or a direct nonexpansiveness contract; row-stochastic weights alone are insufficient. | `specs/R1-foundation.md` §Two-state \(L^\infty\) nonexpansiveness and §Separate operator-level contracts | CN-01 complete; SQ-R1-01 interface available | All six controlled gates; counterexample showing the broad interface alone is insufficient | R1 interface available and exact statement signed off | complete; all six gates closed in CN-02 |
| SQ-R1-04 | R1 | Specify and validate the broader state-dependent conservation contract: direct mass preservation or a sufficient column-stochastic/bistochastic condition; row-stochasticity alone is insufficient. | `specs/R1-foundation.md` §Conservation and §Separate operator-level contracts | CN-01 complete; SQ-R1-01 interface available | All six controlled gates; mass-balance and negative-control evidence | R1 interface available and exact statement signed off | complete; all six gates closed in CN-02 |
| SQ-R2-01 | R2 | Instantiate the fixed/global-weight specialization for signed upwind and obtain the planned stability and conservation properties for both velocity signs, including the zero-velocity identity case. | `specs/R2-upwind.md` §Signed first-order upwind and §Certified property boundary | CN-02/R1 complete | All six controlled gates; both-sign, CFL-endpoint, zero-velocity, and small-grid counterexample evidence | CN-02 complete and exact statement signed off | complete; merged in CN-03 with all six gates closed |
| SQ-R2-02 | R2 | Establish the all-velocity Rusanov/signed-upwind algebraic bridge while keeping the published wave-decomposition nonzero-velocity precondition out of the stability result. | `specs/R2-upwind.md` §All-\(a\) Rusanov identity and §Certified property boundary; `specs/SOURCE-MAP.md` corresponding component rows | CN-02/R1 complete | All six controlled gates; source-conformance matrix and direct zero-velocity evidence | CN-02 complete and exact statement signed off | complete; merged in CN-03 with all six gates closed |
| SQ-R5-01 | R5 | Audit and realize the already-frozen canonical project scheme, preserving the boundary that minmod and reconstruction are published components while interface composition, signed-upwind flux, spatial operator, and forward-Euler update are reconstructed project choices. | `specs/R5-minmod.md` §Grid and minmod slope, §Interface states, numerical flux, and update, and §Sign-off and stability boundary; `specs/SOURCE-MAP.md` “Complete project-selected reconstructed minmod scheme” | CN-05/R4 complete | All six controlled gates; source-conformance, both-sign, zero-slope, extremum, and zero-velocity evidence | R4 complete and exact statement signed off | complete; all six controlled gates closed after the independent metadata-repair retry |
| SQ-R5-02 | R5 | Establish the reusable minmod lemmas needed by the realization: sign agreement, zero at extrema, slope bounded by each same-sign neighboring difference, and safe treatment of zero differences. | `RESEARCH-PLAN-v1.1.md` §4, R5 reusable-lemma list; `specs/R5-minmod.md` §Grid and minmod slope and §Sign-off and stability boundary | CN-05/R4 complete; SQ-R5-01 approved | All six controlled gates; same-sign, extremum, zero-difference, and neighboring-slope-bound evidence | R4 complete, SQ-R5-01 approved, and exact statement signed off | complete; all six controlled gates closed after the independent metadata-repair retry |
| SQ-R5-03 | R5 | Construct state-dependent incremental coefficients for that canonical update, derive a sufficient CFL condition, discharge the Harten obligations, and retain the explicit open-obligation descope if the timebox is missed. | `RESEARCH-PLAN-v1.1.md` §4, R4 and R5; `specs/R5-minmod.md` §Sign-off and stability boundary | CN-05/R4 complete; SQ-R5-01 and SQ-R5-02 approved | All six controlled gates; realization, coefficient-bound, CFL-boundary, and axiom-audit evidence | R4 complete, prerequisite R5 statements approved, and exact statement signed off | complete; `3 * lambda <= 2` certificate and exact four-cell boundary family proved, with all six controlled gates closed |

## PR items

### CN-00 — Freeze sources, schemes, and production protocol (complete)

- Dependencies: none.
- Completed: `d21917d` on 2026-07-19; the aligned research plan is merged at `73a5ebc`.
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

### CN-01 — R0 calibration and release-hygiene foundations

- Dependencies: CN-00 complete.
- Start condition: CN-00 complete and both exact v1 R0 statements signed off.
- Predicted areas: `CertifiedNumerics/Lanyon/*.lean`, `CertifiedNumerics/AxiomAudit.lean`,
  `Tests/R0*.lean`, theorem inventory, audit records, and logs.
- Scope: re-prove the two public Lanyon component-level calibration results from local,
  source-annotated definitions; initialize the theorem inventory and audit infrastructure;
  and perform protocol-compliant statement reviews.
- Tests required: yes; protected acceptance modules for both calibration results and audit
  failure fixtures where practical.
- Acceptance:
  1. The completed Lean/Mathlib pins, Lake closure, source map, and CI are reused exactly;
     CN-01 does not recreate or relabel them as new work.
  2. The **flux-jump/fluctuation identity** and **minmod linearity preservation** results
     are proved without placeholders and tied to `specs/SOURCE-MAP.md`.
  3. The theorem inventory, audit records, and event log identify the source, local
     definition, statement version, and required sign-off gates.
  4. Every theorem and proof-production activity follows the dependency and controlled-gate order.

### CN-02 — R1 nonempty cyclic grids and separated convex-update contracts

- Status: release candidate complete; all six controlled statement-review gates closed and the
  release-order Lean/axiom gate green.
- Dependencies: CN-01 complete.
- Start condition: CN-01 complete.
- Predicted areas: `CertifiedNumerics/Grid.lean`, `CertifiedNumerics/ConvexUpdate.lean`,
  `CertifiedNumerics/AxiomAudit.lean`, `Tests/R1*.lean`, `specs/R1-foundation.md`, inventory/logs.
- Tests required: yes; positive cell counts, tiny cyclic grids, shifts/permutations, boundary
  weights, non-vacuity examples, and state-dependent negative controls.
- Acceptance:
  1. The grid has a strictly positive cell count, a finite nonempty shift index, explicit cyclic
     shifts, real-valued states, and state/output-cell-dependent nonnegative weights summing to
     one for every input state and output cell.
  2. The broad state-dependent interface proves only same-state pointwise convex-hull/range,
     same-state global range/maximum/minimum, and positivity consequences.
  3. A separate fixed/global-weight specialization explicitly assumes state- and output-cell-
     independent nonnegative weights summing to one and permutation shifts, then proves order
     preservation, translation equivariance, two-state sup-norm nonexpansiveness, and periodic
     mass conservation.
  4. The broad interface does not inherit those two-state or global conclusions. Any broader
     state-dependent operator must state monotonicity plus translation equivariance or direct
     two-state nonexpansiveness, and must state direct mass preservation or a sufficient
     column-stochastic/bistochastic contract for conservation.
  5. Periodic mass conservation carries no CFL hypothesis when the proof does not require one.
  6. Each public result has a plain-language statement, concrete non-vacuity instantiation,
     adversarial and boundary audit, source/provenance record, theorem-inventory entry, and
     axiom report.

### CN-03 — R2 signed upwind and the Lanyon/Rusanov bridge

- Dependencies: CN-02.
- Start condition: CN-02 complete.
- Release status: complete and merged at `5fc7b972cb049e6bc16ce4c1756ef20f843a770c`; all six
  controlled gates and release-order Lean checks are complete.
- Predicted areas: `CertifiedNumerics/Upwind.lean`, `CertifiedNumerics/AxiomAudit.lean`,
  `Tests/R2*.lean`, `specs/R2-upwind.md`, inventory/logs.
- Tests required: yes; both velocity signs, `a = 0`, CFL endpoints, constant/one-cell states, and
  exact small-grid CFL-violation counterexamples.
- Acceptance:
  1. Under `0 <= |a| Δt/Δx <= 1`, each signed-upwind branch explicitly instantiates the R1
     fixed/global-weight shifted-convex specialization: its weights are state-independent and
     output-cell-independent, nonnegative, sum to one, and its shifts are cyclic permutations.
     It therefore proves monotonicity, maximum principle, positivity, sup-norm stability, and
     conservation through that fixed/global contract; the broad state-dependent row-stochastic
     interface alone is insufficient.
  2. The Rusanov flux equals signed upwind for both sign branches and at `a = 0`.
  3. The published wave-decomposition bridge retains its `a != 0` precondition without infecting
     the stability theorem; zero velocity is proved as the identity update.
  4. Exact counterexamples demonstrate failure outside the stated CFL interval without claiming
     more necessity or sharpness than they establish.

### CN-04 — R3 diffusion and combined advection-diffusion

- Dependencies: CN-03.
- Start condition: CN-03 complete.
- Release status: merged at `c8d356ba719e2f018082daf4134fd13952f4b671`; all six controlled
  gates, PR CI, and post-merge `main` CI are complete.
- Predicted areas: `CertifiedNumerics/AdvectionDiffusion.lean`,
  `CertifiedNumerics/AxiomAudit.lean`, `Tests/R3*.lean`, `specs/R3-advection-diffusion.md`,
  inventory/logs.
- Tests required: yes; diffusion-only, both advection signs, `D = 0`, `a = 0`, combined CFL
  endpoints, positivity and mass examples.
- Acceptance:
  1. Centered diffusion realizes the R1 fixed/global-weight shifted-convex specialization under
     `μ >= 0` and `2 μ <= 1`.
  2. Signed upwind plus centered diffusion realizes the same fixed/global-weight specialization
     under `μ >= 0` and `|ν| + 2 μ <= 1`, with the velocity-sign split explicit.
  3. Their maximum/minimum and positivity conclusions agree with the broad R1 same-state range
     consequences. Order preservation, translation equivariance, two-state sup-norm
     nonexpansiveness, and conservation come only from the explicit fixed/global-weight contract,
     not from the broad state-dependent row-stochastic interface alone.
  4. D1 documentation and the first telemetry snapshot are complete without presenting the
     classical mathematics as novel.

### CN-05 — R4 state-dependent Harten TVD certificate interface

- Dependencies: CN-04.
- Start condition: CN-04 complete.
- Release status: complete and merged at `6b762744c809dbf7f8599a3270c98989982a8954`; exact R4 v1
  bundle SHA-256 `bf0097afecdb14c31da247b96be155a62621668a98988d5b83de85fd46979b58`
  is Operator-approved and adversarially audited; the protected oracle passed fresh cross-review
  after one constructor-lock repair; all thirty-one signed targets are proved without placeholders,
  and the protected/public axiom audit is green. All six controlled statement-review gates are
  complete after the independent metadata-repair retry; the warning-fatal build, PR CI, post-merge
  `main` CI, and all twenty-four acceptance modules pass.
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
- Start condition: CN-05/R4 complete.
- Status: complete and merged at `2f73059a17e24e2f35e5c890b1fcb85f86f260bb` from merged
  CN-05 base `6b762744c809dbf7f8599a3270c98989982a8954`.
  The approved v1 bundle has seventeen definition commitments and thirty-seven theorem targets;
  every target and the proof-bearing certificate is proved without placeholders. The frozen
  signature/behavior oracle and protected/public axiom audits are green. Fresh semantic and
  counterexample/boundary audits approved the proof snapshot. The first independent review found
  only the now-repaired README/CI module-list mismatch, and the next found only the now-repaired
  Luna proof-batch ownership routing. The fresh retry approved all thirty-seven statements, closing
  all six controlled gates. The release-order build and all thirty acceptance modules pass. The
  fresh release-only retry approved the exact repaired snapshot. PR CI and post-merge `main` CI
  passed, and CN-06 is merged at `2f73059a17e24e2f35e5c890b1fcb85f86f260bb`.
- Predicted areas: `CertifiedNumerics/Minmod.lean`, `CertifiedNumerics/Harten.lean`,
  `CertifiedNumerics/AxiomAudit.lean`, `Tests/R5*.lean`, `specs/R5-minmod.md`, inventory/logs.
- Tests required: yes; linear data, extrema, zero slopes/differences, both signs of velocity,
  constant states, CFL endpoints, and exact/numerical probes beyond the sufficient bound.
- Acceptance:
  1. Reusable minmod sign, extremum, and slope-bound lemmas avoid unsafe division by a difference.
  2. State-dependent incremental coefficients realize the frozen reconstructed project update;
     published component reuse and project-selected flux/update choices remain separately labeled.
  3. Their nonnegativity and sum bound are proved under a derived sufficient CFL restriction; no
     provisional `1/2` bound or sharpness claim survives without proof.
  4. The Harten metatheorem yields the advertised TVD certificate with no placeholders or
     project-defined axioms.
  5. CN-06 records only whether the R5 certificate and its theorem-level evidence are complete;
     a timebox miss leaves this item incomplete/blocked. CN-07 exclusively owns the resulting
     release/descope decision and public fallback wording.

### CN-07 — Release audits, reproductions, case study, and real-vs-float boundary

- Dependencies: CN-06, or CN-05 under the documented R5 descope.
- Status: active from merged CN-06 base `2f73059a17e24e2f35e5c890b1fcb85f86f260bb`.
  The frozen scope is `specs/CN07-RELEASE-SCOPE-v1.md`; no Lean declaration or protected oracle
  change is planned. R5 completed, so the R4 fallback branch is not used. Eleven deterministic
  scenarios and the strict telemetry analyzer are green. The Luna Builder audit closed two schema
  defects and one reporting-precision mismatch; Venice GLM remained unavailable, so no Builder or
  Best-of-2 credit is claimed. The first independent release review found incomplete correction,
  amendment, and batch-rule enforcement, an underspecified rung domain, and stale CN-06 status text.
  The next fresh review found missing byte-exact CSV/final-newline enforcement, an over-restricted
  process-role domain, an unamended-defect history gap, and missing minmod closed-form references.
  The third fresh review found only the two stale `n/a` case-study cells after those references were
  added; they now report exact zero. The fourth fresh review approved all technical gates but found
  eight historical release audits/reviews misclassified in the generic process bucket. Their active
  tips are now append-only corrections under the dedicated `release` gate, and three focused tests
  prevent recurrence or wider stable-identity drift. The 8,568-job warning-fatal build, all thirty
  Lean modules, and all twenty-eight Python gates pass. A fifth fresh Sol xhigh review approved exact
  commit `ed3e3d2e31598d446ab300ca7efb847dc842384c` with zero Standards and Spec findings. The first
  PR CI run passed Lean but exposed host-`libm`-dependent
  binary64 mass-residual serialization. The tolerance-zero canonicalization repair passes locally on
  macOS and Linux Python. A sixth fresh Sol xhigh review approved exact repair commit
  `310c3a99f3aa781d34c398c3943803603ef23c2d` with zero findings; merge is authorized only after
  the PR CI retry is green, followed by post-merge `main` verification. The second PR run proved the
  reproduction repair but exposed that the telemetry validator's verified Git-abbreviation expansion
  cannot run in a depth-one checkout. CI now requests full history, which exactly reproduces the local
  pass. A seventh fresh Sol xhigh review approved exact CI repair commit
  `8a06f1b83e8cc87bef04193d661226e9954246ac` with zero findings; merge remains conditional on a
  green full-history PR retry and post-merge `main` verification.
- Predicted areas: `experiments/`, `docs/INSTRUMENTED-CASE-STUDY.md`, `docs/REAL-VS-FLOAT.md`,
  theorem inventory, source map, event log, figures, `README.md`, release metadata.
- Tests required: yes for experiment invariants and audit scripts; no new theorem behavior unless
  an audit finding demands it.
- Acceptance:
  1. Sine, flat-top, pulse, CFL-violation, diffusion-only, and combined scenarios report TV,
     extrema, mass error, and max-norm error where an exact solution exists.
  2. The release audit aggregates references to the theorem-level evidence produced and owned by
     CN-01 through CN-06, then verifies inventory, log, source-map, placeholder, and axiom-report
     completeness without regenerating or re-owning those artifacts.
  3. The case study reports all reviewed statements, no-defect outcomes, amendments, defect classes,
     before/after-proof catches, effort split, interface changes, instrumentation overhead, and
     limitations with denominators.
  4. The write-up uses “engineering artifact with an instrumented production protocol,” makes no
     unsupported novelty/general-reliability claim, and distinguishes real arithmetic from C/IEEE-754.
  5. If CN-06/R5 completes, D2 and then D4 are release-ready after the final release gate; R6 may
     still be deferred. If R5 is descoped, publish only the documented R4-based fallback with
     the minmod obligation explicitly open: D2 and D4 remain incomplete and are not labeled
     release-ready.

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
  4. The item is deferred rather than allowed to threaten the R5 release gate.

### CN-09 — R7 direct quantitative convergence bound (post-core stretch)

- Dependencies: CN-03 and the completed core release decision.
- Start condition: CN-03 and the completed core-release decision.
- Predicted areas: `CertifiedNumerics/Convergence.lean`, `CertifiedNumerics/AxiomAudit.lean`,
  `Tests/R7*.lean`, `specs/R7-convergence.md`, inventory/logs.
- Tests required: yes; exact periodic translations, sampling consistency, derivative-bound examples,
  time-horizon endpoints, and mesh-refinement numerics.
- Acceptance:
  1. The exact solution/sampling/grid/time-horizon relations and derivative hypotheses are explicit.
  2. A one-step consistency estimate and R2 nonexpansiveness yield a finite-horizon max-norm bound
     of order `Δx + Δt` with an explicit constant.
  3. No general Lax-equivalence or mesh-limit theorem is claimed unless separately proved.
