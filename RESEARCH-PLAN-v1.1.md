# Certified Numerics: Machine-Checked Numerical-Analysis Certificates for Generated FV Schemes

**R&D plan — v1.1 amended 2026-07-19**

**Operator:** Ömer Demirel — intent, mathematical scope, statement approval, publication

**Production:** LLM proof engineers — Lean formalization, proof search, experiments, documentation

**Project type:** Engineering artifact with an instrumented AI-assisted formalization protocol; not a claim of new numerical analysis

---

## 1. Objective, thesis, and claim boundary

### Objective

Produce machine-checked Lean 4 certificates for global numerical-analysis properties of traceable one-dimensional finite-volume schemes assembled from the public flux, wave, and minmod-reconstruction components in `lanyonai/AdvectionDiffusion`:

- conservation;
- monotonicity and discrete maximum principles;
- positivity preservation;
- total-variation diminution (TVD);
- SSP transfer from forward Euler to SSP-RK2; and
- as a stretch goal, a quantitative first-order convergence bound for smooth linear advection.

The reusable result is not a collection of isolated proofs. It is a small certificate interface: a generator supplies a scheme-specific realization proof and coefficient bounds; generic metatheorems return the desired stability properties.

### Thesis

Lanyon's public certificates predominantly establish local structural and algebraic facts about generated PDE components: flux identities, wave decompositions, consistency relations, and reconstruction properties. Those are useful construction checks, but they do not by themselves establish global properties of a time-stepped grid function under a CFL condition.

This project engineers that missing analysis layer. The mathematics is classical, and R1–R5 are not presented as novel numerical analysis or unusually difficult mechanization. The primary output is a zero-placeholder engineering artifact: reusable metatheorems, explicit hypotheses, traceable scheme instantiations, and adversarial semantic audits suitable for a generation pipeline.

The only two modest research questions are:

1. whether the generator-facing certificate interface survives several materially different scheme instantiations without redesign; and
2. where AI-assisted formalization produces measured intent-to-statement failures, using a pre-specified production protocol.

The second question is an instrumented case study, not a statistically powered LLM study or a general reliability evaluation.

### Claim boundary

The public Lanyon files currently expose fluxes, wave decompositions, reconstruction functions, and generated C components, but not a complete published grid-update/time-integration driver against which a line-by-line solver-equivalence theorem can be stated. Therefore:

- Until the full update rule is sourced, the project will say **"a mathematical scheme reconstructed from Lanyon's published components"**, not **"Lanyon's exact generated solver."**
- Every local scheme definition will be tied to an upstream commit SHA and a source-to-definition mapping.
- Verified C correspondence and IEEE-754 behavior remain out of scope for v1.
- If Lanyon supplies or publishes the missing update and time-integration definition, an exact conformance theorem becomes a separate, explicitly scoped rung.

### Current status

The CN-00 source map, prior-art log, R1/R2/R5 statement-ready specifications, frozen production protocol, empty primary and companion logs, pinned Lean/Mathlib bootstrap, and CI were completed by 2026-07-19 and are included in the merged CN-00 freeze at commit `d21917d`. This is the completed toolchain/source/spec freeze, not a certificate release. No theorem statement or proof production begins before 2026-08-01; the current bootstrap files are not certificates.

### Minimum publishable unit

The minimum publishable unit contains:

1. A Lean 4 repository with no `sorry`/`admit`, no project-defined axioms, and a passing public-theorem axiom audit.
2. The broad same-state convex-hull/range results and the separate fixed/global-weight shifted-convex certificates, followed by the signed upwind instantiation, combined advection-diffusion instantiation, Harten TVD metatheorem, and one minmod-limited instantiation.
3. A source-conformance matrix stating exactly which Lanyon components are reused, reconstructed, or still unavailable.
4. Semantic and non-vacuity audits for every public theorem.
5. A theorem inventory mapping each certificate to both its mathematical source and the corresponding gap in the public Lanyon artifact.
6. A complete production log covering every statement submitted for sign-off, including statements for which no defect was found.
7. A short case-study report of statement amendments, audit catches, effort distribution, and interface changes, with denominators and limitations stated explicitly.
8. A public technical write-up framed as an engineering artifact with an instrumented production protocol. An arXiv note is optional and follows only if external review supports a research-level claim.

---

## 2. Scope

### In scope

- One-dimensional linear advection
  \[
  u_t + a u_x = 0,
  \]
  with constant signed velocity \(a\).
- One-dimensional advection-diffusion
  \[
  u_t + a u_x = D u_{xx}, \qquad D \ge 0.
  \]
- Uniform periodic grids with a strictly positive number of cells.
- Real-number semantics.
- First-order signed upwind advection.
- Centered second-difference diffusion.
- The minmod reconstruction published by Lanyon, combined with one explicitly specified numerical flux and time update.
- Forward Euler and SSP-RK2.
- Lax-Friedrichs/Rusanov only as a precisely defined flux variant; terminology and the \(a=0\) case must be made explicit.

### Out of scope for v1

- Multi-dimensional schemes, except a genuinely free corollary.
- Nonuniform or adaptive meshes.
- Systems and nonlinear physical fluxes.
- Non-periodic boundary conditions.
- Implicit time stepping.
- Floating-point roundoff proofs.
- C-to-Lean correspondence.
- End-to-end equivalence to an unpublished simulation driver.
- A general formalization of the full Lax equivalence theorem.
- A statistically powered or broadly generalizable evaluation of AI-assisted formalization.
- Extending the mathematics merely to manufacture research novelty.

### Scope discipline

Any extension requires a new rung, a named deliverable, a dependency statement, and a timebox. No extension may delay the R5 publication gate described below.

---

## 3. Source and terminology discipline

CN-00 created and froze `specs/SOURCE-MAP.md`. Before formal proof work, maintain it with one row per relevant component:

| Item | Upstream source + SHA | Local mathematical definition | Correspondence status | Open issue |
|---|---|---|---|---|
| Physical flux | Lanyon Lean/C | exact transcription | mapped | none |
| Wave decomposition | Lanyon Lean/C | exact transcription or derived flux | mapped with precondition | behavior at \(a=0\) |
| Minmod reconstruction | Lanyon Lean/C | exact transcription | mapped | none |
| Interface flux | public source or explicit project choice | specified locally | reconstructed | confirm Lanyon default |
| Forward-Euler update | public source or explicit project choice | specified locally | reconstructed | confirm sign/index convention |
| SSP-RK2 driver | explicit project choice | specified locally | project extension | not present in public component file |

Terminology rules:

- Distinguish **physical flux**, **numerical flux**, **reconstruction**, **spatial operator**, and **fully discrete step**.
- Distinguish classic Lax-Friedrichs from local Lax-Friedrichs/Rusanov.
- Distinguish second-order spatial reconstruction from a fully second-order space-time method.
- Use **sufficient CFL condition** unless sharpness is separately proved.
- Use **no project-defined axioms** rather than **zero axioms**, because standard Lean principles may appear in the axiom audit.

---

## 4. Mathematical content ladder

Each rung produces an informal spec, a Lean file, an audit record, and an inventory update. A rung is complete only when all four agree.

### R0 — Due diligence, calibration, and source freeze

The CN-00 source/protocol freeze is complete as of 2026-07-19. Items 1–4 below were completed in that freeze; the remaining calibration work begins only on 2026-08-01.

1. The Lanyon upstream commit used by the project is frozen.
2. The source-conformance matrix is complete.
3. A documented prior-art search across Lean, Rocq/Coq, Isabelle/HOL, HOL Light, PVS, arXiv, Mathlib, and relevant community forums was run. It includes empirical and methodological work on AI-assisted theorem proving, statement formalization, specification errors, and human review.
4. The production-telemetry schema and defect taxonomy were frozen before the first statement-only formalization pass.
5. Beginning 2026-08-01, re-prove two public Lanyon component-level results from local definitions:
   - a flux-jump/fluctuation identity; and
   - minmod linearity preservation.

R0 calibrates notation and workflow. It is not presented as new numerical analysis.

**Gate:** No public use of "first," "nobody has data," "exact Lanyon solver," or "end-to-end" unless supported by the relevant prior-art log and source map.


### R1 — Periodic-grid and convex-update foundation

Define grid functions over a nonempty finite cyclic index type. The formal interface must carry the assumption that the cell count is positive; `ZMod 0` is not a finite periodic grid.

For the broad interface, require a finite nonempty shift-index type \(K\), and require each \(\sigma_k\) to be a cyclic shift of the nonempty finite cyclic grid. First formalize the broad state-dependent, output-cell-dependent pointwise convex update
\[
U(u)_j=\sum_{k\in K}w_{j,k}(u)\,u_{\sigma_k(j)},
\]
where the weights are nonnegative and sum to one for every input state \(u\) and output cell \(j\). For this broad interface, derive only:

- the pointwise convex-hull/range fact for the values used at that output cell;
- the same-state discrete maximum/minimum (global range) principle; and
- positivity preservation from nonnegative input values.

These are same-state conclusions. This broad interface does **not** by itself derive two-state order preservation, translation equivariance, \(L^\infty\) nonexpansiveness, or conservation.

Then formalize the separate fixed/global-weight shifted-convex specialization
\[
U(u)_j=\sum_{k\in K}\alpha_k\,u_{\sigma_k(j)},
\]
which inherits the same finite nonempty shift-index type \(K\), with state- and output-cell-independent weights satisfying \(\alpha_k\ge0\) and \(\sum_k\alpha_k=1\), and requires each \(\sigma_k\) to be a cyclic permutation shift. From these hypotheses derive:

- order preservation;
- translation equivariance;
- two-state \(L^\infty\) nonexpansiveness; and
- periodic mass conservation.

The fixed/global-weight conclusions are a separate specialization, not an automatic consequence of the broad state-dependent interface. Broader state-dependent Harten/minmod schemes require separate operator contracts—either monotonicity together with translation equivariance or direct two-state \(L^\infty\) nonexpansiveness—and direct mass preservation or sufficient column-stochastic/bistochastic coefficient contracts; they do not inherit the fixed specialization automatically. The conservation theorem must not carry a CFL hypothesis if it does not need one.

**Architectural purpose:** R2 and R3 should mostly be coefficient-instantiation proofs against the fixed/global-weight specialization, while R4 and R5 use their explicitly state-dependent operator/coefficient contracts rather than inheriting R1's fixed conclusions.


### R2 — Signed upwind advection

Specify the update for both signs of \(a\), including \(a=0\). Let
\[
\nu = |a|\,\frac{\Delta t}{\Delta x}.
\]

Under \(0 \le \nu \le 1\), prove:

- the convex-combination identity;
- monotonicity;
- the discrete maximum principle;
- positivity preservation;
- sup-norm stability; and
- conservation.

Add exact small-grid counterexamples showing failure of monotonicity, the maximum principle, or positivity when \(\nu<0\) or \(\nu>1\). Numerical growth plots may illustrate the result but do not replace the formal counterexamples.

For the linear scalar physical flux, resolve the Lanyon bridge explicitly rather than leaving a design disjunction. The local Lax-Friedrichs/Rusanov flux is
\[
F_{\mathrm{Rus}}(u_L,u_R)
=\frac12 a(u_L+u_R)-\frac12|a|(u_R-u_L).
\]
After splitting on the sign of \(a\), this is an elementary algebraic identity with the signed upwind flux: \(a u_L\) for \(a\ge0\) and \(a u_R\) for \(a\le0\). This identity is the deliberately cheap bridge from Lanyon's component-level algebra into the global analysis layer.

Keep two claims separate:

- the Rusanov-flux identity is valid for all \(a\), including \(a=0\); and
- Lanyon's published wave decomposition, as written with division by \(|a|\), carries an \(a\ne0\) precondition.

Prove the bridge from the published decomposition for \(a\ne0\), then handle \(a=0\) directly at the numerical-flux and update level. Do not propagate the \(|a|\ne0\) restriction into the mathematical stability theorem: the zero-velocity scheme is the identity.

### R3 — Diffusion and combined advection-diffusion

Let
\[
\mu = D\frac{\Delta t}{\Delta x^2}, \qquad \nu = a\frac{\Delta t}{\Delta x}.
\]

For centered diffusion, prove the convex-combination form and its consequences under
\[
\mu\ge0, \qquad 2\mu\le1.
\]

For signed upwind advection plus centered diffusion, prove the same properties under
\[
\mu\ge0, \qquad |\nu|+2\mu\le1.
\]

This rung is part of the minimum deliverable, not a stretch goal. Without it, the project title and the target advection-diffusion use case would outrun the proved results.

### R4 — Harten TVD metatheorem

Define periodic total variation by
\[
TV(u)=\sum_j |u_{j+1}-u_j|.
\]

Formalize the incremental update
\[
u'_j=u_j+C_{j+1/2}(u)\,\Delta_{j+1/2}
       -D_{j-1/2}(u)\,\Delta_{j-1/2},
\qquad
\Delta_{j+1/2}=u_{j+1}-u_j.
\]

The coefficient witnesses must be allowed to depend on the input grid \(u\). Fixed functions of the index alone are insufficient for nonlinear limited schemes.

Prove that if, for every input grid and interface,
\[
C\ge0, \qquad D\ge0, \qquad C+D\le1,
\]
then
\[
TV(u')\le TV(u).
\]

The generator-facing certificate consists of:

1. state-dependent coefficient witnesses;
2. a realization equality connecting those witnesses to the concrete update; and
3. proofs of the three coefficient inequalities.

This is the core reusable metatheorem.

### R5 — Minmod-limited instantiation

The exact fully discrete R5 scheme is already frozen by CN-00 in `specs/R5-minmod.md`. August work must audit and use that canonical scheme, including its:

- reconstruction convention;
- left/right interface states;
- signed-upwind numerical flux;
- spatial operator;
- forward-Euler update;
- sign convention for \(a\); and
- \(a=0\) behavior.

Do not schedule another scheme freeze or scheme selection, and do not retain the provisional guess \(\nu\le1/2\). Construct the state-dependent incremental coefficients for the canonical update, derive a sufficient CFL bound from it, and test whether that bound is sharp.

The proof should proceed through reusable minmod lemmas rather than one monolithic branch explosion:

- sign agreement and zero-at-extrema;
- slope bounded by each same-sign neighboring difference;
- safe treatment of zero differences;
- construction of the state-dependent incremental coefficients;
- realization of the concrete update; and
- coefficient nonnegativity and sum bound under the derived CFL condition.

**Publication gate:** R5, together with R0–R4, is the credibility artifact. If R5 fails its timebox, publish R4 and the completed first-order/advection-diffusion instantiations with an explicit open minmod obligation; do not describe the limited default scheme as certified.

### R6 — SSP-RK2 transfer

State SSP-RK2 explicitly as two forward-Euler evaluations and a convex combination. Prove generic transfer results for:

- invariant intervals and positivity;
- order preservation;
- conservation;
- sup-norm bounds; and
- TVD, using convexity of total variation.

The CFL bound is unchanged only when both forward-Euler stages satisfy the same step restriction. State that condition rather than treating transfer as definitional.

R6 is low-risk but may follow the R5 publication gate if necessary.

### R7 — Quantitative convergence for smooth advection (stretch)

Avoid formalizing the full Lax equivalence theorem in v1. Prove a direct global max-norm error estimate for the signed upwind scheme.

Specify:

- a periodic exact solution or exact translation representation;
- the sampling operator from the continuum solution to the grid;
- positive \(\Delta x\) and \(\Delta t\);
- a fixed final-time horizon;
- the relation between cell count, domain length, and \(\Delta x\); and
- explicit bounds on the required second derivatives.

First prove a one-step consistency bound. Then combine it with the R2 nonexpansiveness result to obtain a finite-horizon estimate of the form
\[
\|e^n\|_\infty \le C(T)(\Delta x+\Delta t).
\]

Only after this estimate is green should a genuine mesh-refinement limit be considered.

### R8 — Real arithmetic, floating point, and code correspondence (survey only)

Write a short, precise boundary document covering:

- what the real-number proofs certify;
- what they do not certify about IEEE-754 execution;
- prior mechanized numerical-analysis and C-verification work, including Boldo et al.;
- interval/roundoff approaches that could close the gap; and
- why verified C correspondence is a separate research project.

---

## 5. Formalization architecture

### Layers

1. **Finite cyclic grid layer:** indexing, shifts, finite sums, sup norm, and total variation.
2. **Generic property layer:** broad row-stochastic same-state range facts, the fixed/global-weight shifted-convex contracts, incremental form, Harten TVD, and SSP transfer.
3. **Concrete scheme layer:** signed upwind, centered diffusion, combined advection-diffusion, Lax-Friedrichs/Rusanov variant, and minmod-limited update.
4. **Conformance layer:** upstream source map, frozen definitions, and scheme-realization statements.
5. **Audit layer:** theorem inventory, semantic restatements, counterexamples, and axiom reports.
6. **Instrumentation layer:** versioned statement records, audit outcomes, defect classifications, effort measures, and interface-change history.

### Repository layout

```text
certified-numerics/
  specs/
    SOURCE-MAP.md
    PRIOR-ART.md
    PRODUCTION-PROTOCOL.md
    R1-foundation.md
    R2-upwind.md
    R3-advection-diffusion.md
    R4-harten.md
    R5-minmod.md
    R6-ssp.md
    R7-convergence.md
  CertifiedNumerics/
    Grid.lean
    ConvexUpdate.lean
    Upwind.lean
    AdvectionDiffusion.lean
    Harten.lean
    Minmod.lean
    SSP.lean
    Convergence.lean
    AxiomAudit.lean
  experiments/
  logs/
    formalization-events.csv
    process-events.csv
  docs/
    INSTRUMENTED-CASE-STUDY.md
    REAL-VS-FLOAT.md
  README.md
```

The layout is a target architecture, not permission to implement all files before their rung starts.

### Toolchain and trust policy

- Pin Lean, Mathlib, and the Lanyon upstream SHA.
- Upgrade only between completed rungs.
- Treat `lake build` as necessary but not sufficient.
- Make warnings about unsolved placeholders fatal in CI.
- Reject `sorry`, `admit`, and project-defined axioms.
- Maintain a dedicated axiom-audit file for every public theorem or public theorem bundle.
- Enable strict declaration hygiene, including explicit variables and minimal imports where practical.
- Record the exact toolchain in every release.

---

## 6. Human–LLM production and instrumentation protocol

The operator owns theorem meaning, scope, and publication claims. LLMs produce most Lean proof code and may propose statement changes, but no model may silently weaken or replace an approved statement. The protocol is both a process control and an object of measurement.

### Per-rung workflow

1. **Informal specification**
   - exact mathematical statement;
   - definitions and sign/index conventions;
   - proof route and key lemmas;
   - primary references;
   - source-conformance status;
   - semantic audit plan; and
   - counterexample or boundary-test plan.
2. **Statement-only formalization**
   - definitions and theorem signatures;
   - plain-English restatement generated from the signatures;
   - operator sign-off before proof search.
3. **Adversarial statement audit**
   - check unused or irrelevant assumptions;
   - attempt trivialization;
   - instantiate tiny grids and boundary values;
   - check quantifier order and dependence on the input state;
   - compare the formal English restatement with the spec.
4. **Proof implementation**
   - decompose by mathematical purpose, not an arbitrary tactic-line limit;
   - keep public lemmas small and named;
   - keep the branch-specific minmod algebra behind reusable interface lemmas.
5. **Independent review**
   - a separate session or model reviews the theorem statement, proof dependencies, source mapping, and claimed interpretation;
   - model separation is an aid, not evidence of correctness by itself.
6. **Audit and release update**
   - build;
   - axiom audit;
   - semantic audit;
   - counterexample/boundary audit;
   - inventory and source-map update.
7. **Timebox decision**
   - complete, narrow, defer, or publish with an explicit open obligation.

### Instrumentation protocol

`specs/PRODUCTION-PROTOCOL.md` is the canonical frozen protocol; this plan does not define a second CSV schema or a looser substitute. It binds two schemas with distinct observation units:

- **CN-00-v9 primary** in `logs/formalization-events.csv`: one row per review of one immutable theorem-statement version at one controlled audit gate. Every primary row is a `statement-review` with only `outcome=defect` or `outcome=no-defect`, including clean gates.
- **CN-00-process-v3 companion** in `logs/process-events.csv`: one row per non-review process observation. Build, release, inventory/source-map, timebox, setup, dependency-hydration, schema, instrumentation, and other non-review observations belong only here.

Each proof-search batch attaches to exactly one owner review/checkpoint in the primary log. Proof-search-only rows are forbidden. Process observations are excluded from statement-review denominators, primary proof-search totals, and primary review-effort totals.

The frozen protocol's identity and correction rules are binding: defects use stable ASCII delimiter-safe IDs, with per-ID class, origin, and severity mappings; amendments create immutable statement versions; and corrections form linear append-only chains that preserve stable identities. A later incompatible primary or companion schema rotates to its own versioned log file. Protocol versions are reported separately and are never silently pooled. The exact field rules, frozen defect labels, denominator formulas, missing-measurement rules, and validation requirements remain in `specs/PRODUCTION-PROTOCOL.md`.

### Reporting rules

Report the protocol-defined primary denominators, including all reviewed statement versions, no-defect outcomes, amendments, per-ID defect classifications and severities, detection timing, effort coverage, and interface changes. Report companion process observations separately by process kind, gate, outcome, status, and coverage; never include them in statement-review denominators or primary effort totals.

Treat the output as a small, descriptive instrumented case study. State the sample size, selection process, model/toolchain versions, missing measurements, instrumentation overhead, and lack of statistical power. The write-up may generate hypotheses for a later study; it must not generalize beyond the observed workflow.

### Production principle

"The operator never writes tactic proofs" is a workflow preference, not a research claim or release gate. Minimal human glue edits are allowed if they preserve the signed-off statement and accelerate delivery. Proof provenance may be logged separately.

Instrumentation must remain lightweight and contemporaneous. Use the two frozen schemas at existing controlled gates; do not build a dashboard or retrospective annotation project before the August release.


---

## 7. Validation and anti-vacuity

Kernel checking establishes that the formal conclusion follows from the formal assumptions. It does not establish that the statement matches the intended scheme or that every assumption is necessary.

### A. Semantic audit

For every public theorem:

- restate it in plain English;
- identify every quantified object and its dependency;
- show at least one nontrivial concrete instantiation;
- verify that the conclusion mentions the intended update operator;
- verify that the source map supports any claim of correspondence; and
- flag unused assumptions or conclusions that follow by construction alone.

### B. Boundary and hypothesis audit

- Provide counterexamples for hypotheses claimed to be necessary or for CFL bounds claimed to be sharp.
- For merely sufficient metatheorem hypotheses, do not claim individual necessity unless proved.
- Prefer exact formal small-grid counterexamples.
- Use numerical counterexamples as illustrations or discovery tools, not as proofs of theorem-level necessity.
- Test degenerate cases explicitly: \(a=0\), \(D=0\), constant states, one-cell grids where allowed, zero slopes, extrema, and CFL endpoints.

### C. Replication and visualization suite

Implement independent real-arithmetic experiments for:

- sine advection at 32 and 64 cells;
- flat-top advection;
- a nonnegative pulse;
- CFL violation cases;
- diffusion-only evolution; and
- combined advection-diffusion.

Plot:

- total variation by time step;
- minimum and maximum by time step;
- mass error by time step; and
- max-norm error where an exact smooth solution is available.

Until the full Lanyon simulation driver is available, call these **independent reproductions of the published test scenarios**, not bitwise or algorithmically exact replications.

### D. Instrumentation integrity

- Log all theorem statements entering review, not only failures or publication-facing results.
- Record audit passes with no finding so defect rates have a denominator.
- Record events at the time they occur; retrospective reconstruction must be labeled.
- Preserve the original statement and every approved amendment.
- Separate defects in the informal mathematical spec from defects introduced during formal statement generation.
- Do not count ordinary tactic failures as intent-to-statement defects.
- Report instrumentation overhead so the protocol's apparent benefit is not detached from its cost.

---

## 8. Deliverables and positioning

| Deliverable | Contents | Gate |
|---|---|---|
| D0 | CN-00 source map, prior-art log, R1/R2/R5 specs, frozen two-log protocol, empty logs, pinned bootstrap, and CI | completed 2026-07-19 (d21917d) |
| D1 | R1 same-state range facts + fixed/global-weight convex certificates + signed upwind + advection-diffusion + first telemetry snapshot | R3 |
| D2 | Harten metatheorem + minmod instantiation + audits + figures + complete v1 production log | R5 |
| D3 | SSP-RK2 transfer | R6, optional before first publication |
| D4 | Engineering write-up, instrumented case study, and theorem inventory | after D2 |
| D5 | Approved low-commitment advisor signal before D1; later outreach on mechanization, interface design, and measured workflow—not new numerics | before D1 / after D2 |
| D6 | Real-vs-float/code-correspondence survey | with D4 or later |
| D7 | Quantitative convergence note | R7, stretch |

### Public positioning before an exact conformance theorem

> This is an engineering artifact and instrumented case study in AI-assisted formalization, not a claim of new numerical analysis.

> Lanyon publishes machine-checked construction properties for generated PDE components. This project supplies global stability, positivity, conservation, and TVD certificates for explicit 1D finite-volume schemes reconstructed from those public components, using metatheorem interfaces that a generator could instantiate.

The instrumentation studies the observed intent-to-formal-statement workflow: what defects arise, which review gates catch them, what they cost, and whether the certificate interface survives multiple instantiations. It does not establish general LLM reliability.

### Stronger positioning allowed only after conformance is established

> These certificates apply to the exact published fully discrete update at upstream commit `<SHA>`.

Avoid "the certificates generated solvers are missing" as a headline until the scope is qualified. Prefer "the numerical-analysis layer beyond component consistency."

For numerics advisors, pitch only mechanization, generator–certificate interface design, and measurement of specification failure modes. Never pitch R1–R5 as novel mathematics.

---

## 9. Timeline and timeboxes

**Hard operator constraint:** the Zero raise through July has priority, and income work through August must not be displaced.

The July no-proof boundary is hard; August targets are soft except for the August 31 publication gate, and September remains a stretch phase.
The July no-proof boundary, August 8 soft target, August 12 D1 window, and August 31 publication gate coexist with and do not outrank that constraint.

### Phase 0 — CN-00 freeze, completed 2026-07-19

The source map, prior-art log, R1/R2/R5 specifications, frozen production protocol, empty primary and companion logs, pinned Lean/Mathlib bootstrap, and CI were completed and merged on 2026-07-19 at `d21917d`. No theorem statement or proof production occurred in this phase.

### Phase 1 — Foundation and first-order schemes, August 1–12

Phase 1 starts from the completed toolchain/source/spec freeze. Repository setup and already-completed CN-00 work are not on the August critical path.

- August 1–8 target:
  - begin R0 calibration and R1 statement work only on August 1;
  - R1 broad same-state convex-hull/range facts and the fixed/global-weight shifted-convex specialization;
  - R2 signed upwind; and
  - begin R3 diffusion and combined advection-diffusion.
- August 9–12 completion window:
  - finish R3;
  - complete the D1 release candidate; and
  - send the approved low-commitment advisor signal.

**Timebox:** August 8 is a soft target for the foundation, not a release promise. D1 landing by August 12 remains the completion window and is not treated as a slip. If the broad convex abstraction consumes disproportionate time, retain its same-state range facts and land the concrete R2/R3 results under their explicit fixed/global-weight contracts first. The controlling external date is the August 31 publication gate.


### Phase 2 — TVD centerpiece, August 12–25

- R4 Harten metatheorem.
- Audit and use the CN-00-frozen canonical R5 fully discrete minmod scheme in `specs/R5-minmod.md`.
- Construct its state-dependent incremental coefficients and prove the realization and coefficient obligations.
- Derive a sufficient CFL bound from the canonical update, test its sharpness, and complete the formal boundary cases and numerical figures.

**Timebox:** approximately two weeks part-time. Reserve the first two days for the canonical-scheme audit and coefficient design; do not spend the entire phase on blind branch splitting. If R3 lands before August 12, R4 may begin early without changing any milestone commitment.

### Phase 2b — Release, August 25–31

- R6 SSP-RK2 if it lands without threatening release.
- Final theorem inventory, source map, audit records, and write-up.
- External review and D2–D5 publication.

### Phase 3 — September, conditional

- R7 direct convergence bound.
- R8 real-vs-float and code-correspondence survey.
- Any exact Lanyon update conformance work, only if the missing source becomes available.

---

## 10. Kill and descope rules

- **Full Lanyon update unavailable after two focused hours:** proceed with a clearly labeled reconstructed scheme; remove all "exact solver" language.
- **Prior art weakens novelty:** reposition around generator-facing certificate interfaces and the concrete Lanyon-component instantiation; never defend a priority claim for its own sake.
- **`ZMod`/finite-sum friction exceeds one working day:** switch to a nonempty `Fin`-based cyclic representation with explicit shift permutations.
- **R1 abstraction threatens the August 12 D1 window:** land concrete R2/R3 proofs under their fixed/global-weight contracts first; retain only the broad same-state range facts and add no order, translation, two-state sup-norm, or conservation conclusion without its separate contract.
- **Harten coefficient interface is wrong for nonlinear schemes:** stop and repair the state dependence before proving downstream lemmas.
- **Minmod CFL derivation remains unsettled after two days:** pause Lean work and settle the mathematics on paper and with exact arithmetic.
- **Minmod proof exceeds August 25:** publish R4 plus the completed first-order and advection-diffusion instantiations; mark R5 open and do not claim the default limited scheme is certified.
- **R6 threatens the August release:** defer it; R5 is the publication gate.
- **R7 requires broad new analysis infrastructure:** keep it as a separate September project rather than destabilizing v1.
- **Instrumentation becomes a second project:** retain only the two frozen gate-level logs and required fields; defer dashboards, statistical claims, and retrospective annotation.
- **The sample is too small for a research claim:** publish it as a transparent case study or omit the empirical claim while retaining the protocol as engineering documentation.

---

## 11. Risk register

| Risk | Likelihood | Mitigation |
|---|---:|---|
| Public artifacts do not determine the exact fully discrete Lanyon solver | High | Source map, commit freeze, reconstructed-scheme wording, separate conformance rung |
| Wrong choice of minmod flux/update or CFL constant | Medium–High | Audit and use the CN-00-frozen canonical scheme in `specs/R5-minmod.md` before theorem statements; derive rather than guess |
| Fixed/global-weight convex specialization is insufficient for nonlinear limited schemes | High if uncorrected | Keep broad range facts separate; use state-dependent Harten coefficients and explicit operator/mass contracts |
| Misformalized or vacuous statements | Medium | Human sign-off, semantic audit, concrete instantiations, independent review |
| Periodic indexing and finite-sum reindexing friction | Medium | Positive cell-count invariant; shift-permutation lemmas; `Fin` fallback |
| Minmod branch explosion | Medium–High | Reusable slope lemmas, safe zero-difference handling, coefficient-first proof design |
| Overclaiming novelty | Medium | Maintain the completed multi-prover prior-art log; qualify all priority language |
| Post-hoc or selection-biased protocol evidence | Medium | Maintain the frozen schema/taxonomy; log all reviewed statements and no-defect outcomes |
| Instrumentation overhead threatens delivery | Low–Medium | Record at existing gates; fixed fields only; report overhead; no dashboard |
| Small sample is overgeneralized | High communication risk | Use "instrumented case study"; publish denominators and limitations |
| Real-number certificate mistaken for executable-code verification | High communication risk | Dedicated claim boundary and R8 survey |
| Competing commitments during the campaign | High | the Zero raise through July has priority, and income work through August must not be displaced; preserve the July no-proof boundary and its half-day cap, treat August 8 as a soft target, keep August 12 as a D1 window, keep August 31 as the publication gate, and isolate September as stretch work |

---

## 12. Reference set

Primary references to pin in the specs:

- A. Harten, *High Resolution Schemes for Hyperbolic Conservation Laws*, JCP 49 (1983).
- M. G. Crandall and A. Majda, *Monotone Difference Approximations for Scalar Conservation Laws*, Mathematics of Computation 34 (1980).
- R. J. LeVeque, *Finite Volume Methods for Hyperbolic Problems*, especially chapters 4, 6, and 8.
- S. Gottlieb, C.-W. Shu, and E. Tadmor, *Strong Stability-Preserving High-Order Time Discretization Methods*, SIAM Review 43 (2001).
- S. Boldo et al., mechanized proofs of the one-dimensional acoustic wave-equation scheme and C program.
- The frozen `lanyonai/AdvectionDiffusion` repository commit and accompanying Lanyon research note.
- Prior empirical and methodological work on AI-assisted theorem proving, autoformalization, specification errors, and human review, recorded in `specs/PRIOR-ART.md`.

The Crandall–Majda material should be described carefully: conservative monotone schemes yield contraction results under appropriate hypotheses, and TVD can be obtained through translation/shift arguments. Do not publish an informal implication chain without stating those conditions.

---

## 13. Next actions

1. Hold the July no-proof boundary through 2026-07-31.
2. Prepare the August statement-signoff queue from the frozen R1/R2/R5 specifications.
3. Begin R0 calibration and R1 work only on 2026-08-01; no theorem statement or proof production begins before that date.
4. Record every gate under the CN-00-v9 primary and CN-00-process-v3 companion schemas, keeping non-review process observations out of statement denominators.
5. Send only the already-approved low-commitment advisor signal before D1.
