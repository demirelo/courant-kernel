# Courant Kernel

Courant Kernel is a Lean 4 engineering artifact for machine-checked certificates about reconstructed one-dimensional finite-volume schemes, with an instrumented production protocol for theorem-statement review. The mathematics is classical; the project records explicit interfaces, source boundaries, statement audits, and Lean certificates rather than presenting the numerical analysis as new.

The name joins the Courant number at the heart of the stability conditions with Lean's small trusted
kernel. The project was originally published as **Certified Numerics**. Its established Lean package,
namespace, source tree, and frozen telemetry schema IDs remain `CertifiedNumerics` and
`certified-numerics-*` for API and evidence compatibility; see
[`docs/PROJECT-IDENTITY.md`](docs/PROJECT-IDENTITY.md).

## Package

- **Lean package/API name:** `CertifiedNumerics` (retained for v1 compatibility)
- **Lean:** v4.31.0 (see `lean-toolchain`)
- **Mathlib:** v4.31.0 (see `lakefile.toml`)
- **Library root:** `CertifiedNumerics.lean` → prelude, R0 Lanyon calibration, R1 grid/convex-update
  certificates, R2 signed-upwind certificates, R3 diffusion and combined advection--diffusion
  certificates, R4 state-dependent Harten TVD certificates, R5 minmod TVD certification, and
  public axiom audit

## CN-00 scope

CN-00 freezes:

1. **Sources** — pinned toolchain, mathlib revision, and source map (`specs/SOURCE-MAP.md`)
2. **Schemes** — R1 foundation, R2 upwind, R5 minmod (`specs/R1-foundation.md`, `specs/R2-upwind.md`, `specs/R5-minmod.md`)
3. **Prior art** — recorded baselines and non-goals (`specs/PRIOR-ART.md`)
4. **Production protocol** — primary review schema, companion process schema, acceptance gates, and logging (`specs/PRODUCTION-PROTOCOL.md`, `logs/formalization-events.csv`, `logs/process-events.csv`)

No scheme proofs or executable numerics are required at CN-00 beyond the bootstrap library and tests.

## Build

- `lake build`
- `lake env lean Tests/Bootstrap.lean`
- `lake env lean Tests/R0Flux.lean`
- `lake env lean Tests/R0Minmod.lean`
- `lake env lean Tests/R0AxiomAudit.lean`
- `lake env lean Tests/R1Grid.lean`
- `lake env lean Tests/R1Convex.lean`
- `lake env lean Tests/R1OperatorContracts.lean`
- `lake env lean Tests/R1AxiomAudit.lean`
- `lake env lean Tests/R2Upwind.lean`
- `lake env lean Tests/R2Stability.lean`
- `lake env lean Tests/R2FluxBridge.lean`
- `lake env lean Tests/R2Counterexamples.lean`
- `lake env lean Tests/R2AxiomAudit.lean`
- `lake env lean Tests/R3Signatures.lean`
- `lake env lean Tests/R3Diffusion.lean`
- `lake env lean Tests/R3Combined.lean`
- `lake env lean Tests/R3Stability.lean`
- `lake env lean Tests/R3Counterexamples.lean`
- `lake env lean Tests/R3AxiomAudit.lean`
- `lake env lean Tests/R4Signatures.lean`
- `lake env lean Tests/R4Core.lean`
- `lake env lean Tests/R4Instantiations.lean`
- `lake env lean Tests/R4StateDependent.lean`
- `lake env lean Tests/R4AxiomAudit.lean`
- `lake env lean Tests/R5Signatures.lean`
- `lake env lean Tests/R5Scheme.lean`
- `lake env lean Tests/R5Limiter.lean`
- `lake env lean Tests/R5Certificate.lean`
- `lake env lean Tests/R5Boundary.lean`
- `lake env lean Tests/R5AxiomAudit.lean`

The release reproductions and telemetry report require only Python 3's standard library:

- `python3 experiments/reproduce.py --check`
- `python3 experiments/analyze_telemetry.py --check`
- `python3 -m unittest -v experiments/test_reproductions.py`

## Status and execution order

CN-00 completed the source, scheme, toolchain, CI, and production-protocol freeze on 2026-07-19.
CN-01 added the two signed R0 component-level calibration proofs, executable acceptance modules, a
machine-failing axiom audit, inventory, and per-statement audit records. These R0 results do not
establish any later stability, conservation, or TVD certificate.

CN-02 implements the signed R1 periodic-grid foundation. The broad state-dependent interface proves
only same-state range and positivity properties; fixed global weights separately obtain order,
translation, sup-norm, and mass contracts. Explicit operator and induced-column-stochastic
contracts cover broader two-state and conservation claims, and a two-cell switching stencil is the
formal negative control against accidental interface widening.

CN-03 implements the Operator-approved R2 v2 statement bundle locally. Both velocity signs realize
the fixed R1 stencil contract under the sufficient CFL condition; zero velocity and zero time are
identity cases, and periodic mass conservation needs only the physical step domain. The scalar
Rusanov identity holds for every real velocity, while the bridge to Lanyon's divided-by-`|a|` wave
family retains `a != 0`. Exact two-cell witnesses test one above-one Courant value and a separate
negative-Courant coefficient extension without asserting general CFL sharpness. All six controlled
statement-review gates and the release-order Lean checks are complete in merged `main`.

CN-04 implements the Operator-approved R3 v1 bundle. Centered diffusion and both signed combined
branches realize the R1 fixed-stencil interface under the sufficient conditions `2μ ≤ 1` and
`|ν| + 2μ ≤ 1`. Order, global range, positivity, and two-state sup-norm results use that fixed
interface. Periodic mass conservation deliberately needs only the physical step domain, not an
upper CFL bound. Exact zero-parameter reductions and two named high-number controls are included;
they do not assert CFL necessity or sharpness. The artifact remains exact-real and reconstructed,
with no generated-solver, C, floating-point, TVD, convergence, or novelty claim. All six controlled
statement-review gates, the protected/public all-28 axiom audits, and the release-order Lean checks
are complete in merged `main` at `c8d356ba719e2f018082daf4134fd13952f4b671`.

CN-05 implements the Operator-approved R4 v1 bundle. Its coefficient witnesses depend on the full
input state and interface index. Universal realization plus pointwise `C ≥ 0`, `D ≥ 0`, and
`C + D ≤ 1` yields the classical exact-real Harten TVD certificate. The same interface certifies
the existing signed-upwind and combined advection--diffusion updates, including both velocity
signs and `a = 0`, and a genuinely state-dependent switching operator. An exact two-cell
anti-diffusive control grows total variation from `2` to `6` and rules out every certificate for
that operator. All thirty-one signed targets are proved without placeholders; the protected
behavioral/signature oracle and public axiom audit are green. Fresh semantic and boundary reviews
and the independent metadata-repair retry are complete, closing all six controlled statement-review
gates. The release-order warning-fatal build and all 24 acceptance modules pass; the final
release-only retry approved the exact staged snapshot. PR CI and the post-merge `main` CI passed,
and CN-05 is merged at `6b762744c809dbf7f8599a3270c98989982a8954`.

CN-06 implements the exact Operator-approved R5 v1 declaration bundle. All thirty-seven theorem
targets and the proof-bearing certificate are complete without placeholders. The state-dependent
Harten witness proves TVD under `3 * |a| * dt / dx <= 2`, and the exact four-cell family proves
equality at `|a| * dt / dx = 2/3` and growth above it for this frozen forward-Euler scheme. The
protected oracle and public axiom audit are green, and fresh semantic and boundary audits approved
the unchanged proof snapshot. Independent reviews found only the now-repaired README/CI
module-list mismatch and Luna proof-batch telemetry routing; the fresh retry approved all
thirty-seven statements, closing all six controlled gates. The release-order warning-fatal build
and all 30 acceptance modules pass. The fresh release-only retry approved the exact repaired
snapshot, completing the CN-06 release candidate. No Builder or
Best-of-2 credit is claimed because Venice GLM was unavailable and Luna returned an incomplete
candidate. PR CI and post-merge `main` CI passed, and CN-06 is merged at
`2f73059a17e24e2f35e5c890b1fcb85f86f260bb`.

CN-07 packages the release evidence without changing the proved Lean layer. Its frozen scenario
matrix separates exact-rational controls from illustrative binary64 sine runs, validates the
campaign telemetry before computing denominators, and documents the real-vs-float boundary. Eleven
scenarios and twenty-eight freshness/mutation tests pass. A GPT-5.6 Luna Builder audit closed strict-schema,
row-width, and reporting-precision findings; Venice GLM was unavailable, so no Builder or Best-of-2
credit is claimed. The first independent release review found incomplete frozen correction,
amendment, and batch-rule enforcement, an underspecified rung domain, and stale CN-06 campaign text;
those findings are repaired. A second fresh review found four further contract gaps in byte-exact
CSV validation, the process-role domain, unamended-defect history, and minmod closed-form references;
those are repaired with focused negative checks. A third fresh review found only stale `n/a` cells
for the two newly referenced minmod max errors in the case-study table; both now report exact zero.
The fourth fresh review approved every numerical, Lean, provenance, freshness, and hygiene gate but
found eight historical release audits/reviews in the generic process bucket. The append-only repair
reclassifies those active tips under the dedicated `release` gate, records the bounded protocol
exception, and prevents future release audits from using `other-non-review`.
A fifth fresh Sol xhigh review approved exact commit
`ed3e3d2e31598d446ab300ca7efb847dc842384c` with zero Standards and Spec findings. The first PR CI
run then passed the Lean build and all 30 modules but exposed host-`libm`-dependent serialization of
binary64 mass residuals far inside the declared tolerance. The repair canonicalizes those residuals
to tolerance-zero and passes on both macOS and Linux Python. A sixth fresh Sol xhigh review approved
exact repair commit `310c3a99f3aa781d34c398c3943803603ef23c2d` with zero findings; merge is held
for a green PR CI retry and post-merge `main` verification. The second PR run proved the binary64
repair but exposed a separate shallow-checkout failure in the telemetry validator's verified Git-SHA
expansion. CI now requests full history. The seventh fresh Sol xhigh review approved exact CI repair commit
`8a06f1b83e8cc87bef04193d661226e9954246ac` with zero findings. The local aggregate audit,
8,568-job build, all 30 Lean modules, and all twenty-eight Python gates are green. The full-history
PR retry and post-merge `main` CI passed, and CN-07 is merged at
`18c27419b2a05401480d4a68bb1288cc24c85a02`.

The Operator has removed calendar dates as execution gates. Historical dates remain provenance;
dependency completion, exact statement sign-off, adversarial statement audit, and the remaining
controlled gates determine when work advances. R1 through R5 remain the core mathematical target.

## Frozen specifications

- [Source map and claim boundary](specs/SOURCE-MAP.md)
- [Prior-art log](specs/PRIOR-ART.md)
- [Production protocol and CSV schemas](specs/PRODUCTION-PROTOCOL.md)
- [R0 calibration specification](specs/R0-calibration.md)
- [Theorem inventory](docs/THEOREM-INVENTORY.md)
- [R0 flux audit](audits/R0-FLUX-FLUCTUATION.md)
- [R0 minmod audit](audits/R0-MINMOD-LINEARITY.md)
- [Primary formalization review log](logs/formalization-events.csv)
- [Companion process telemetry log](logs/process-events.csv)
- [R1 periodic-grid foundation](specs/R1-foundation.md)
- [R1 signed declaration bundle](specs/R1-STATEMENTS-v1.txt)
- [R1 audit record](audits/R1-FOUNDATION.md)
- [R2 signed upwind](specs/R2-upwind.md)
- [R2 signed declaration bundle](specs/R2-STATEMENTS-v2.txt)
- [R2 audit record](audits/R2-UPWIND.md)
- [R3 diffusion and combined advection--diffusion](specs/R3-advection-diffusion.md)
- [R3 signed declaration bundle](specs/R3-STATEMENTS-v1.txt)
- [R3 audit record](audits/R3-ADVECTION-DIFFUSION.md)
- [R4 Harten TVD certificate interface](specs/R4-harten.md)
- [R4 signed declaration bundle](specs/R4-STATEMENTS-v1.txt)
- [R4 audit record](audits/R4-HARTEN.md)
- [R5 minmod scheme](specs/R5-minmod.md)
- [R5 signed declaration bundle](specs/R5-STATEMENTS-v1.txt)
- [R5 audit record](audits/R5-MINMOD.md)
- [CN-07 release scope](specs/CN07-RELEASE-SCOPE-v1.md)
- [Numerical reproductions](experiments/README.md)
- [Instrumented production case study](docs/INSTRUMENTED-CASE-STUDY.md)
- [Real arithmetic and floating-point boundary](docs/REAL-VS-FLOAT.md)
- [Aggregate release audit](audits/CN07-RELEASE.md)
- [Project identity and compatibility boundary](docs/PROJECT-IDENTITY.md)

The primary log has one row per review of one immutable theorem-statement version, including no-defect reviews, and only `defect` or `no-defect` outcomes. Proof-search attempt batches attach to exactly one designated review/checkpoint row. Non-review build, release, inventory, timebox, schema, and instrumentation telemetry belongs in the companion process log and is excluded from all statement-review denominators. Amendments create new versions; corrections append superseding rows.

## Scheme boundary

The frozen public Lanyon commit is [`3d19be11e101121d8187230977f5a5aeba0daefe`](https://github.com/lanyonai/AdvectionDiffusion/tree/3d19be11e101121d8187230977f5a5aeba0daefe).
It supplies concrete physical-flux, wave/fluctuation, diffusive-flux, and minmod-reconstruction components. The generated C files leave their `main` driver locations as `Insert simulation drivers here` and return. Courant Kernel therefore uses the phrase **mathematical scheme reconstructed from Lanyon's published components**. It does not claim Lanyon's exact generated solver or end-to-end equivalence.

The selected first-order numerical flux is signed upwind, including the direct \(a=0\) identity case. The all-\(a\) Rusanov formula and its identity with signed upwind are recorded separately from Lanyon's wave decomposition, whose published division by \(\lvert a\rvert\) retains an \(a\ne0\) boundary. The minmod fully discrete update is an explicit project choice: published left/right reconstruction, the stated interface states, signed-upwind flux, and forward-Euler conservative update. CN-00 freezes no minmod CFL constant or sharpness claim. Centered diffusion and the combined signed-upwind-plus-diffusion forward-Euler update are also project choices. SSP-RK2 is a later extension and is not published by the frozen repository.

## Arithmetic and implementation limits

All specifications use real-number mathematics. Correspondence between those definitions and generated C or IEEE-754 floating-point execution is unavailable and remains out of v1 scope. Hosted `/simulate` behavior is descriptive context only; it is not source equivalence to the public empty drivers. The prior-art log positions the instrumentation as a pre-specified replication/application in a finite-volume case study, with no unsupported priority or general reliability claim.
