# Certified Numerics

Certified Numerics is a Lean 4 formalization scaffold and engineering artifact for machine-checked certificates about reconstructed one-dimensional finite-volume schemes, with an instrumented production protocol for theorem-statement review. The mathematics is classical; the project records explicit interfaces, source boundaries, statement audits, and later Lean certificates rather than presenting the numerical analysis as new.

## Package

- **Name:** CertifiedNumerics
- **Lean:** v4.31.0 (see `lean-toolchain`)
- **Mathlib:** v4.31.0 (see `lakefile.toml`)
- **Library root:** `CertifiedNumerics.lean` → `CertifiedNumerics.Prelude`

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

## CN-00 status and schedule

As of 2026-07-19, the repository is at the pre-proof CN-00 source, scheme, and production-protocol freeze. This item adds documentation and the empty, schema-frozen event logs; it adds no Lean theorem statements or proofs. The current bootstrap Lean files are not evidence that the later certificates have been produced.

The July boundary is explicit: through 2026-07-31, work is limited to CN-00 and at most the non-proof setup portion of CN-01. Statement formalization and proof production begin no earlier than 2026-08-01. R1 through R5 are the August campaign target, subject to the research plan's gates and descope rules.

## Frozen specifications

- [Source map and claim boundary](specs/SOURCE-MAP.md)
- [Prior-art log](specs/PRIOR-ART.md)
- [Production protocol and CSV schemas](specs/PRODUCTION-PROTOCOL.md)
- [Primary formalization review log](logs/formalization-events.csv)
- [Companion process telemetry log](logs/process-events.csv)
- [R1 periodic-grid foundation](specs/R1-foundation.md)
- [R2 signed upwind](specs/R2-upwind.md)
- [R5 minmod scheme](specs/R5-minmod.md)

The primary log has one row per review of one immutable theorem-statement version, including no-defect reviews, and only `defect` or `no-defect` outcomes. Proof-search attempt batches attach to exactly one designated review/checkpoint row. Non-review build, release, inventory, timebox, schema, and instrumentation telemetry belongs in the companion process log and is excluded from all statement-review denominators. Amendments create new versions; corrections append superseding rows.

## Scheme boundary

The frozen public Lanyon commit is [`3d19be11e101121d8187230977f5a5aeba0daefe`](https://github.com/lanyonai/AdvectionDiffusion/tree/3d19be11e101121d8187230977f5a5aeba0daefe).
It supplies concrete physical-flux, wave/fluctuation, diffusive-flux, and minmod-reconstruction components. The generated C files leave their `main` driver locations as `Insert simulation drivers here` and return. Certified Numerics therefore uses the phrase **mathematical scheme reconstructed from Lanyon's published components**. It does not claim Lanyon's exact generated solver or end-to-end equivalence.

The selected first-order numerical flux is signed upwind, including the direct \(a=0\) identity case. The all-\(a\) Rusanov formula and its identity with signed upwind are recorded separately from Lanyon's wave decomposition, whose published division by \(\lvert a\rvert\) retains an \(a\ne0\) boundary. The minmod fully discrete update is an explicit project choice: published left/right reconstruction, the stated interface states, signed-upwind flux, and forward-Euler conservative update. CN-00 freezes no minmod CFL constant or sharpness claim. Centered diffusion and the combined signed-upwind-plus-diffusion forward-Euler update are also project choices. SSP-RK2 is a later extension and is not published by the frozen repository.

## Arithmetic and implementation limits

All specifications use real-number mathematics. Correspondence between those definitions and generated C or IEEE-754 floating-point execution is unavailable and remains out of v1 scope. Hosted `/simulate` behavior is descriptive context only; it is not source equivalence to the public empty drivers. The prior-art log positions the instrumentation as a pre-specified replication/application in a finite-volume case study, with no unsupported priority or general reliability claim.
