# Courant Kernel

Courant Kernel is a collection of mathematical proofs — checked line by line by a computer and
found airtight — about a simple, classic recipe from physics simulation: the **upwind scheme**,
one of the oldest building blocks for modelling something carried along by a flow (dye spreading
down a river, heat blown by wind).

The key idea is **machine-checked**. Ordinary software is trusted because it passes tests: it
behaves on the cases you tried. These certificates are different — a proof assistant (Lean 4)
verifies that each statement holds for *every* input, the way a theorem is true rather than the
way a test passes. Lean refuses the proof unless it is genuinely complete.

Concretely, it proves — with that rigor — that the upwind scheme and a few relatives:

- **stay stable** — the simulation won't blow up into garbage, provided the time-step obeys the
  usual CFL limit;
- **conserve mass** — the total amount of "stuff" is neither created nor destroyed;
- **don't invent wiggles** — no fake oscillations appear (the total-variation-diminishing property);
- **converge under grid refinement** — for smooth periodic data, the largest grid-point
  error tends to zero as the grid spacing tends to zero. The time steps must satisfy
  the CFL limit and the elapsed times must stay bounded. The proof covers both
  directions of flow and zero velocity.
- **bound the effect of rounding** — for positive velocity, an assumed relative rounding
  model gives a bound on the distance from the sampled advection solution. It includes
  the effects of initialization, rounding and discretization. It does not establish
  convergence at fixed precision or verify hardware arithmetic.

Every result is stated with an explicit **claim boundary**: it says exactly what it does and does
not guarantee (see below). The proofs use exact real arithmetic on finite periodic grids; the
conditional floating-point results are a first, deliberately narrow step across the gap toward real
machine arithmetic. This is a Lean 4 library — package and namespace `CourantKernel`.

## What is proved

| Layer | Main result |
|---|---|
| Convex updates | Range, positivity, monotonicity, sup-norm, and conservation contracts |
| Signed upwind | Stability and mass preservation when `∣ν∣ ≤ 1` (the usual CFL condition) |
| Advection–diffusion | Stability when `∣ν∣ + 2μ ≤ 1` |
| Harten interface | TVD from state-dependent incremental coefficients |
| Minmod scheme | TVD when `3 ∣a∣ Δt / Δx ≤ 2`, periodic mass preservation, and an exact boundary family |
| Exact upwind | For periodic C² data and exact initial samples, the sup error is at most `(M/2)(1−ν) ∣a∣ (n Δt) Δx`. This gives zero error at ν = 1. |
| Grid refinement | The actual sup error tends to zero for any sequence of admissible grids with Δx → 0 and bounded elapsed times. |
| Modeled rounding | For `a > 0`, add the initial sup error and `((1+γ₂(u))ⁿ−1) ‖v₀‖∞` to the exact bound. This assumes relative rounding, `2u < 1` and exact weights. |

The Courant number is `ν = ∣a∣ Δt / Δx` for either flow direction. The diffusion
number is `μ = D Δt / Δx²`. The curvature bound M satisfies `∣u₀″∣ ≤ M`.

The library also includes zero-velocity and zero-time cases, small-grid edge cases, negative
controls, and a public axiom audit.

## Use as a dependency

Add Courant Kernel to a downstream Lake project's `lakefile.toml`:

```toml
[[require]]
name = "CourantKernel"
git = "https://github.com/demirelo/courant-kernel.git"
rev = "v0.6.0"
```

The tag above provides R0–R9. To use R10 before release, pin the commit that
contains it. Import additional Mathlib modules directly if you use them.

In your Lean file:

```lean
import CourantKernel
open CourantKernel
```

The library's reusable pattern is: define your own `GridOperator`, prove it `OrderPreserving`
and `TranslationEquivariant`, and get `SupNormNonexpansive` for free from
`GridOperator.supNormNonexpansive_of_orderPreserving_of_translationEquivariant` — no
per-scheme sup-norm proof required. `CourantKernel/Examples.lean` works this pattern end to
end on a small worked example (`Examples.shiftForward`, a periodic forward shift): it proves
`shiftForward_orderPreserving` and `shiftForward_translationEquivariant` directly, then derives
`shiftForward_supNormNonexpansive` from the spine theorem rather than reproving it from scratch.

## Build and test

The repository pins Lean `v4.31.0` and the Mathlib revision in the committed
`lake-manifest.json`. On a fresh checkout, hydrate precompiled dependencies from that manifest:

```sh
lake exe cache get
```

The committed manifest is authoritative. Use `lake update` only when intentionally refreshing the
dependency lock; inspect and review any resulting `lake-manifest.json` diff before committing it.
If no compatible cache is available, build from the pinned sources with `lake build --wfail`.

Then run the full local gate:

```sh
lake build --wfail CourantKernel Tests
python3 tools/check_repo_contracts.py
python3 tools/check_axiom_manifest.py
python3 tools/check_methodology_events.py
python3 experiments/reproduce.py --check
python3 -m unittest -v experiments/test_reproductions.py
python3 -m unittest -v tools/test_check_repo_contracts.py
python3 -m unittest -v tools/test_check_axiom_manifest.py
python3 -m unittest -v tools/test_methodology_events.py
```

Lake builds the library and all test modules together. It schedules independent
modules in parallel and reuses unchanged proofs. Run `lake test --wfail` to check
the acceptance suite or `lake build --wfail Tests/R10Refinement.lean` for one file.
CI also enumerates the source files and checks that Lake built each one.
Warnings fail the build. The default `lake build` still builds only the library.
See the [local timings and benchmark procedure](docs/BUILD-TIMINGS.md).

## Repository guide

- `CourantKernel/` — definitions and proofs
- `Tests/` — signatures, behavior, boundaries, and axiom audits
- `specs/` — scheme definitions, signed declaration bundles, source map, and prior art
- `docs/THEOREM-INVENTORY.md` — theorem groups and acceptance coverage
- `docs/API.md` — public API surface and layer map
- `docs/REAL-VS-FLOAT.md` — exact-real and floating-point boundary
- `experiments/` — independent numerical reproductions

The Lake package and Lean namespace are `CourantKernel`.

`Tests/R0Signatures.lean` through `Tests/R10Signatures.lean` mechanically pin the public bundle
types and definition bodies; the signed text bundles and their SHA-256 identities remain the
statement-level source of truth.

## Claim boundary

The upstream Lanyon repository publishes flux, wave, diffusion, and reconstruction components but
not a complete time-stepping driver. Courant Kernel therefore certifies mathematical schemes
reconstructed from those published components and explicit project choices. The exact mapping is in
[`specs/SOURCE-MAP.md`](specs/SOURCE-MAP.md).

R6 and R7 give the original signed-upwind error bound. [R10](specs/R10-refinement.md)
reduces its coefficient from `1+ν` to `(1−ν)/2`. At ν = 0.99 the old coefficient
is 398 times the new one. The scheme itself stays the same. The refinement
theorem compares samples at each grid's own elapsed time.

For positive velocity, R10 combines this estimate with the R9 rounding bound.
The rounding term can grow with the step count. See the
[arithmetic assumptions](docs/REAL-VS-FLOAT.md).

The project does not claim:

- equivalence to a complete generated solver;
- correspondence with generated C or IEEE-754 execution, or that any concrete float type satisfies
  the `(1+δ)` model R8 through R10 assume;
- unconditional rounding bounds, negative-speed rounding bounds, or coverage of
  overflow, underflow, subnormal numbers or NaNs by the rounding model;
- accuracy beyond first order, a sharp global constant or convergence for
  schemes other than signed upwind; or
- new numerical-analysis mathematics.

See the [theorem inventory](docs/THEOREM-INVENTORY.md), [source map](specs/SOURCE-MAP.md),
[scheme specifications](specs/), and [real-vs-float boundary](docs/REAL-VS-FLOAT.md) for details.
