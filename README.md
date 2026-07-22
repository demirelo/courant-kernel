# Courant Kernel

Courant Kernel is a Lean 4 library of machine-checked numerical-analysis certificates for
one-dimensional finite-volume schemes. The proofs use exact real arithmetic on finite periodic
grids.

## What is proved

| Layer | Main result |
|---|---|
| Convex updates | Range, positivity, monotonicity, sup-norm, and conservation contracts |
| Signed upwind | Stability and mass preservation when `∣ν∣ ≤ 1` (the usual CFL condition) |
| Advection–diffusion | Stability when `∣ν∣ + 2μ ≤ 1` |
| Harten interface | TVD from state-dependent incremental coefficients |
| Minmod scheme | TVD when `3 ∣a∣ Δt / Δx ≤ 2`, periodic mass preservation, and an exact boundary family |
| Convergence | First-order global error bound with an explicit constant for signed upwind for **any nonzero velocity** `a ≠ 0` on `C²` periodic data: `‖numerical − exact‖∞ ≤ (1+ν) \|a\| (n Δt) M Δx` (this per-grid bound is itself the first-order convergence statement, being `≤ C·Δx` at fixed final time), plus a corollary recording that the error *ceiling* `(1+ν)\|a\| T M Δx → 0` as `Δx → 0⁺` |
| Floating point | **Conditional** one-step forward rounding-error bound: under the standard `(1+δ)` binary64 model (an *assumed* contract, not a theorem about any concrete float type), one computed upwind step differs from the exact-real update by `≤ γ₂(u)‖v‖∞ = ‖v‖∞/(2⁵²−1)` (`u = 2⁻⁵³`); a `γ₃` variant covers a runtime-rounded `1−ν` |

Here `ν = a Δt / Δx` is the dimensionless advection (Courant) number, `μ = D Δt / Δx²` is the
dimensionless diffusion number, and `M` bounds `|u₀''|` for the convergence result (`u₀ ∈ C²`,
periodic).

The library also includes zero-velocity and zero-time cases, small-grid edge cases, negative
controls, and a public axiom audit.

## Use as a dependency

Add Courant Kernel to a downstream Lake project's `lakefile.toml`:

```toml
[[require]]
name = "CourantKernel"
git = "https://github.com/demirelo/courant-kernel.git"
rev = "v0.5.0"
```

Then, in your own Lean file:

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
lake build --wfail
while IFS= read -r -d '' test_file; do
  lake env lean -E warning "$test_file"
done < <(find Tests -type f -name '*.lean' -print0 | sort -z)
python3 tools/check_repo_contracts.py
python3 tools/check_axiom_manifest.py
python3 tools/check_methodology_events.py
python3 experiments/reproduce.py --check
python3 -m unittest -v experiments/test_reproductions.py
python3 -m unittest -v tools/test_check_repo_contracts.py
python3 -m unittest -v tools/test_check_axiom_manifest.py
python3 -m unittest -v tools/test_methodology_events.py
```

The warning-fatal build checks the library; the `Tests/**/*.lean` loop checks every acceptance
module, including newly added modules; the three `tools/test_*.py` suites regression-test the
checkers themselves. CI runs this same dynamically discovered Lean surface, the frozen contract
checks, the numerical reproduction checks, and the checker test suites.

## Repository guide

- `CourantKernel/` — definitions and proofs
- `Tests/` — signatures, behavior, boundaries, and axiom audits
- `specs/` — scheme definitions, signed declaration bundles, source map, and prior art
- `docs/THEOREM-INVENTORY.md` — theorem groups and acceptance coverage
- `docs/API.md` — public API surface and layer map
- `docs/REAL-VS-FLOAT.md` — exact-real and floating-point boundary
- `experiments/` — independent numerical reproductions

The Lake package and Lean namespace are `CourantKernel`.

`Tests/R0Signatures.lean` through `Tests/R7Signatures.lean` mechanically pin the public bundle
types and definition bodies; the signed text bundles and their SHA-256 identities remain the
statement-level source of truth.

## Claim boundary

The upstream Lanyon repository publishes flux, wave, diffusion, and reconstruction components but
not a complete time-stepping driver. Courant Kernel therefore certifies mathematical schemes
reconstructed from those published components and explicit project choices. The exact mapping is in
[`specs/SOURCE-MAP.md`](specs/SOURCE-MAP.md).

R6 certified first-order convergence of the signed-upwind scheme at `a > 0` on `C²` periodic
initial data, with an explicit constant and no `1/2` factor (within a factor 2 of the textbook
sharp `M/2` local constant — a deliberate, disclosed coarsening). R7 extends this to `a < 0` and
unifies both signed branches: convergence now holds for **any nonzero velocity** `a ≠ 0`, with
the same explicit constant stated using `|a|`, subsuming R6's `a > 0` result. See
[`docs/THEOREM-INVENTORY.md`](docs/THEOREM-INVENTORY.md) (`R6-CONVERGENCE v1`,
`R7-CONVERGENCE-SIGNED v1`), [`specs/R6-convergence.md`](specs/R6-convergence.md), and
[`specs/R7-convergence-signed.md`](specs/R7-convergence-signed.md) for the exact statements and
hypotheses.

R8 is the first result that touches floating-point execution, and it does so only *conditionally*:
under the standard Higham `(1+δ)` rounding model — stated as a hypothesis over `ℝ` and **assumed,
not proved about Lean's `Float`, Mathlib's `FP.Float`, generated C, or hardware** — one signed-upwind
step (`a>0`, `ν = courant a dt dx`) deviates from the certified exact-real update by at most
`γ₂(u)‖v‖∞`. It is one step, one cell, axiom-clean, and non-vacuous (the identity oracle inhabits the
model). See [`docs/REAL-VS-FLOAT.md`](docs/REAL-VS-FLOAT.md) and
[`specs/R8-float-bridge.md`](specs/R8-float-bridge.md).

The project does not claim:

- equivalence to a complete generated solver;
- correspondence with generated C or IEEE-754 execution, or that any concrete float type satisfies
  the `(1+δ)` model R8 assumes;
- multi-step floating-point accumulation, stability under rounding, or absence of overflow /
  underflow / subnormal / NaN behavior — R8 is a single-step conditional bound;
- accuracy order beyond first order, a sharp constant, convergence for `a = 0` (the zero-velocity
  case is a trivial identity and is deliberately excluded), or convergence for any scheme besides
  signed upwind; or
- new numerical-analysis mathematics.

See the [theorem inventory](docs/THEOREM-INVENTORY.md), [source map](specs/SOURCE-MAP.md),
[scheme specifications](specs/), and [real-vs-float boundary](docs/REAL-VS-FLOAT.md) for details.
