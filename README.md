# Courant Kernel

Courant Kernel is a Lean 4 library of machine-checked numerical-analysis certificates for
one-dimensional finite-volume schemes. The proofs use exact real arithmetic on finite periodic
grids.

## What is proved

| Layer | Main result |
|---|---|
| Convex updates | Range, positivity, monotonicity, sup-norm, and conservation contracts |
| Signed upwind | Stability and mass preservation under the usual CFL condition |
| Advection–diffusion | Stability for `|ν| + 2μ ≤ 1` |
| Harten interface | TVD from state-dependent incremental coefficients |
| Minmod scheme | TVD for `3 |a| dt / dx ≤ 2`, with an exact boundary family |

The library also includes zero-velocity and zero-time cases, small-grid edge cases, negative
controls, and a public axiom audit.

## Build and test

The pinned toolchain is Lean and Mathlib `v4.31.0`.

```sh
lake build --wfail
for test in Tests/*.lean; do lake env lean -E warning "$test"; done
python3 experiments/reproduce.py --check
python3 -m unittest -v experiments/test_reproductions.py
```

CI runs the same warning-fatal Lean build, all 30 acceptance modules, and the numerical
reproduction checks.

## Repository guide

- `CertifiedNumerics/` — definitions and proofs
- `Tests/` — signatures, behavior, boundaries, and axiom audits
- `specs/` — scheme definitions, signed declaration bundles, source map, and prior art
- `docs/THEOREM-INVENTORY.md` — theorem groups and acceptance coverage
- `docs/REAL-VS-FLOAT.md` — exact-real and floating-point boundary
- `experiments/` — independent numerical reproductions

The Lake package and Lean namespace remain `CertifiedNumerics` for API compatibility.

## Claim boundary

The upstream Lanyon repository publishes flux, wave, diffusion, and reconstruction components but
not a complete time-stepping driver. Courant Kernel therefore certifies mathematical schemes
reconstructed from those published components and explicit project choices. The exact mapping is in
[`specs/SOURCE-MAP.md`](specs/SOURCE-MAP.md).

The project does not claim:

- equivalence to a complete generated solver;
- correspondence with generated C or IEEE-754 execution;
- a convergence or accuracy-order theorem; or
- new numerical-analysis mathematics.

See the [theorem inventory](docs/THEOREM-INVENTORY.md), [source map](specs/SOURCE-MAP.md),
[scheme specifications](specs/), and [real-vs-float boundary](docs/REAL-VS-FLOAT.md) for details.
