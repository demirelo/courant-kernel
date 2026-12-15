# Pinned scalar diffusion audit

All 48 directional rows from 28 C pins passed. The scope starts with prescribed gradients or scalar cell-center values and ends at the public interface gradient and diffusive flux outputs. In files that include DG routines, the audited `centered_diffusion_*` functions still take scalar center values. [Audit specification](../../../docs/DIFFUSION-AUDIT-PRD.md) · [Axis ledger](results.json)

| Pinned family | C files | Directions |
| --- | ---: | ---: |
| Advection–diffusion, isotropic | 7 | 12 |
| Advection–diffusion, full tensor | 7 | 12 |
| Viscous Burgers, isotropic | 7 | 12 |
| Viscous Burgers, full tensor | 7 | 12 |

## Checks

| Check | Observations | Largest term-scaled error |
| --- | ---: | ---: |
| Diffusive flux with a prescribed gradient | 1,014 | 0 |
| Individual interface gradient component | 27,036 | \(1.78\times10^{-16}\) |
| Diffusive flux with the public interface gradient | 12,204 | \(2.50\times10^{-16}\) |

The interface reference takes a difference quotient between the two centers on the normal axis. For each transverse axis it averages the two centered quotients, one on each side. Flux is the selected row of \(D\nabla u\), or \(\nu\nabla u\) for Burgers. These pins return the positive term used on the right of \(u_t+\nabla\cdot F=\nabla\cdot(D\nabla u)\). The assembled conservative flux subtracts this quantity.

The input set uses nonzero origins, equal and distinct spacings, and cases that stretch the transverse spacing on one side. Each grid and coefficient case includes 32 signed random stencils. Other cases include constants, signed affine and quadratic fields, mixed terms, one impulse at each input site, and transverse differences that cancel exactly or nearly. Prescribed gradients exercise every coordinate direction and mixed signs. Nonsymmetric tensors with a positive definite symmetric part distinguish using a row from using a column.

The reference uses exact rational values of the binary64 inputs. Each gradient scale is the sum of absolute quotient contributions with their averaging factors. For prescribed flux, the scale is the sum of absolute row products. For composed flux, it is the gradient scales weighted by the absolute matrix row. A zero scale requires exact zero. Otherwise the tolerance is \(10^{-12}\) times the scale.

## Validation and controls

The harness rejected 168 of 218 coefficient tests before numerical use. The public validators accepted 46 of the rejected nonfinite cases and eight tensors whose diagonals were positive and whose symmetric part was indefinite. These differences are recorded as validator diagnostics. The public validators accepted all 50 independently admissible cases.

Fourteen controls detected errors in sign, axis row, transpose, spacing, input and output, plus absent or repeated axis evidence and invalid stencil data. The sign control uses a flux of order \(10^{-14}\). Unwritten outputs carry a NaN sentinel. The ledger tracks required counts, count deficits, every failing sample, worst absolute and scaled errors, and the digest of the per-axis inputs.

## Replay

Use Python 3.10 or later, Clang and the offline pin cache. From the repository root, run the following commands. The workspace cache is the default. Use `--cache` for another cache with the manifest layout or `--results` to retain the archived ledger.

```sh
python3 -B benchmarks/lanyon/diffusion_audit/run.py
python3 -B -m unittest discover -s benchmarks/lanyon/diffusion_audit -v
```
