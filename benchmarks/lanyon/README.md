# Lanyon comparison index

Lanyon publishes [linear](https://lanyon.ai/research/linear-benchmarking/)
and [nonlinear](https://lanyon.ai/research/nonlinear-benchmarking/)
generation benchmarks. Both score generated work from prompts. The tasks
include code generation, proof checks, cost and a grading panel. We have
no comparable hosted generation or panel results. The times here measure
local CPU execution. They answer a narrower question. What changes when
CK replaces public numerical components in the same driver?

## Published benchmark problems

| Problem | What CK checked | Remaining limit |
|---|---|---|
| [1D pulse](wave1/README.md) | Two circuits, 64 cells. Peak 0.998959. Mean absolute error 0.048223. | The hosted driver and raw field are missing. |
| [2D Maxwell](maxwell/README.md) | Diagonal wave, 100². Mean absolute electric field error 0.013718. Refinement and both polarizations. | Characteristic limiting changes the method. We tested the original componentwise path separately. |
| [Burgers](burgers/README.md) | Sine shock and open pulse. Mean absolute errors below 0.0075 at 128 cells. | We chose the grid, step rule and output times for these finite-volume tests. |
| [Euler](euler/README.md) | Four quadrants, 800² at t=0.8. Positive density and pressure. Two additional 1D Riemann problems. | The 2D check uses refinement. The initial CK solver lost both comparisons. The branch-free solver won both with the original CK output bits. |

Every timed path starts from the prescribed initial state and computes the
requested field. Each report specifies the plan and cache conditions,
input reuse, integration, timing boundaries and controller policy. Adapter
costs count toward the adapted method. A result for a modified adapter
does not measure the original algorithm.

## Additional numerical tests

| Public example | Evidence | Scope |
|---|---|---|
| [1D finite volume](fv/README.md) | Sine, diffusion and square pulse | Two-stage update. The pulse spreads more than the published figure. |
| [1D discontinuous Galerkin](dg/README.md) | Periodic Gaussian on 12 and 32 cells | Degree 1 and 2. We inferred the Gaussian width. |
| [2D finite volume](fv2/README.md) | Rotating hump and Y-only Gaussian diffusion | The public validator rejects exactly zero X diffusion. The Y test compares arithmetic only. |
| [2D discontinuous Galerkin](dg2/README.md) | Rotating hump on 16², 32² and 64² grids | Eight volume rows differed from the weak-form checks. The timed paths share CK volume terms and compare face components only. |
| [Maxwell cavity](pec/README.md) | Gaussian reflected by conducting walls with eight fields | The 50² to 100² post-reflection order of 1.454 missed the preset 1.5 threshold. The timing gate remains closed. |
| [Third-order Maxwell cavity](cavity3/README.md) | Same Gaussian and walls plus a test of all eight fields | CK only. All 62 checks passed. The original failure remains in the row above. |
| [1D ideal MHD](mhd1/README.md) | Brio–Wu shock tube on five grids through 16,384 cells | The pinned flux and limiter passed. Wave speeds differed on all 256 sampled interfaces. No speed ratio. |
| [2D ideal MHD](mhd2/README.md) | Orszag–Tang on four grids to 1,024² | The finest grid missed the symmetry limit. A separate run with reflected initial averages preserved symmetry. Wave speed probes failed. |
| [Steady variable flow](../chebyshev/README.md) | Vortex and shear with two sources of coefficients | CK-designed algorithm test. [Arnoldi trial](../krylov/README.md) retained separately. |

## Mathematical checks

[WaveFV](../../CourantKernel/WaveFV.lean) proves total variation
diminution for two-stage real pure advection with Courant number ≤ 2/3.
[LimitedWave](../../CourantKernel/LimitedWave.lean) proves the single-stage
result up to one, and conservation. [WaveSystems](../../CourantKernel/WaveSystems.lean)
connects the real step-count inequalities and the finite-volume flux
identities. It covers periodic component balance, the scalar Burgers shock
speed, transverse Maxwell eigenmodes and the two-stage balance formula.
No theorem here proves full nonlinear solver correctness or general
floating-point stability. The C and Lean Float comparison checks 43,534
scalar values from ten trajectories. Run `python3 benchmarks/lanyon/check_wave.py`.

## Source inventory and outstanding work

The [component table](COVERAGE.md) links each pair to available numerical evidence.
The [corpus report](CORPUS.md) records 72 C and Lean pairs in seven
repositories. The [pinned index](upstream.json) identifies both files
in each pair. Compilation and file presence do not imply numerical
coverage. The seven repositories provide more variants than the four
benchmark problems above. The separate LanyonScripts repository and
the gkeyll fork are outside this inventory.

Full coverage remains open. Examples include the [DG Burgers
runs](https://lanyon.ai/research/burgers-equation/), the [Euler cylinder
flows](https://lanyon.ai/research/euler-equations/), [relativistic
Maxwell](https://lanyon.ai/research/gr-maxwell/), [conducting cylinder in ideal
MHD](https://lanyon.ai/research/ideal-mhd/), [electrostatic
Vlasov](https://github.com/lanyonai/ElectrostaticVlasov), and the
remaining multidimensional and diffusion variants. Use the linked
reports to distinguish reproduced settings from local assumptions.
