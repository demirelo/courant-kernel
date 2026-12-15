# Lanyon comparison index

Lanyon publishes [linear](https://lanyon.ai/research/linear-benchmarking/)
and [nonlinear](https://lanyon.ai/research/nonlinear-benchmarking/)
generation benchmarks. Both score generated work from prompts. The tasks
include code generation, proof checks, cost and a grading panel. We have
no comparable hosted generation or panel results. The times here measure
local CPU execution. They answer a narrower question. What changes when
CK replaces public numerical components in the same driver?

The [explicit Euler waves](ew_generated/README.md) use both signed
fluctuations. The adapted public path calls both of Lanyon’s wave
routines. It took 1.625–1.857× as long as generated CK across eight
pairs. The two Euler studies use different baselines.

The [generated Euler components](eu_generated/README.md) reproduced
all 2,560,000 conserved values in the original CK solution. Adapted
public C took 1.034–1.172× as long in eight pairs. Both paths use
the same driver and compute a shared numerical flux at each face.

The [generated Burgers flux](bg_generated/README.md) beat adapted public C
by a factor of 1.84–1.85 across four local cases. The [generated wave
form](bw_generated/README.md) beat the same comparator by a factor of
1.41–1.43 and matched handwritten CK. Each campaign used two processes,
fresh plans, both orders and complete field verification.

The [pulse compiler](pulse/README.md) also measures the cost of
generating and verifying a solver from two structured inputs. It
compares the emitted code against handwritten CK and adapted public C
in a shared driver. The six builds test reproducibility.

The [Maxwell guide](../../docs/MAXWELL.md) separates exact conservation
and characteristic variation results from a [binary64 replay](maxwell_trace/README.md)
of every completed step on 13 native CK cases.
The [generated Maxwell operators](mx_generated/README.md) use those
same 13 cases. Their tests cover both Euler stages and compare
the resulting fields with an independent Lean Float replay.

The [Burgers proof](../../docs/BURGERS-VERIFY-PRD.md) covers variation,
range and mass for the real finite-volume method. The [fraction
tests](burgers_exact/README.md) compare 15,500 small-grid solves per
implementation. The [binary64 replay](burgers_trace/README.md) checks
the original 16 CK schedules and nine additional cases.

The [vector wave tests](vector_lf/README.md) check one periodic step
and separate the physical flux, split and endpoint speed. The
[Lean proof](../../CourantKernel/FastWave.lean) covers the real
magnetosonic bound. The speed search uses exact fractions.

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

## Local execution times

Each ratio divides the elapsed time with the adapted public components
by CK time on the same Apple M4 Max. Larger than one favors CK.
A reused plan still computes a new solution. The reports document
the arithmetic, integration and adapter costs for each comparison.

| Test | Fresh plan | Reused plan | Interpretation |
|---|---:|---:|---|
| [1D pulse](wave1/README.md) | 2.81× | 2.82× | Same predictor with a different reconstruction and fluctuation implementation |
| [Maxwell](maxwell/README.md) | 1.357× | 1.354× | Both paths apply characteristic projection |
| [Burgers](burgers/README.md) | 1.416–1.423× | 1.416–1.423× | Range of paired medians across four conditions |

The [Euler trial](euler/README.md) compared complete 800² solves in
both execution orders. The original native version took longer in
both pairs. After a limiter rewrite, the two ratios were 1.173× and
1.063×. The gap changed with order. Two pairs on one machine do not
establish a general speed advantage.

The [3D advection–diffusion comparison](ad3_fused_time/README.md) tests
two algorithms. The Fourier method beat the local public-derived direct
solver in 17 of 28 cases and lost in 11. At 64 steps the public-derived
solver took 4.06 to 21.79 times as long. It won all four one-step cases.
Both direct routes use the same fused loop. The [initial study](ad3_time/README.md)
kept a separate pass for each stage update and has a different control.
The method selection rule missed two of twelve cases at reserved step counts.

In the [complete Burgers DG solves](dg_steps/README.md), a generated
formula replaced volume quadrature. With the original 0.1 step target,
the adapted public time divided by generated CK time had paired medians
of 1.215× before the sine shock and 1.222× after it. Both sine tests ran without a limiter. Each comparison
used 24 matched pairs at degree two and 128 cells. The largest final
modal gap was below 9.0e−14 in those two cases. The limited pulse runs
had different limiter counts. A separate trial with a target of 0.095
failed the pre-shock error check on all three degree-two grids.
We retained the original step rule.

The [2D finite-volume Burgers study](burgers_plane/README.md) uses the
same driver for generated and public functions. CK finished faster in
each of six conditions. On strictly positive data the unguarded public
functions took 1.28 times as long on 64² and 1.32 to 1.35 times as long
on 128², by median paired ratio. The zero exterior of the square patch
requires a guard in the public functions.

The [square and cube study](viscous_grids/README.md) covers scalar
viscosity in two and three dimensions. For signed diagonal waves,
the public functions took 1.17 to 1.27 times as long as CK by
median paired ratio. All 384 pairs produced identical output bits.

The [viscous line study](viscous_line/README.md) compared two public
Burgers implementations on four physical cases. Both public versions
took about 1.36 times as long as CK. All 384 pairs returned identical
bits. The analytic reference and the discrete stability bound have
separate Lean proofs.

The [3D linear transport study](advection_cube/README.md) tested a
velocity with three nonzero components and its reverse. The original
public functions took 1.22–1.24 times as long as CK at 32³ and
1.14–1.15 times as long at 64³. All 384 pairs gave identical bits.
Four zero-component comparisons lacked equal traversal. We withheld
those timings.

The [3D finite-volume Burgers study](burgers_cube/README.md) uses
a periodic cube. On smooth positive fields, the original public
functions took 1.25 times as long as CK at 32³ and 1.16 times as
long at 64³. The patch includes zero pairs and requires the guard.
Both sizes passed all three decisions.

The [2D Burgers study](burgers2_time/README.md) measured six smooth
48² problems. Replacing adapted public faces with CK faces gave a
paired median speedup of 1.16× at degree one and 1.43–1.44× at degree
two. Both paths used CK volume terms. The public volume terms missed
the weak-integral checks, so this comparison cannot establish a speed
ratio for a complete public solver. In a separate comparison with CK
faces, the generated volume gave a 1.24–1.25× speedup at degree one
and 1.49–1.50× at degree two against shared Gauss integration.
The [attempt record](../../docs/BURGERS2-ATTEMPTS.md) covers both
processes and all 432 calls.

The [Burgers volume experiment](dg_synthesis/highres/README.md) uses
different timing boundaries. It measures only the volume terms.
After a 512 MiB sweep, the median of public Gauss time divided by
generated CK time was 1.23× for degree one and 1.50× for degree two.
All 48 pairs per degree favored the generated code. The small batches
gave inconclusive results under the combined two-tick rule. These
numbers cannot predict complete solve times.

## Additional numerical tests

| Public example | Evidence | Scope |
|---|---|---|
| [1D finite volume](fv/README.md) | Sine, diffusion and square pulse | Two-stage update. The pulse spreads more than the published figure. |
| [1D discontinuous Galerkin](dg/README.md) | Periodic Gaussian on 12 and 32 cells | Degree 1 and 2. We inferred the Gaussian width. |
| [3D advection–diffusion](ad3/README.md) | Both tensors met the convergence threshold with and without advection. | Local periodic centered scheme. The 12 lower-dimensional checks cover scalar faces only. |
| [2D finite volume](fv2/README.md) | Rotating hump and Y-only Gaussian diffusion | The public validator rejects exactly zero X diffusion. The Y test compares arithmetic only. |
| [2D discontinuous Galerkin](dg2/README.md) | Rotating hump on 16², 32² and 64² grids | Eight volume rows differed from the weak-form checks. The timed paths share CK volume terms and compare face components only. |
| [Maxwell cavity](pec/README.md) | Gaussian reflected by conducting walls with eight fields | The 50² to 100² post-reflection order of 1.454 missed the preset 1.5 threshold. The timing gate remains closed. |
| [Third-order Maxwell cavity](cavity3/README.md) | Same Gaussian and walls plus a test of all eight fields | CK only. All 62 checks passed. The original failure remains in the row above. |
| [1D ideal MHD](mhd1/README.md) | Brio–Wu shock tube on five grids through 16,384 cells | The pinned flux and limiter passed. Wave speeds differed on all 256 sampled interfaces. No speed ratio. |
| [2D ideal MHD](mhd2/README.md) | Orszag–Tang on four grids to 1,024² | The finest grid missed the symmetry limit. Separate runs with reflected averages and [independently rounded averages](mhd_rounding/README.md) preserved symmetry. Wave speed probes failed. |
| [Burgers DG](burgers_dg/README.md) | Sine and open pulse, degrees one and two | The adapted interface evaluates zero flux on two zero states. The raw routines returned nonfinite fluctuations. |
| [2D Burgers DG](burgers2/README.md) | Smooth waves on 12² to 48² grids. Both degrees met their convergence targets. | [Guarded faces](burgers2_probe/README.md) passed. One of eight degree-one volume rows and ten of eighteen degree-two rows disagreed with the exact weak form. |
| [Synthesized DG terms](dg_synthesis/README.md) | Degree-one and degree-two weak volume integrals | The timing comparison covers only the volume calculation. |
| [Fixed electrostatic Vlasov](vlasov/README.md) | 18 transport cases across six variants, plus a double well | Only raw fluxes use public code. The double well uses local parameters. |
| [Steady variable flow](../chebyshev/README.md) | Vortex and shear with two sources of coefficients | CK-designed algorithm test. [Arnoldi trial](../krylov/README.md) retained separately. |

## Mathematical checks

[WaveFV](../../CourantKernel/WaveFV.lean) proves total variation
diminution for two-stage real pure advection with Courant number ≤ 2/3.
[LimitedWave](../../CourantKernel/LimitedWave.lean) proves the single-stage
result up to one, and conservation. [WaveSystems](../../CourantKernel/WaveSystems.lean)
connects the real step-count inequalities and the finite-volume flux
identities. It covers periodic component balance, the scalar Burgers shock
speed, transverse Maxwell eigenmodes and the two-stage balance formula.
[Phase](../../CourantKernel/Phase.lean) bounds the scalar real upwind
update in a single cell given admissible neighboring data and stage
traces. It also checks energy conservation along an exact double-well
characteristic. [BurgersDG](../../CourantKernel/BurgersDG.lean) proves
a cell-average bound under nodal and time-step assumptions.
[ModalFlux](../../CourantKernel/ModalFlux.lean) evaluates the exact
weak volume integrals for the same polynomial basis.
[TensorFlux](../../CourantKernel/TensorFlux.lean) proves the two-dimensional
integral identity for arbitrary finite sums of products of quadratics.

No theorem here proves full nonlinear solver correctness or general
floating-point stability. The C and Lean Float comparison checks 43,534
scalar values from ten trajectories. Run `python3 benchmarks/lanyon/check_wave.py`.

## Source inventory and outstanding work

The [component table](COVERAGE.md) separates formula checks from
the additional numerical studies for 33 components. The independent
[flux audit](flux_audit/README.md) covers 144 directions across 72
pinned C files. The 132 nonrelativistic directions matched the stated
convective formulas. The 12 relativistic directions matched a local
formula convention. A [longitudinal test](../../docs/GR-FLUX-CHECK.md)
found an eigenvalue of 1/2 where the published spectrum gives 1/4.
The cause remains open.

The [scalar wave audit](lf_audit/README.md) checks the two
Lax–Friedrichs fluctuations in 42 Burgers and advection files.
All 72 directions returned NaNs at zero speed. All 4,104 raw
nonzero-speed probes passed. A separate guard passed all 5,616
probes and all 180 directional step tests. The audit retains each
original failure. It makes no claim about hosted drivers.

The [scalar diffusion study](diffusion_audit/README.md) checks 48 directions
in 28 advection–diffusion and viscous Burgers files. The tests include
nonsymmetric tensors, unequal spacing and cancellation. They cover
the scalar interface gradient and diffusive flux functions. The DG
files also contain these scalar functions. A matching scalar result
does not verify the DG diffusion method.

The [corpus report](CORPUS.md) records 72 C and Lean pairs in seven
repositories. The [pinned index](upstream.json) identifies both files
in each pair. Compilation and file presence do not imply numerical
coverage. The seven repositories provide more variants than the four
benchmark problems above. The separate LanyonScripts repository and
the gkeyll fork are outside this inventory.

Full coverage remains open. Examples include the [Euler cylinder
flows](https://lanyon.ai/research/euler-equations/), [relativistic
Maxwell](https://lanyon.ai/research/gr-maxwell/), [conducting cylinder in ideal
MHD](https://lanyon.ai/research/ideal-mhd/), and the
remaining multidimensional and diffusion variants. Use the linked
reports to distinguish reproduced settings from local assumptions.
