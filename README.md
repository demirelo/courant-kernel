# Courant Kernel

Courant Kernel is a Lean 4 verification framework for numerical
updates with periodic or copied endpoints. It checks rational stencils, signed transport in two and three
dimensions, and frozen convolutional models. It can also check the rounding
of each product and sum from a C execution on supplied data.

[Replay the studies](docs/REPLAY.md) to run the proofs, compute a new
tracer solution, check the pinned sources or inspect the timing data.

## Generate a linear wave solver

[Compile a signed matrix system](benchmarks/matrix/README.md) to C and Lean.
The compiler accepts one or two periodic dimensions and up to six components.
It checks signed singleton modes and disjoint coupled pairs on each axis.
The real proofs cover the update and conservation. The independent Float
replay compares the recorded stages with native C.

## Check the solver comparisons

To check all four local studies, use Python 3.12 and NumPy from the
repository root. Choose a new output directory.

```sh
python3 -B tools/check_wave_benchmarks.py --output wave-report
```

Open `wave-report/README.md` for the nine comparisons or use
`wave-report/results.json` for analysis. This command checks archived
records. See the [reproduction guide](docs/REPLAY.md) for live builds.

The [benchmark index](benchmarks/lanyon/README.md) separates analytic
checks, local comparisons with public C components and unresolved cases.
Start with the [square pulse](benchmarks/lanyon/wave1/README.md), the
[Maxwell wave](benchmarks/lanyon/maxwell/README.md) or the
[Euler shock interaction](benchmarks/lanyon/euler/README.md). The
benchmark results do not establish parity with the hosted Lanyon service.

The [two-wave Euler solver](benchmarks/lanyon/ew_generated/README.md)
computes both signed fluctuations and uses each in the cell update.
It beat adapted Lanyon C in all eight 800 × 800 comparisons. The median
ratio was 1.739×. The shared-flux study below uses a different adapter.

The [generated Euler components](benchmarks/lanyon/eu_generated/README.md)
reproduce the original CK solution on an 800 × 800 grid. Lean proves
the local formulas. All eight local comparisons favored generated CK
over adapted public C. The median time ratio was 1.082×.

CK can generate two nonlinear Burgers updates. The [shared flux](benchmarks/lanyon/bg_generated/README.md)
computes each interface once. The [explicit waves](benchmarks/lanyon/bw_generated/README.md)
preserve the handwritten arithmetic order. Lean proves that the two
methods give the same evolution over the reals.

The [component inventory](benchmarks/lanyon/COVERAGE.md) separates
checks of individual formulas from time-dependent experiments. The
[scalar wave audit](benchmarks/lanyon/lf_audit/README.md) shows why
a correct physical flux can still give a nonfinite update at zero
wave speed. The [vector tests](benchmarks/lanyon/vector_lf/README.md)
check the smallest binary64 speed that bounds both endpoint spectra.
The [faster search](benchmarks/lanyon/vector_fast/README.md) preserved
all 4,176 recorded results and certificates.
See the
[fixed-field Vlasov study](benchmarks/lanyon/vlasov/README.md) for
six phase-space configurations, or the [MHD report](benchmarks/lanyon/mhd2/README.md)
for an example that missed a numerical threshold. The
[follow-up study](benchmarks/lanyon/mhd_rounding/README.md) tests how
rounding the initial cell averages affects the symmetry of a vortex.
[Lean](CourantKernel/MHDPlane.lean) proves half-turn symmetry for
the real discrete update with a prescribed sequence of step sizes.

## Generate a transport solver

The [pulse compiler](benchmarks/lanyon/pulse/README.md) turns
[a short specification](examples/pulse-short.json) into runnable C,
a Lean proof and an executable Lean Float check. After you build the
Lean library, run the following commands with Clang and Python 3.11 or later.

```sh
python3 tools/compile_pulse.py build examples/pulse-short.json --output .lake/pulse
.lake/pulse/demo.sh .lake/result.f64le
python3 tools/compile_pulse.py verify .lake/pulse
```

The demo writes an initial field and 143 steps. The verifier rebuilds
the bundle in a new directory. It checks the stored results against the
new results. The generator currently supports periodic linear advection
with one limited wave method.

The [3D transport study](benchmarks/lanyon/advection_cube/README.md)
uses one generator for Burgers flow and signed linear advection.
An exact search selects division-free expressions for the two
directions of travel at a cell face. Lean checks conservation and
range bounds for the real update. A separate test compares the
compiled results with translated cell averages.

## Verify a Maxwell wave

The [Maxwell generator](benchmarks/lanyon/mx_generated/README.md)
derives characteristic waves from two physical flux matrices. It emits
C and Lean from one graph. Lean proves that the resulting two-stage
method equals the independent real update. The binary64 tests also
check the intermediate fields before the final blend.

The [Maxwell guide](docs/MAXWELL.md) follows both propagation directions
from physical fluxes to the limited scalar waves. It also shows why a
one-dimensional variation bound does not extend to arbitrary 2D fields.

## Check viscous Burgers flow

The [viscous line study](benchmarks/lanyon/viscous_line/README.md)
connects a [proved analytic solution](CourantKernel/ColeHopf.lean)
with the initial cell averages used by the
[stability proof](CourantKernel/ViscousLine.lean). It compares the
generated update against two public viscosity implementations and
checks every stage before timing.

On [periodic squares and cubes](benchmarks/lanyon/viscous_grids/README.md),
the solver adds changes from all directions before each stage.
[Lean proves](CourantKernel/ViscousGrids.lean) mass conservation and
range preservation under the step condition. The test suite checks
63 analytic cases and 36 small grids against separate calculations.

## Verify Burgers flow through a shock

The [periodic cube](benchmarks/lanyon/burgers_cube/README.md)
extends the line update to three dimensions. Lean proves mass and
range results. The tests compare complete solves with pinned
public functions on 32³ and 64³ grids.

The [line proof](CourantKernel/BurgersEvolution.lean) covers repeated
steps with periodic or open boundaries. The [small-grid tests](benchmarks/lanyon/burgers_exact/README.md)
compare both implementations with exact fractions. The [floating-point
replay](benchmarks/lanyon/burgers_trace/README.md) compares every completed
step on 25 cases. These checks apply to the discrete method. They do
not establish convergence to the entropy solution.

The [planar solver](benchmarks/lanyon/burgers_plane/README.md) uses the
same line method on both axes. CK preserved the input range on the test
cases and finished faster than the public component paths in all six
local comparisons. See the [real proofs](CourantKernel/BurgersPlane.lean)
for the time step condition, mass balance and reduction to a line.

## Generate and verify Burgers DG terms

The [volume generator](tools/synthesize_burgers.py) integrates polynomial
products exactly and emits C for Legendre degrees one and two. The
[Lean proof](CourantKernel/ModalFlux.lean) evaluates the integrals. A
test reads the emitted C expressions and checks their rational forms in
Lean. It also tests a changed constant and a misplaced product. The
[numerical report](benchmarks/lanyon/dg_synthesis/README.md) checks the
floating-point outputs and measures the cost of these terms alone.
The separate [complete-solve study](benchmarks/lanyon/dg_steps/README.md)
checks the same generated terms inside an adaptive DG solver. A proposed
step change reduced retries but missed its accuracy requirement.

```sh
lake build CourantKernel.ModalFlux
python3 tools/synthesize_burgers.py --check
python3 -m unittest -v tools/test_burgers_volume.py
```

The [two-dimensional solver](benchmarks/lanyon/burgers2/README.md) advances smooth periodic
waves before shock formation. Its [generator](tools/synthesize_burgers2.py)
uses the tensor product of exact moments. The [proof](CourantKernel/TensorFlux.lean)
reduces the real integral to those moments. A separate test checks all
890 coefficient positions against the generated C source. The
[public component checks](benchmarks/lanyon/burgers2_probe/README.md)
explain why the [complete-solve timings](benchmarks/lanyon/burgers2_time/README.md)
use only the adapted faces from the public implementation.

```sh
lake build CourantKernel.TensorFlux
python3 -m unittest -v tools/test_tensor_flux.py
```

## Synthesize a final-time solver

[Generate a plan](docs/SYNTHESIS.md) for a periodic 2D advection–diffusion
problem. CK derives an equivalent Fourier operation for eligible uniform
flows and uses ordinary steps for variable flows. Lean proves the exact
discrete identity. See [the matched algorithm comparison](benchmarks/synthesis/README.md)
for the numerical checks and timings.

For steady variable flow, the optional [Chebyshev solver](benchmarks/chebyshev/README.md)
can reduce the number of grid updates. On two test flows, its paired
median speed relative to repetition was 1.36–1.42× across two runs.
The earlier [Arnoldi trial](benchmarks/krylov/README.md) took longer than
repetition. To check a new result against the stored discrete operator,
run the offline example with Python, NumPy and a C11 compiler.

```sh
python3 tools/chebyshev.py --demo --verify --out shear.npy
```

## Solve a 3D advection–diffusion problem

Use the [3D solver](docs/AD3.md) for periodic tracer transport with constant
velocity and a constant diffusion tensor. It can combine many time steps
into one forward and one inverse Fourier transform. The Lean proof covers
the discrete update in exact arithmetic. The [numerical checks](benchmarks/lanyon/ad3/README.md)
also test convergence to an exact continuous solution.
The [matched timing study](benchmarks/lanyon/ad3_fused_time/README.md)
reports where Fourier won and where direct stepping was faster.

```sh
python3 tools/ad3.py --demo 32 --steps 64 --verify --out field.npy
```

## Solve a 2D advection–diffusion problem

The [native solver](docs/AD2.md) advances a batch of tracer fields through
one steady flow on a periodic square. It checks the face velocities and
precomputes the centered update. The [Lanyon comparison](benchmarks/ad2/README.md)
uses the same solver loop and gives both coefficient sources equal reuse.
Neither source showed a consistent timing advantage.

## Try a certificate

From the repository root, run the following commands with the pinned Lean
toolchain, Python 3.10 or later and a C11 compiler.

```sh
lake exe cache get
python3 tools/certify.py examples/transport.json --binary64 --out .lake/transport
python3 tools/certify.py --verify .lake/transport
```

The example moves a field across a 4 × 5 grid. Open `.lake/transport/report.json`
for the exact output and maximum rounding error. Open `Certificate.lean` in the
same directory for the proofs. Each new run needs a fresh output directory.

| Goal | Starting point |
|---|---|
| Check a 3D transport step and its CFL condition | [Signed Courant numbers](examples/transport3d.json) |
| Check a custom weighted update | [Seven-tap diffusion stencil](examples/diffusion.json) |
| Check a learned model | [Fit a small model](examples/fit.py) or [load its weights](examples/learned.json) |
| Integrate your own operator | [Lean API](docs/API.md) |

The [framework guide](docs/FRAMEWORK.md) covers the JSON format, proof replay
and limits. The exact proofs apply to every rational input under their stated
hypotheses. The binary64 evidence covers the submitted execution only.

## What is proved

| Layer | Main result |
|---|---|
| Fourier synthesis | A powered frequency multiplier reproduces every exact uniform centered step sequence. |
| Centered advection–diffusion | Shared faces conserve mass. Admissible, divergence-free updates preserve range and bound input differences. |
| Executable kernels | Stored rational updates agree with the cellwise stencil. Rational signed upwind agrees with the 1D real update. |
| 2D and 3D transport | The unsplit stencil equals the conservative flux formula. The weights are convex exactly when the absolute directional Courant numbers sum to at most one. |
| Frozen convolutions | Nonexpansiveness through identity or ReLU layers, mass preservation for linear stacks or nonnegative inputs, and a conditional rollout error bound |
| Binary64 traces | Finite operands, nearest rounding with even ties, signed zeros and exact final error for the recorded execution |
| Convex updates | Range, positivity, monotonicity, sup-norm, and conservation contracts |
| Signed upwind | Stability and mass preservation when `∣ν∣ ≤ 1` (the usual CFL condition) |
| Advection–diffusion | Stability when `∣ν∣ + 2μ ≤ 1` |
| [1D Burgers](docs/BURGERS-VERIFY-PRD.md) | Each real finite-volume step preserves the range and cannot increase total variation under M Δt/Δx ≤ 1/3 with initial speed bound M. Mass changes by the net boundary transfer. |
| Harten interface | TVD from state-dependent incremental coefficients |
| Minmod scheme | TVD when `3 ∣a∣ Δt / Δx ≤ 2`, periodic mass preservation, and an exact boundary family |
| 1D exact upwind | For periodic C² data and exact initial samples, the sup error is at most `(M/2)(1−ν) ∣a∣ (n Δt) Δx`. This gives zero error at ν = 1. |
| 1D grid refinement | The actual sup error tends to zero for any sequence of admissible grids with Δx → 0 and bounded elapsed times. |
| 1D modeled rounding | For `a > 0`, add the initial sup error and `((1+γ₂(u))ⁿ−1) ‖v₀‖∞` to the exact bound. This assumes relative rounding, `2u < 1` and exact weights. |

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

The tag above provides R0–R9. For the framework, use a checkout that contains R11. Import additional Mathlib modules directly if you use them.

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
python3 -m unittest -v tools/test_certify.py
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
- `examples/` — input specifications and a small training example
- `tools/certify.py` — certificate generation and replay

The Lake package and Lean namespace are `CourantKernel`.

`Tests/R0Signatures.lean` through `Tests/R38Signatures.lean` check the public theorem
types. Some suites also check selected definition bodies. The signed text bundles and
their SHA-256 digests identify the frozen statements.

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

R11 checks finite binary64 traces independently of the R8–R10 relative
rounding model. It does not prove that a compiler, hardware platform or
arbitrary solver implements the mathematical scheme. It rejects nonfinite
results. The 1D convergence proof does not extend automatically to higher
dimensions, learned models or fixed-precision refinement.

See the [theorem inventory](docs/THEOREM-INVENTORY.md), [source map](specs/SOURCE-MAP.md),
[scheme specifications](specs/), and [real-vs-float boundary](docs/REAL-VS-FLOAT.md) for details.
