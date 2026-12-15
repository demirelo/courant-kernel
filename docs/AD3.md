# Compute a final 3D tracer field

Use this method when the grid is periodic, the velocity and diffusion tensor
are constant, and you need the final field. It advances the same centered
discrete problem in two ways. The direct method evaluates three stencils per
step. The Fourier method transforms the field, combines all the steps for
each spatial frequency, then transforms back. Either method accepts a dense
tracer field. No assumptions about the active frequencies enter the solver.

## Run the solver

Use a C11 compiler, Python 3.11 or later and NumPy. Run from the repository
root. Use a new output path for each run.

```sh
python3 tools/ad3.py --demo 32 --steps 64 --verify --out field.npy
python3 tools/ad3.py --input field.npy --steps 16 --dt 0.001 --policy direct \
  --a 0.25 -0.125 0 --tensor 0.01 0 0 0 0.01 0 0 0 0.01 --verify --out second.npy
```

The first command evolves a sample field. The second uses that field as a
new initial condition with different physical coefficients. Replace the
input with a cubic binary64 NumPy array. Supply nine tensor entries in row
order. The JSON report gives the time step, final time, solver choice and
change in mean. The optional NumPy check repeats the direct update and
accepts up to 2²³ cell steps. It checks the discrete calculation.

Read the [accuracy report](../benchmarks/lanyon/ad3/README.md) for the
continuous solution tests. See the [timing study](../benchmarks/lanyon/ad3_fused_time/README.md)
and [attempt log](AD3-ATTEMPTS.md) for the matched local comparisons.

## Try the fused direct solver

```sh
python3 tools/ad3.py --demo 32 --steps 4 --policy direct --fused --verify --out four.npy
```

The [generator](../tools/fuse_ad3.py) first checks the original source
digest. It combines each stencil evaluation and its Runge–Kutta stage
update in one loop. This avoids three extra passes through the grid per
step. It preserves the arithmetic order and the three stage buffers. The
`--fused` flag enables this implementation for direct execution, including
fallback. It does not change the Fourier solver or the automatic threshold.
Use `--policy fft` or `--policy direct` to choose the algorithm yourself.

On Apple M4 Max, Clang emitted vector arithmetic for the isotropic stencil
in both builds. For the full tensor, the original inner loop ran scalar
arithmetic. The fused build uses two binary64 lanes for the full tensor
in both the forward and blend stages. The [comparison plan](AD3-FUSED-PRD.md)
specifies the selection test and the limits of its interpretation.

### Choose a method on a measured grid

The [paired observations](../benchmarks/lanyon/ad3_fused_time/README.md)
compare fresh solves with the same grid, coefficients and schedule. On both
tested grids and tensors, direct stepping beat FFT at one and two steps.
FFT beat direct stepping at 32 and 64 steps. Intermediate results depended
on the grid and tensor. The automatic rule uses a conservative estimate.
An experimental replacement missed two of the twelve held-out cases. For
a specific application, time both methods on your own inputs.

## What one step means

The [native API](../solver/ck_ad3.h) takes a cubic grid on the periodic unit
cube. Store one binary64 cell average at each location in [z,y,x] order, with
x varying fastest. Give velocity and tensor entries in physical x,y,z order.
A right face uses the average of the two advective fluxes. Its normal
gradient is a difference between the adjacent centers divided by the cell
width. For each transverse gradient, average the two centered derivatives
on opposite sides of the face.

Subtracting the fluxes on opposite faces leaves a center coefficient,
six axial coefficients and up to twelve mixed coefficients. The mixed
terms depend only on the sum of opposite off-diagonal entries in the
tensor. This cancellation requires the constant-coefficient stencil.
The [specification](AD3-PRD.md) gives the exact signs and scaling.

## How many steps can the transform combine?

Let z be the spatial Fourier multiplier including the time step. One
three-stage Runge–Kutta step multiplies the mode by
$R(z)=1+z+z^2/2+z^3/6$. CK computes $R(z)^K$ by squaring. A fresh call
performs one forward and one inverse transform, regardless of K. It still
evaluates a multiplier for every mode. Short schedules can cost less
with direct stepping.

The [formalization](../CourantKernel/TensorStep.lean) has four parts.

1. `face_row` derives the stencil by subtracting the two faces in each direction.
2. `symbol_phase` evaluates the row on a Fourier character with specified phases.
3. `stable_mode` bounds the magnitude of the step response by one when the symmetric part satisfies the stated diagonal dominance inequalities and the scaled coefficients meet the step bound.
4. `synthesize_eq` proves equality to K repeated updates on a finite periodic group. `mass` proves that the sum of the output equals the sum of the input.

The proof uses exact arithmetic. A norm bound on each mode does not imply
a maximum principle for individual cells. Centered advection can produce
oscillations near discontinuities. The proof does not certify the C compiler,
FFT rounding, or error relative to the continuous PDE.

## Operating limits

- The grid width must be at least four. The Fourier method requires a power of two at least eight.
- Use at most 2²⁴ cells and 2²⁴ steps. Direct execution and direct fallback also require K times the cell count to be at most 2³².
- Use finite input values of magnitude at most the maximum binary64 value divided by 64 times the cell count. The solver reserves space for transform growth.
- The code checks strict diagonal dominance of the symmetric part and the nondimensional step bound with a margin. It can reject a positive definite tensor that falls outside this sufficient condition.
- Automatic selection uses a fixed work estimate. An eligible grid switches to the Fourier method when K exceeds eight times the base-two logarithm of the width plus twice the bit length of K. A failed transform can fall back to direct execution within the work limit. The reported method gives the actual path. No result from a previous call enters a new solve.
