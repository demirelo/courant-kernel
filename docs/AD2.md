# Periodic advection and diffusion in two dimensions

Use this solver to move many scalar fields through the same steady flow while
they diffuse. Each field contains cell averages on the unit square. Opposite
edges connect. The solver returns all final cell averages.

For final-time output, [automatic plan selection](SYNTHESIS.md) can
accelerate uniform flows. It accepts the same arrays.

## Run a case

Use a C11 compiler with Clang or GCC options, Python 3.10 or later and NumPy.
Run commands from the repository root. The native library needs no Python
packages. The Python interface builds a shared library for the current call.

```sh
python3 -m venv .lake/ad2-env
.lake/ad2-env/bin/python -m pip install 'numpy>=1.26,<3'
.lake/ad2-env/bin/python tools/ad2.py --demo 128 --diffusivity 0.002 --time 1 --out .lake/dye.npy
```

The demo moves a sinusoidal field with velocity (0.125, −0.0625). Inspect
the step count, Péclet number, measured divergence, range and mass drift in
the terminal. Choose a new file for each run. Read the result with
`numpy.load(".lake/dye.npy", allow_pickle=False)`.

To supply your own data, save three real numeric arrays in an NPZ archive.

```python
import numpy as np

n = 128
initial = np.zeros((n, n, 2))
initial[20:40, 40:60, 0] = 1
initial[60:80, 10:30, 1] = 1
np.savez("tracers.npz", initial=initial,
         east=np.full((n, n), 0.125), north=np.full((n, n), -0.0625))
```

```sh
.lake/ad2-env/bin/python tools/ad2.py --input tracers.npz --time 1 --diffusivity 0.002 --out .lake/final.npy
```

Use **[y, x, tracer]** order with at least three cells per axis and one
tracer. The two N × N velocity arrays hold face averages. East is the
velocity in the positive x direction at the right face. North is the velocity
in the positive y direction at the upper face. Negative values reverse flow.
Time and velocity must use the same time unit. D has units of area per time.
Integer data convert to binary64 before the solve.

For repeated Python calls that share a grid, velocity, batch size, diffusivity,
final time and tolerance, explicitly reuse the plan:

```python
import tempfile
from tools import ad2

q, east, north = ad2.demo(128)
with tempfile.TemporaryDirectory() as folder:
    lib = ad2.build(folder)
    with ad2.PreparedSolver(lib, east, north, 0.002, 0.01) as solver:
        first, first_info = solver.solve(q)
        second, second_info = solver.solve(q * 0.5)
```

Each call returns a separate output and the same diagnostics as `ad2.solve`.
Use the context manager so the native plan is released. Keep the floating-point
environment fixed while reusing the plan; construct a new one for changed
configuration. Calls on one instance are serialized. Reuse avoids repeated plan
construction, not the actual time stepping.

For repeated native calls use [the C API](../solver/ck_ad2.h). Create a plan once,
call `ck_ad2_solve` for each batch and call `ck_ad2_plan_destroy` when done.
The plan owns five coefficients per cell and two scratch fields. It permits
one solve at a time. Distinct plans can run independently. Check every return
code. Reserve approximately 8N²(5 + 2B) bytes for a plan with B tracers, plus
inputs and output. The command performs no automatic grid refinement.

## Method and rejection rules

The equation is ∂ₜq + div(vq) = D Δq with constant D > 0. For each cell face
with signed normal velocity a and neighboring averages L and R, the flux is

```text
F = a (L + R)/2 − D (R − L)/h
q_next = q − (dt/h) (F_east − F_west + F_north − F_south)
```

For h = 1/N and final time T > 0, take ceil(4DTN² / 0.9) equal steps,
with at least one step. The solver precomputes five coefficients for each
cell. Each step reads the previous field, writes the next and exchanges
buffers. It uses double precision without fast math or fused operations.

- Reject a face if |a| > 2DN. A smaller time step alone cannot correct this
  spatial condition. Refine the grid or use another scheme.
- Reject a velocity field if the computed absolute divergence exceeds the
  tolerance. The command uses 64 times binary64 machine epsilon times N
  times the largest speed magnitude on the four local faces. The benchmark
  also limits the absolute residual to 10⁻¹¹ per unit time. Check face orientation
  and periodicity first. A corner streamfunction supplies consistent faces.
- Reject nonfinite data, invalid dimensions, invalid weights and nonfinite
  outputs. Use representable scales and inspect the diagnostics. An acceptable
  measured divergence does not establish exact cancellation.

## Verification boundary

[The 12 Lean results](../CourantKernel/CenteredAD2.lean) describe the exact
rational update. Shared face fluxes conserve mass over any number of steps.
The face bound, time-step bound and zero discrete divergence yield nonnegative
weights summing to one. They preserve the input range and prevent growth of
the largest pointwise difference. With nonnegative weights and residual
divergence the exact one-step sup norm can grow by a factor of at most
1 + dt max|div v|.

The command reports estimates for a single step and the full run. For a
measured maximum absolute divergence δ, the formulas are 1 + dt δ and
(1 + dt δ) raised to the number of steps. The `sup_growth_increment_*`
fields preserve small increments above one. The `sup_growth_factor_estimate_*`
fields include one additional upward rounding step for positive increments.
These estimates describe the effect of the measured residual alone.

The native solver measures the result in binary64. These proofs do not
certify the compiled loop, the size of its floating-point errors or the
continuum error for an arbitrary input. A stable grid can still be too coarse.
Check refinement against an independent solution. See the
[benchmark](../benchmarks/ad2/README.md) for an example.
