# Synthesize an advection–diffusion plan

Use this command when you need the final grid at a specified time.
It uses the [same centered discretization and input rules as AD2](AD2.md).
It accepts arbitrary initial tracers. It needs no training data.

## Try a run

From the repository root, use Python 3.10 or later, NumPy and a C11 compiler.

```sh
python3 -m venv .lake/ad2-env
.lake/ad2-env/bin/python -m pip install 'numpy>=1.26,<3'
.lake/ad2-env/bin/python tools/synthesize.py --demo 256 --out .lake/dye-synth.npy
```

Use `--input tracers.npz` in place of `--demo 256` for your data.
Supply the same three arrays as in the [two-tracer example](AD2.md).
Use `--diffusivity` and `--time` to change D and T. Choose a new
output filename. Load the returned cell averages with
`numpy.load(path, allow_pickle=False)`.

Read `selected`, `executed` and `reason` in the JSON output. The default
`--policy auto` selects one of two algorithms. Use `--policy repeat`
for direct comparison. Use `--policy fourier` to require the transform
even when the work estimate favors repetition. It rejects an ineligible grid.

## How CK constructs the algorithm

CK first validates the faces and derives the actual five weights at every
cell. It can apply the stored rows K times for any supported AD2 problem.
K is the step count set by D, T and N. For an exactly uniform operator,
all rows have the same weights. CK can then combine all K steps into one
linear operation on each spatial frequency.

Let c, e, w, n and s be the center, east, west, north and south weights.
For each frequency pair (θx, θy) the multiplier for one step is

```text
λ = c + e exp(iθx) + w exp(−iθx) + n exp(iθy) + s exp(−iθy)
```

CK constructs a table of λᴷ by squaring. It uses the stored weights,
including the signs of the offsets. It transforms each tracer, multiplies
each complex mode by its table entry and transforms back. This produces
the state at the same discrete final time without materializing intermediate
grids. The table depends on the operator and time schedule. Different
tracers can share the same table.

The current synthesizer searches two algorithms. For a batch of B fields,
ordinary execution costs O(B N² K) operations. The Fourier algorithm costs
O(N² log K + B N² log N). It requires exactly uniform face velocities and
weights and a power-of-two grid width N of at least 8. AUTO selects it when

```text
K > 8 log₂(N) + 4 + 2 bit_length(K) / B
```

This is a heuristic. A short solve may favor direct updates. A variable
velocity, including a vortex or shear, requires the repeated path.
If additional storage is unavailable or spectral arithmetic produces
nonfinite values, AUTO attempts ordinary execution. Nonfinite input fails.
Extra transform storage above the original plan is capped at
64 N² + 128 N + 4096 bytes. One plan can serve one solve at a time.

## Reuse a plan

In C, compile [ck_synth.c](../solver/ck_synth.c) as a single translation
unit. It includes the base solver. Link once with `-lm`. Use the same
`-std=c11 -O3 -fno-fast-math -ffp-contract=off` flags as the tests.
See [the public header](../solver/ck_synth.h) for the plan lifetime.

In Python, open the plan once for a series of compatible inputs.

```python
import tempfile
import numpy as np
from tools import ad2, synthesize

q, east, north = ad2.demo(128)
with tempfile.TemporaryDirectory() as folder:
    lib = synthesize.build(folder)
    with synthesize.Plan(lib, east, north, 1, .002, 1.) as plan:
        first, report = plan.solve(q)
        second, _ = plan.solve(np.roll(q, 7, axis=1))
        print(report["executed"], report["steps"])
```

Create a new plan if the grid, flow, batch size, diffusivity or final time
changes. The plan does not store an answer for later inputs.

## What the proof covers

[Six Lean theorems](../CourantKernel/Spectral.lean) prove the exact
transformation over finite additive commutative groups. For a periodic grid
the two group generators are one-cell shifts. Reconstruction uses every
complex character. The proof places the normalization on the forward sum.
The C implementation places it on the inverse. These conventions agree in
exact arithmetic. The cast theorem connects the rational AD2 update to the
complex row. The final identity holds for all rational fields and all
natural step counts, including zero. It transfers the AD2 mass identity.

The proof covers the rational centered row with parameters μ, a and b.
It does not verify the stored binary64 rows, the Lanyon-derived coefficients,
or the mapping from abstract characters to the native table of roots.
The native FFT, compiler, floating-point errors and error relative to
the continuous equation are also outside the proof.
Even when the exact stencil preserves nonnegativity, small negative values
can occur in the transformed result. CK reports the range without clipping.
Check mass drift and compare representative inputs with repeated steps.
Large step counts can magnify small errors in the computed symbol. A finite
output alone gives no accuracy bound.

See the [matched measurements](../benchmarks/synthesis/README.md) and
[predeclared protocol](SYNTH-PRD.md) for the tested domain.
