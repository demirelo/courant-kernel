# Complete 3D advection–diffusion solves

The benchmark solves 3D constant-tensor advection–diffusion on the periodic
unit cube. It uses the same harmonic field sampled at the cell centers, fixed step size and
SSPRK3 schedule for each route. It covers 32³ and 64³ grids, isotropic and
full diffusion tensors, and 1, 4, 16 and 64 steps. [Specification](../../../docs/AD3-PRD.md),
[case definitions](../ad3/fixture.py)

| Route | Setup and time evolution |
| --- | --- |
| CK direct | Builds the row from the supplied coefficients and applies the optimized stencil at each SSPRK3 stage. |
| CK FFT | Transforms the field, applies the prescribed number of SSPRK3 mode updates by binary powering, and transforms back. |
| Public-derived direct | Obtains the row from fresh probes of the pinned public face functions and uses the same optimized repeated stencil as CK direct. |

The CK FFT and CK direct comparison determines the first tested CK
crossover. The public-derived comparisons describe a local assembly with
the same solver. Raw repeated public face assembly is separate correctness
evidence.

Each route receives the same input and a distinct warm-up field. The timed
interval includes validation, setup, allocation, all computation, output
writes and cleanup. The runner verifies each timed output and the recorded
work against untimed solves that pass the independent discrete modal
reference. An additional counted public-derived solve checks the number of
actual impulse probes per call. The two single-threaded Apple M4 Max
processes reverse link and problem orders. Each process runs 12 blocks per
case, with every candidate order occurring twice. The Mach clock interval
has no overhead subtraction. A directional result requires all 24 paired
differences to exceed both two ticks and 2% of the longer time.

The first untimed preflight used independent accuracy fields generated
with Python 3.15 and replayed them with Python 3.12. The field digests
differed. The runner recorded the gate failure and collected no timings.
The new freeze binds the Python and NumPy versions used for collection and
strict replay. [Retained first preflight](attempts/v1-python-mismatch/preflight-m4-max-1.json),
[first accuracy archive](attempts/v1-python-mismatch/accuracy.json),
[first freeze](attempts/v1-python-mismatch/frozen-manifest.json)

## Reproduce

Run from the repository root on Apple M4 Max with the [frozen Clang,
Python and NumPy versions](frozen-manifest.json).
Use `--source-dir DIR` for local copies of both pinned 3D public C files.
Each command creates a new output archive.

```sh
python3 benchmarks/lanyon/ad3_time/run.py --check-only --seed 31159 --output /tmp/ad3-preflight-1.json
python3 benchmarks/lanyon/ad3_time/run.py --check-only --seed 74177 --output /tmp/ad3-preflight-2.json
python3 benchmarks/lanyon/ad3_time/review.py --check-only /tmp/ad3-preflight-1.json /tmp/ad3-preflight-2.json \
  --output /tmp/ad3-preflight-paired.json
python3 benchmarks/lanyon/ad3_time/run.py --seed 31159 --output /tmp/ad3-timing-1.json
python3 benchmarks/lanyon/ad3_time/run.py --seed 74177 --output /tmp/ad3-timing-2.json
python3 benchmarks/lanyon/ad3_time/review.py /tmp/ad3-timing-1.json /tmp/ad3-timing-2.json \
  --output /tmp/ad3-paired.json
```
