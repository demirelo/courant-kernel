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

## Results on Apple M4 Max

CK FFT first beat CK direct at 16 steps on the 32³ isotropic case and at
4 steps on the other three grid and tensor combinations. At 64 steps,
the median paired direct-to-FFT time ratios ranged from 4.75× to 38.82×.
The sweep forced both methods. The solver's fixed automatic rule selects
FFT at 64 steps for these tested grids.

Each ratio is the median of 24 within-block ratios of complete-solve
times. The decision after each ratio uses all 24 pairs. `I` means
inconclusive, `FFT` means FFT was faster, and `Direct` means the direct
route named in the column was faster. `Public` means public-derived direct.

| Grid | Tensor | Steps | CK direct / FFT | Public / CK direct | Public / FFT |
| --- | --- | ---: | ---: | ---: | ---: |
| 32³ | Isotropic | 1 | 0.1332 Direct | 1.0107 I | 0.1346 Direct |
| 32³ | Isotropic | 4 | 0.3861 Direct | 1.0042 I | 0.3875 Direct |
| 32³ | Isotropic | 16 | 1.3122 FFT | 1.0010 I | 1.3095 FFT |
| 32³ | Isotropic | 64 | 4.7467 FFT | 1.0014 I | 4.7510 FFT |
| 32³ | Full | 1 | 0.4049 Direct | 1.0056 I | 0.4076 I |
| 32³ | Full | 4 | 1.3798 FFT | 1.0007 I | 1.3793 FFT |
| 32³ | Full | 16 | 4.8961 FFT | 1.0002 I | 4.8963 FFT |
| 32³ | Full | 64 | 17.8272 FFT | 0.9999 I | 17.8386 FFT |
| 64³ | Isotropic | 1 | 0.3567 Direct | 1.0005 I | 0.3575 Direct |
| 64³ | Isotropic | 4 | 1.2005 FFT | 1.0004 I | 1.2018 FFT |
| 64³ | Isotropic | 16 | 4.3071 FFT | 1.0007 I | 4.3111 FFT |
| 64³ | Isotropic | 64 | 15.7748 FFT | 0.9991 I | 15.7395 FFT |
| 64³ | Full | 1 | 0.8450 Direct | 1.0008 I | 0.8462 Direct |
| 64³ | Full | 4 | 2.9385 FFT | 1.0009 I | 2.9210 FFT |
| 64³ | Full | 16 | 10.7721 FFT | 0.9984 I | 10.6318 FFT |
| 64³ | Full | 64 | 38.8188 FFT | 0.9986 I | 38.5582 FFT |

CK FFT beat CK direct in 11 cases and lost in five. Against public-derived
direct, it won 11, lost four and had one inconclusive result. All 16
comparisons between the two direct routes were inconclusive.

The strict paired review verified all 1,152 timed solves. The maximum
absolute error against the discrete modal reference was `3.44e-15`. The
maximum absolute mean drift was `4.44e-16`. Both processes measured a
41.67 ns Mach tick and a 41.67 ns minimum positive adjacent interval.

[First preflight](preflight-m4-max-1.json), [second preflight](preflight-m4-max-2.json),
[preflight review](preflight-paired-m4-max.json), [first timing archive](timing-m4-max-1.json),
[second timing archive](timing-m4-max-2.json), [paired timing review](paired-m4-max.json)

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
