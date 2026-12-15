# Two-dimensional Maxwell wave benchmark

The benchmark evolves all six vacuum Maxwell fields on a periodic unit square at wave speed `c = 1`. The main case starts with a transverse magnetic plane wave with two cycles along each axis. `E_z` is a cosine, `B_x = E_z / sqrt(2)`, and `B_y = -E_z / sqrt(2)`. The initial and reference data use exact cell-average formulas, evaluated in binary64. The reference translates the phase through the requested final time `0.137`. Each axis has `n` cells without a repeated periodic endpoint.

The C solver uses characteristic minmod reconstruction and two-stage SSPRK2. Each stage adds the contributions from both directions using the same stage state. The actual time step is `0.137 / ceil(2 n 0.137 / 0.4)`, which bounds the sum of directional Courant numbers by `0.4`. The array order is `[y][x][Ex, Ey, Ez, Bx, By, Bz]`.

## Flux and fluctuation update

In one direction let `qL` and `qR` be the reconstructed traces at the left and right edges of the current cell. Each face jump is the right cell's trace minus the left cell's trace. The cell update uses `A+ Δq_left + A− Δq_right + A(qR−qL)`. Here `A+` and `A−` act on the waves with speed `+1` and `−1`, respectively. The zero-speed waves contribute zero. The within-cell term combines with the two face terms to give the difference of shared numerical fluxes `A+ q⁻ + A− q⁺`. Periodic summation cancels those fluxes exactly in real arithmetic. The benchmark measures the component sum drift in the binary64 run.

## Compared implementations

- **Courant Kernel** uses its native characteristic limiter and signed Maxwell wave maps.
- **Lanyon, characteristic-projected public components with longitudinal LF dissipation removed** calls the pinned public reconstruction, Lax–Friedrichs fluctuation and physical flux functions. The adapter limits characteristics and projects the face traces onto the transverse modes before it calls the public fluctuation code. On this subspace the Lax–Friedrichs split at speed one agrees with the signed Maxwell split. This is the matched timing provider.
- **Lanyon, unmodified LF components** calls the pinned public limiter on the physical components and sends the full traces to the pinned LF functions. This retains the public LF dissipation on longitudinal jumps. This is a separate accuracy baseline. All three paths share the same periodic driver, within-cell term and SSPRK2 integrator.

The upstream file is [`maxwell_2d.c` at revision `801558f7f5e5f47398f9be0b6365c0193dcb2691`](https://github.com/lanyonai/MaxwellEquations/blob/801558f7f5e5f47398f9be0b6365c0193dcb2691/implementations/maxwell_2d.c). The script verifies its SHA-256 before compiling. Its public C functions provide components for the driver.

## Reproduce

Run from the repository root with Python 3 and NumPy, and a C11 Clang compiler.

```sh
python3 benchmarks/lanyon/maxwell/run.py --check-only --output maxwell-checks.json
python3 benchmarks/lanyon/maxwell/run.py --output maxwell-results.json
clang -std=c11 -O3 -ffp-contract=off -fno-fast-math -Wall -Wextra -Wpedantic -Werror \
  solver/mx2.c solver/mx2_test.c -lm -o /tmp/ck-mx2-test
/tmp/ck-mx2-test
```

Use `--source-dir` with a directory that contains the pinned `maxwell_2d.c` to run without a download. `CC` sets the Clang executable. The numerical gate checks the forward phase and refinement on `50²`, `100²`, and `200²` cells, all-step energy and inactive components for the diagonal wave, centered magnetic divergence for an oblique wave, scalar characteristic total variation and range for both directions and signs on the axes, and a mixed-polarization wave that excites all six fields.

The timing run uses `100²` cells and the same binary64 input for each provider. It compiles both paths in one translation unit with the same compiler flags and uses the same scratch-space layout. Each fresh timing includes creating the plan, solving and destroying it. Each reused timing measures a solve after an untimed solve with different input. The run performs the pairs sequentially with balanced provider order and verifies each timed output and the input bytes. The reported ratios divide the projected-provider time by the Courant Kernel time within each pair.

The recorded energy behavior applies to the diagonal test. Total variation and range checks apply to the scalar characteristics of the axis tests. The centered divergence measure uses a cell-centered finite difference and can be nonzero for the oblique wave.

## Recorded results

| Cells per axis | Steps | CK mean absolute `E_z` error | Unmodified LF mean absolute `E_z` error | CK relative energy loss | Oblique centered `div B` mean absolute value |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 50 | 35 | 0.043918 | 0.051061 | 6.816% | 0.063295 |
| 100 | 69 | 0.013718 | 0.017187 | 1.488% | 0.027594 |
| 200 | 137 | 0.003923 | 0.004955 | 0.347% | 0.009501 |

The measured CK `E_z` convergence orders were 1.679 and 1.806. The two matched methods gave zero maximum absolute difference on these grids. In every diagonal run, the inactive fields stayed zero. Across the three diagonal CK grids, the maximum absolute drift of any component mean was `1.86e-17`, and the observed energy never increased in a step. Oblique `div B` was nonzero and decreased under refinement.

| Plan condition | CK median | Matched projected median | Paired median ratio | Paired ratio range |
| --- | ---: | ---: | ---: | ---: |
| Fresh | 30.417 ms | 41.466 ms | 1.357× | 1.342–1.418× |
| Reused | 30.438 ms | 41.222 ms | 1.354× | 1.252–1.370× |

Measurements use one thread on an Apple M4 Max with 12 pairs per condition. The results file records per-component errors, time-step diagnostics, source hashes and every timed pair. [Raw results](results-m4-max.json)

The paired ratios measure component substitution inside the CK driver. They include the adapter projection work. The unmodified LF path supplies a separate accuracy comparison.

## Directional variation

The [characteristic proof](../../../docs/MAXWELL.md) applies to a periodic
line. A [4×4 example](../../../tools/test_maxwell_line.py) uses rational
arithmetic to check a two-dimensional case where transverse coupling
increases the variation of one characteristic along x. A companion case
with no transverse variation leaves that characteristic equal to zero.
