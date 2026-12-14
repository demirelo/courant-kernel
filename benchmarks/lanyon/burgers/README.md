# Inviscid Burgers finite-volume benchmark

The periodic input is a single sine wave on `[0,1]`. The open input is a unit pulse on `[0.25,0.50)` with zero-gradient ghost cells. The four times and grids are local choices. Both solvers use minmod reconstruction, local Lax–Friedrichs fluctuations, the within-cell physical flux change and SSPRK2. The Euler stages use the two active incoming fluctuations and the difference of the physical flux at the cell’s reconstructed edges. The shared plan sets `dt = T/ceil(T N/0.3)` for these inputs. The pinned C file provides the minmod reconstruction, physical flux and two signed Lax–Friedrichs fluctuations. A zero-speed guard extends the generated fluctuation formula to zero on both sides of an interface. [Plan](PLAN.md) · [Native solver](../../../solver/burgers.c) · [Public Burgers tests](https://lanyon.ai/research/burgers-equation/)

## Accuracy and checks

| Case | Time | Mean absolute error at 128 | Maximum absolute error at 128 | Shock error in cell widths at 128 | Mean absolute error order, 128 to 512 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sine before shock | 0.08 | 0.000510 | 0.004126 | — | 1.93 |
| Sine after shock | 0.30 | 0.004443 | 0.272426 | 0 | 1.01 |
| Open pulse before fan reaches shock | 0.25 | 0.007466 | 0.225793 | 0 | 1.00 |
| Open pulse after fan reaches shock | 0.75 | 0.004065 | 0.146957 | 0.384 | 1.00 |

The reference integrates the entropy characteristic solution on both sides of the sine shock. The pulse reference integrates the analytic rarefaction fan and plateau to the shock. The zero reported shock errors are for shocks on grid interfaces. The late pulse shock provides the off-grid check. Its largest error across grids 128 to 512 was 0.535 cell widths. Native and adapted final fields differed by at most `1.17e-15` across all tested grids and times.

Every complete step passed the total variation, extrema and boundary-adjusted mass checks at tolerance `1e-11`. The largest total variation increase was `4.45e-16`. The largest mass residual was `2.23e-16`. The checks found no increase in measured quadratic energy. An independent flux-form step agreed within `1.12e-16` for periodic and open boundaries. It also checked nonzero integrated boundary mass transfer up to 0.00871.

## Local timings

Each condition has 20 order-balanced paired blocks with 16 solves per block, on an Apple M4 Max with Apple clang 21.0.0. Each solve recomputes the full trajectory. Fresh includes allocation and cleanup. Reuse starts after a warm-up with a third field. Times are microseconds per solve. Paired ratios and their interquartile ranges come from the raw block times. [Timing samples and case data](m4-max.json)

| Case | CK fresh | Adapted fresh | CK reused | Adapted reused | Paired ratio fresh | Paired ratio reused |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Sine before shock | 11.13 | 15.75 | 11.06 | 15.72 | 1.416× | 1.418× |
| Sine after shock | 40.19 | 57.28 | 40.06 | 57.19 | 1.423× | 1.423× |
| Open pulse before fan reaches shock | 33.38 | 47.31 | 33.31 | 47.28 | 1.420× | 1.418× |
| Open pulse after fan reaches shock | 99.56 | 141.53 | 99.97 | 141.31 | 1.418× | 1.416× |

The ratios compare the native algebraic wave formulas with calls to the pinned Lax–Friedrichs components in the shared local harness. The published examples do not give the hosted time integrator, a precise CFL, or raw output fields. [Public Burgers note](https://lanyon.ai/research/burgers-equation/)

## Reproduce

The runner uses a C11 compiler, Python and NumPy. It checks the downloaded source’s SHA-256 digest and Git blob hash. Both paths compile with identical flags that enable LTO and disable fast math and contraction. Add `--verify-only` to omit timing.

```sh
python3 benchmarks/lanyon/burgers/run.py --out /tmp/ck-burgers-results.json
```
