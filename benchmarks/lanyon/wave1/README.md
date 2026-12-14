# Fully discrete 1D wave propagation

Courant Kernel advects a height-one square pulse on `[0.25,0.5)` twice around a periodic unit interval with 64 finite-volume cells. The fixed step count is 143. The resulting CFL is 0.895105. A half-step predictor scales each minmod slope by `1 - |a|dt/dx`. Each cell update uses the two incoming signed fluctuations and the within-cell flux change. [Native kernel](../../../solver/wave1.c) · [Spatial update](../../../solver/wave1_spatial.h) · [Published test](https://lanyon.ai/research/linear-benchmarking/)

The pulse peak was 0.998959, compared with 0.879259 from the local SSPRK2 path. Mean absolute error dropped from 0.112218 to 0.048223 against exact cell averages. Maximum error was 0.395652. The largest measured increase in total variation was `2.22e-16`, within the `3e-13` check tolerance at every step. The sum of cell averages gave zero measured mass drift. The two settings use different time integrators and CFL limits. The hosted CFL, time discretization, and raw field are unavailable. [SSPRK2 comparison](../fv/README.md) · [Published curve](https://lanyon.ai/research/advection-diffusion/#1d-advection-diffusion)

On the signed sine tests with speed ±0.73 and a nonperiod final time, phase errors were below `8.32e-5` radians in magnitude. Both directions gave successive mean absolute error orders of 1.84, 2.20 and 2.07 across grids of 32, 64, 128 and 256 cells. An independent conservative flux implementation checked the stencil for both signs, zero speed, four CFL targets and mixed slopes.

The adapter applies the same predictor to unmodified pinned Lanyon reconstructions and calls both fluctuation components. Over 20 order-balanced paired samples on an Apple M4 Max, median CK times were 7.76 µs fresh and 7.79 µs reused. The corresponding adapted times were 22.04 µs and 21.98 µs, with paired median ratios of 2.81× and 2.82×. Both paths use LTO, the same plan and traversal, and distinct alternating input fields. The greatest pulse difference between CK and the local adapter was `4.44e-16`. These timings measure local C execution. [Timing samples and field values](m4-max.json) · [Pinned components](https://github.com/lanyonai/AdvectionDiffusion/blob/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations/linear_advection_1d.c)

Run from the repository root.

```sh
python3 benchmarks/lanyon/wave1/run.py --out /tmp/ck-wave1-results.json
```

## Verification boundary

The [wave plan bound](../../../CourantKernel/WaveSystems.lean) establishes
the real Courant limit of one from the step-count inequality. The
[limited update](../../../CourantKernel/LimitedWave.lean) conserves mass
and cannot increase total variation under this limit. The separate
`plan_cfl` result concerns the two-stage solver. Neither theorem verifies
floating-point plan selection. Run `python3 benchmarks/lanyon/check_wave.py`
to compare every completed binary64 step against the Lean executable for
both methods. The timing ratios include all component call costs in this
local driver.
