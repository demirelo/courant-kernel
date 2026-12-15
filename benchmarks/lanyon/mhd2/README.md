# Orszag–Tang vortex

The local two-dimensional ideal MHD run uses the periodic unit square, `γ=5/3`, `μ₀=1`, and pure hyperbolic GLM cleaning with speed `c_h=3` and zero damping. The initial density and pressure are `25/(36π)` and `5/(12π)`. Velocity is `(−sin(2πy), sin(2πx), 0)`. Magnetic field is `(−sin(2πy), sin(4πx), 0)/sqrt(4π)`, and `ψ` starts at zero. Initial conserved states use analytic cell averages, including the sine-square terms in total energy. The case runs to `t=0.5` on `128²`, `256²`, `512²`, and `1024²`. The published prompt gives the unit square, final time, and `1024²` grid. The remaining settings define this local comparison. [Lanyon Ideal MHD research note](https://lanyon.ai/research/ideal-mhd/)

The solver uses Cartesian conservative minmod, shared local Lax–Friedrichs fluxes, an unsplit two-stage SSPRK update, and a nominal Courant sum of `0.35`. It computes the fast magnetosonic discriminant in sum-of-squares form. At a face it uses the larger of the two trace bounds `max(|u_i|+c_fast,c_h)`. The induction flux adds `ψ` in the normal component, and the flux for `ψ` is `c_h² B_i`. Total energy includes kinetic, magnetic, and internal energy. The update has no Powell terms, cleaning energy, or pressure floors. The face flux cancels in the periodic sum in exact arithmetic.

The code flattens a reconstruction with nonpositive density or pressure. It retries a full step at half the step size if a finite stage loses positivity or its measured Courant sum exceeds `0.45`. The limit is 12 retries per step. Nonfinite intermediates stop the solve. Each run has limits of 200,000 accepted steps and 3,600 seconds. The native runs used eight GCD work partitions on an Apple M4 Max.

## Primary run with directly evaluated cell averages

| Grid | Steps | Minimum stage pressure | Maximum integral drift | Maximum half-turn error | Normalized `div B` |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 128² | 1,098 | 0.013388 | 3.38e−14 | 1.33e−15 | 7.53e−4 |
| 256² | 2,195 | 0.011820 | 5.16e−14 | 4.19e−15 | 3.32e−4 |
| 512² | 4,389 | 0.011092 | 1.52e−12 | 1.06e−11 | 1.43e−4 |
| 1024² | 8,778 | 0.010743 | 4.17e−12 | **1.18e−7** | 5.86e−5 |

The primary study missed the fixed half-turn gate of `1e−7` at `1024²`. The energy component exceeded the threshold. All other components stayed below it. The expected half-turn has even density, total energy and `ψ`, odd in-plane momentum and magnetic field, and zero out-of-plane components for these data. Positive stages, the integral drift gate of `1e−9`, and the finest normalized divergence gate of `0.1` passed. None of these four runs needed a retry or a slope flattening. The `1024²` execution took 194.6 seconds, including diagnostics and frame capture. This duration is descriptive.

The mean absolute density differences against conservative restriction of the next finer grid were `0.010672`, `0.006881`, and `0.003825`. These are self-convergence differences. On the finest grid the initial kinetic, magnetic, and internal energies were `0.110524`, `0.039788`, and `0.198944`. At the final time they were `0.045476`, `0.061044`, and `0.242736`. The magnetic divergence measure is `Δx mean(|div B|)/mean(|B|)` with periodic centered differences. The maximum accepted stage Courant sum was `0.35` through `512²` and `0.350433` at `1024²`. The archived step counts give no per-face speed measurements.

The GLM diagnostic uses `R = (ψ_T − ψ_prev)/Δt + (c_h²/2)(D_h B_T + D_h B_prev)`, where `D_h` is the periodic centered divergence and `Δt` is the final accepted step. The reference scale in the table is `c_h² mean(|D_h B_T|)`, so the ratio compares the residual with the size of the divergence term at the final endpoint. The residual has units of `ψ` per unit time in the local nondimensional system. It uses a different spatial operator from the conservative numerical flux.

| Grid | `ψ` L1 | `ψ` L∞ | Residual L1 | Residual L∞ | Reference scale | Ratio |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 128² | 1.741e−3 | 1.079e−2 | 0.22327 | 3.8638 | 0.24821 | 0.8995 |
| 256² | 9.194e−4 | 7.094e−3 | 0.19243 | 9.0309 | 0.23200 | 0.8295 |
| 512² | 4.824e−4 | 6.663e−3 | 0.16430 | 20.3225 | 0.20528 | 0.8004 |
| 1024² | 2.424e−4 | 6.599e−3 | 0.13593 | 46.0690 | 0.16996 | 0.7997 |

The pressure slices at `y=0.3125` and `y=0.4277` use linear interpolation between cell centers. A position on a cell face averages the two neighboring values. The combined animation includes 31 saved states from the primary `1024²` run. It restricts each frame to `256²` by averaging conserved variables before it derives pressure. [Final density and pressure](orszag-tang-final.png) · [Pressure slices](orszag-tang-slices.png) · [Density and pressure animation](orszag-tang.mp4)

The [independent rounding study](../mhd_rounding/README.md) examines
how changes in the last bits of the initial state affect these results.
It retains this original failure.

## Separate reflected-input diagnostic

The direct initialization has a maximum half-turn defect of `3.90e−16`. To test whether the calculation amplifies that initial rounding difference, a second `1024²` run computes the same analytic averages on half of each axis, then obtains the other half from the odd parity of the sine and even parity of the sine squared. The two input arrays differ by at most `3.90e−16`. This diagnostic uses the same solver, step controls, and checks. It applies the reflection only during initialization.

The diagnostic ran 8,778 steps and its final half-turn error was zero in every component. Its final density differed from the primary result by `4.76e−10` in mean absolute value and `6.37e−8` at the largest point. The corresponding pressure differences were `4.89e−10` and `9.44e−8`. These measurements support sensitivity to the initial floating-point symmetry defect. The primary study retains its failed gate.

## Pinned components

The probe verifies the published Git blob and uses 256 randomized interface pairs per axis at `γ=5/3` with seed `41793`. The public parameter check accepts `χ=1` and rejects `χ=3`. At `χ=1` the public LF speed fell below the standard magnetosonic LF speed in 207 x pairs and 188 y pairs. It exceeded that speed in 49 x pairs and 68 y pairs. Its fluctuations also differed. The full public LF comparison therefore has no speed ratio. [Pinned public C source](https://github.com/lanyonai/IdealMHD/blob/beeff1a31d5b738edb877b08d8a32ce390509cb2/implementations/hyperbolic_ideal_mhd_2d.c)

The separate component check calls the public flux at `χ=1`, multiplies only the `ψ` flux by 9, and uses the public minmod limiter. The native path uses the same GLM flux scaling, standard speed, local LF, integrator, and work partitioning. The largest scaled flux difference was `5.82e−16`. The limiter traces agreed exactly, with 755 nonzero limited slopes on x stencils and 771 on y stencils. At `128²` this limited substitution agreed with the native final field to `8.89e−16`, with the same steps, retries, and flattening counts. [Frozen state checks, reference probes, and diagnostics](results.json)

## Focused native checks

The supplemental face tests recover the signed fluctuations as `F̂ − F_L` and `F_R − F̂` from the production numerical face flux `F̂`. Across 256 pairs per axis, the maximum scaled errors were `2.95e−16` for the speed and `1.33e−15` for the signed fluctuations. A separate zero-magnetic-field and zero-`ψ` case checked the ordinary flux and speeds of `6.23607` and `7.23607` on the two axes.

A `5²` periodic case exercised two slope flattenings in one SSPRK2 step. The one- and eight-partition fields agreed bitwise and matched an independent NumPy update within `4.34e−19` in scaled maximum error. Another `5²` case recovered from a nonpositive second Euler state and completed in two half steps. A separate case had a positive first Euler state but a second-stage Courant sum of `0.451012`. It retried and accepted four steps in total, matching the independent replay exactly. A stronger test reached the 12-retry limit with no accepted steps. The public API left its output and report intact at that limit and on zero- or negative-pressure input. [Supplemental checks and diagnostic scales](audit-results.json)

## Reproduction

Run from the repository root with Python and NumPy, Clang, and optional Matplotlib and FFmpeg for visuals. `probe.py` can fetch the pinned source or accept its local directory via `--source-dir`. The result summary preserves the original symmetry miss and returns a nonzero exit status for that gate after writing its report and figures.

```sh
python3 benchmarks/lanyon/mhd2/run.py --work /tmp/ck-mhd2-study
python3 benchmarks/lanyon/mhd2/probe.py --output /tmp/ck-mhd2-study/probe.json
python3 benchmarks/lanyon/mhd2/run.py --work /tmp/ck-mhd2-reflected \
  --grids 1024 --frames --reflected-averages
python3 benchmarks/lanyon/mhd2/summarize.py --work /tmp/ck-mhd2-study \
  --reflected-work /tmp/ck-mhd2-reflected --output /tmp/ck-mhd2-artifacts --plots
clang -std=c11 -O3 -flto -ffp-contract=off -fno-fast-math -Wall -Wextra -Wpedantic -Werror \
  solver/mhd2_test.c -lm -o /tmp/ck-mhd2-test
/tmp/ck-mhd2-test
python3 benchmarks/lanyon/mhd2/audit.py --output /tmp/ck-mhd2-audit.json
```

The supplemental audit uses the frozen JSON and small synthetic cases. It runs without advancing the production grids.
