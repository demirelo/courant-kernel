# Periodic 1D finite volumes

**The flat-top run does not reproduce the hosted plot.** The local pulse peaks at 0.879. The hosted curve peaks near 1.

This test compares the native Courant Kernel solver with a local adapter for Lanyon’s generated 1D C components. The public tests show a sine wave on 32 and 64 cells and a flat-top pulse on 64 cells. The figures give a unit periodic domain and final times of 1 for both sine tests and 2 for the pulse. The pulse figure places the edges at 0.25 and 0.5. The public linear benchmark also specifies a limited second-order wave-propagation update. [Advection-diffusion tests](https://lanyon.ai/research/advection-diffusion/) · [Linear PDE benchmark](https://lanyon.ai/research/linear-benchmarking/)

Both paths advance exact initial cell averages with the same SSPRK2 time integrator. Both use velocity 1 and the sine profile `sin(4πx)` with diffusivity 0.01, or a unit pulse on `[0.25, 0.5)` with diffusivity zero. The step count is the ceiling of `T * (1.5*abs(a)/dx + 2*D/dx²) / 0.9`, with a minimum of one. Each solve uses `dt = T / steps`. The pulse has advective CFL 0.59813.

At each forward-Euler stage, minmod limits the two adjacent cell-average differences. The slope gives the left and right interface states `L[i]` and `R[i]`. The left-going and right-going interface fluctuations both enter the update, along with the within-cell flux change `a*(R[i]-L[i])`. Centered diffusion uses `D*(q[i+1]-q[i])/dx` at the interface. SSPRK2 averages the initial field with the result of two forward-Euler stages. [Native C solver](../../../solver/fv1.c) · [Shared spatial traversal and update](../../../solver/fv1_spatial.h)

The adapter calls the pinned C minmod reconstruction, left and right Lax–Friedrichs fluctuations, and physical flux. It calls the centered interface gradient and diffusive flux when diffusion is present. It sets both fluctuations to zero at zero velocity to avoid the generated division by `abs(a)`. For scalar constant velocity the native path computes the same real-arithmetic fluctuations with `min(a,0)` and `max(a,0)` times the jump. The upstream C files contain empty drivers. The runner downloads both files by commit, verifies their SHA-256 digests and compiles them with the same flags as the native C solver. [Pinned Lanyon components](https://github.com/lanyonai/AdvectionDiffusion/tree/71d2724e9d5bee03913a5a0fd151255f0478feed/implementations)

## Accuracy

| Case | Steps | Mean absolute error | Maximum absolute error | Maximum CK–adapter difference |
| --- | ---: | ---: | ---: | ---: |
| Sine, 32 cells | 77 | 0.0503894 | 0.0807832 | 0 |
| Sine, 64 cells | 198 | 0.0129481 | 0.0222597 | 0 |
| Flat top, 64 cells | 214 | 0.1122180 | 0.5226730 | 0 |

Both implementations passed the per-step checks for mass, bounds and periodic total variation in all six trajectories. The diffusive trajectories also passed the per-step energy check. The recorded maximum increase in total variation was zero. The test permits an increase of 3e-13 per step. The greatest mass drift in the three main cases was `5.6e-17`. An independent flux-form step agreed within `2.3e-16` on a stencil that includes flat, increasing, decreasing and turning states, both velocity signs and zero velocity. The seeded check at effective CFL factor 0.99 covered another 62 steps per implementation and also found no increase in total variation.

On a separate smooth sine at resolutions 32, 64, 128 and 256, successive mean absolute error orders were 1.78, 1.81 and 1.82 for pure advection and 2.03, 2.04 and 2.02 with diffusion. Both implementations gave the same orders. [Raw metrics and fields](m4-max.json)

The maximum absolute sine errors are 40.2% and 10.9% of the exact maximum absolute cell averages on 32 and 64 cells. The shared traversal and speed 1 make agreement a component conformity check. The public details leave the hosted time integrator, its precise CFL, and initialization rule unspecified. The local error bounds in the runner are regression checks for these settings. The hosted result and its accuracy thresholds remain unverified. [Published plots](https://lanyon.ai/research/advection-diffusion/#1d-advection-diffusion)

| Additional case | Steps | Mean absolute error | Maximum absolute error | Maximum CK–adapter difference |
| --- | ---: | ---: | ---: | ---: |
| Negative speed −0.8 | 16 | 0.0372318 | 0.4117284 | 4.45e−16 or less |
| Zero speed with diffusion | 13 | 0.0009924 | 0.0015411 | 0 |
| Negative speed −0.73 with diffusion | 31 | 0.0164904 | 0.0408193 | 3.34e−16 or less |

[Lean](../../../CourantKernel/WaveFV.lean) proves that total variation cannot increase for the native two-stage method in real arithmetic for zero diffusion when |a| dt/dx ≤ 2/3, dt ≥ 0 and dx > 0. The real step rule gives this bound when the step count is at least 1.5 T |a|/(dx CFL) and 0 < CFL ≤ 1. This result excludes floating-point step selection, the adapter and diffusion. Run `python3 benchmarks/lanyon/check_wave.py` for a separate binary64 replay of all six sampled trajectories.

## Local timings

Apple M4 Max, Apple clang 21.0.0. Time is in microseconds per complete solve.

| Case | CK fresh | Adapted components fresh | CK reused | Adapted components reused | Paired adapter/CK fresh | Paired adapter/CK reused |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Sine, 32 cells | 7.30 | 12.97 | 7.25 | 13.01 | 1.79× | 1.79× |
| Sine, 64 cells | 36.85 | 64.91 | 36.95 | 64.48 | 1.75× | 1.74× |
| Flat top, 64 cells | 35.43 | 64.36 | 35.53 | 64.85 | 1.81× | 1.82× |

Each condition has 20 recorded paired blocks and each block times 48 solves. The runner balances method and condition order and discards two warm-up rounds. It alternates two distinct fields and checks both outputs after each block. Fresh includes plan allocation and cleanup for each solve. Reuse times solves after one warm-up with a third input and excludes allocation and cleanup. Each solve runs every stage. The ratios measure the local adapted C kernels and shared driver. Lanyon’s reported code-generation time and service cost cover different operations. [Timing samples and build metadata](m4-max.json) · [Lanyon’s published cost and generation measurements](https://lanyon.ai/research/linear-benchmarking/)

From the repository root, run:

```sh
python3 benchmarks/lanyon/fv/run.py --out /tmp/ck-fv1-results.json
```

For an offline run, pass `--source-dir` with the two pinned upstream C files. A C11 compiler and Python 3.10 or later suffice.

## Compiler sensitivity

We repeated the run with `CC="cc -flto"` for both paths. This gives the
compiler an opportunity to inline across source files. The compiler
command supplies the extra flag in addition to the flags array in the
[second record](lto.json). Paired median adapted-component time divided
by CK time fell within 1.62–1.81 across these cases. The comparison includes
the cost of the adapter and the benefit of specializing for constant
velocity. These ratios apply only to this local driver.
